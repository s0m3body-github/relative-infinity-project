"""Diagnose which outgoing partial waves can carry the measured Williams pattern."""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
import itertools
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import least_squares
from quantum.electron_current.collision_light.readout import SPIN_WEIGHTS
from .backward_comparison import intervals
from .data import save, sha
from .exchange_moments import selected
from .interior_detector import observables
from .interior_intervals import decode
from .matrix_search import Detector
from .parallel_reductions import parents
from .satellite_hydrogen import packet
from .science import evidence, verdict
from .shape_panel import training_rows

PANELS = ("eight", "priority")
SPINS = ("both", "triplet", "singlet")
SHARDS = 4
STARTS = 16


class FreeSources:
    def __init__(self, base, speed, modes, indices, channels):
        self.base, self.speed = base, speed
        self.design = np.concatenate((modes, 1j*modes), axis=-1)
        self.indices = indices
        self.columns = [("two_s", "two_p", "excitation", "s_over_p", "lam").index(c)
                        for c in channels]

    def amplitudes(self, p):
        return self.base + np.einsum("acsn,n->acs", self.design, p)

    def evaluate(self, p):
        amps = self.amplitudes(p)
        intensity = (abs(amps)**2 @ SPIN_WEIGHTS) * self.speed
        deriv = 2*np.einsum("acs,acsn,s->acn", amps.conj(), self.design,
                            SPIN_WEIGHTS).real * self.speed[:, :, None]
        _, s, p0, p1 = intensity.T
        _, ds, d0, d1 = np.moveaxis(deriv, 1, 0)
        total, dt = p0 + 2*p1, d0 + 2*d1
        ratio, lam = s/total, p0/total
        table = np.stack((s, total, s+total, ratio, lam), axis=1)
        jac = np.stack((ds, dt, ds+dt, (ds-ratio[:,None]*dt)/total[:,None],
                        (d0-lam[:,None]*dt)/total[:,None]), axis=1)
        return table[self.indices,self.columns], jac[self.indices,self.columns]


def rows_for(record, panel):
    eight = training_rows(record, "joint-eight")
    if panel == "eight":
        return eight
    if panel != "priority":
        raise ValueError(panel)
    rows = record["rows"]
    priority = selected(rows, *intervals(rows), "priority")
    return [r for i, r in enumerate(rows) if i in priority or r in eight]


def mode_space(record, rows, mask, spin):
    full = Detector(record, record["rows"])
    design, names = [], []
    for j, (_, _, basis) in enumerate(full.modes):
        if not (mask & (1 << j)):
            continue
        for s in range(2):
            if (j == 0 and s == 0) or (spin == "triplet" and s == 0) or (spin == "singlet" and s == 1):
                continue
            for orbital in range(basis.shape[-1]):
                col = np.zeros_like(full.base)
                col[:,:,s] = basis[:,:,s,orbital]
                # One unit gives a peak amplitude equal to the peak unperturbed
                # excitation amplitude. Save the conversion back to archived units.
                scale = np.max(abs(full.base[:,1:])) / np.max(abs(col[:,1:]))
                design.append(col*scale)
                names.append(dict(j=j, spin=s, mode=orbital, scale=float(scale)))
    cols = np.stack(design, axis=-1) if design else np.empty((*full.base.shape,0))
    model = FreeSources(full.base, full.speed, cols, [full.angles.index(r["angle"]) for r in rows],
                        [r["channel"] for r in rows])
    return model, names, full.angles


def reciprocal_defect(incident, green, source):
    """Minimum equation residual over every real symmetric K for these sources."""
    u = incident + green @ source
    columns = []
    for i in range(len(u)):
        for j in range(i, len(u)):
            col = np.zeros_like(u)
            col[i] = u[j]
            col[j] = u[i]
            columns.append(col)
    a = np.column_stack(columns)
    rhs = np.r_[source.real, source.imag]
    design = np.vstack((a.real, a.imag))
    k = np.linalg.lstsq(design, -rhs, rcond=None)[0]
    return float(np.linalg.norm(design@k + rhs) / max(np.linalg.norm(rhs), 1e-300))


def diagnose(record, mask, spin, panel, shard, starts=STARTS):
    rows = rows_for(record, panel)
    model, names, angles = mode_space(record, rows, mask, spin)
    lo, hi = intervals(rows)
    obs = np.array([r["data"]["observed"] for r in rows])
    n = 2*len(names)
    rng = np.random.default_rng(43019+shard)
    best, point, successes, statuses = float("inf"), np.zeros(n), 0, []
    for b in range(starts if n else 1):
        p = np.zeros(n) if b == 0 and shard == 0 else rng.normal(0, (.05,.3,1)[b%3], n).clip(-4,4)
        @cache
        def residual(key):
            value, jac = model.evaluate(np.array(key))
            width = np.where(value>=obs, hi-obs, obs-lo)
            return (value-obs)/width, jac/width[:,None]

        def objective(q):
            r, _ = residual(tuple(q))
            return np.sign(r)*np.maximum(abs(r)-.90, 0)

        def derivative(q):
            r, jac = residual(tuple(q))
            return (abs(r)>.90)[:,None]*jac

        if n:
            opt = least_squares(objective, p, jac=derivative, bounds=(-4,4), max_nfev=240)
            p = opt.x
            statuses.append(int(opt.status))
        score = float(np.max(abs(residual(tuple(p))[0])))
        successes += int(score <= 1)
        if score < best:
            best, point = score, p.copy()
        residual.cache_clear()
    # Read every recorded channel again via the independent production detector.
    allrows = record["rows"]
    table = [observables(a[None], s) for a,s in zip(model.amplitudes(point), model.speed)]
    def read(r):
        return float(table[angles.index(r["angle"])][r["channel"]][0])
    predicted = np.array([read(r) for r in rows])
    np.testing.assert_allclose(predicted, model.evaluate(point)[0], rtol=1e-10, atol=1e-12)
    full_lo, full_hi = intervals(allrows)
    values = np.array([read(r) for r in allrows])
    idx = selected(allrows, full_lo, full_hi, "priority")
    defects = []
    for j, sector in enumerate(record["sectors"]):
        g, x = decode(sector["green"]), decode(sector["incident"])
        y = np.zeros_like(x)
        for k, m in enumerate(names):
            if m["j"] == j:
                y[m["spin"], m["mode"]] = m["scale"]*(point[k] + 1j*point[k+len(names)])
        defects.append([reciprocal_defect(b, mat, src) for b, mat, src in zip(x,g,y)])
    return dict(model=record["model"], mask=mask, spin=spin, panel=panel, shard=shard,
                relative_real_symmetric_defect=defects,
                training_count=len(rows), score=best, feasible_starts=successes,
                starts=len(statuses) if n else 1, statuses=statuses, modes=names,
                scaled_real_imag=point.tolist(), measurements=allrows, predictions=values.tolist(),
                signed_residuals=(values-[r["data"]["observed"] for r in allrows]).tolist(),
                reference_passes=int(((values>=full_lo)&(values<=full_hi))[idx].sum()),
                reference_total=len(idx))


def jobs():
    # A pure singlet S perturbation is excluded by construction.
    return [(mask, spin, panel, shard)
            for mask, spin, panel, shard in itertools.product(range(1,8), SPINS, PANELS, range(SHARDS))
            if (mask,spin) != (1,"singlet")]


def filename(protocol, job):
    return "-".join(map(str,(protocol,*job))) + ".json"


def work(args):
    protocol, job, out, release = args
    path = out / filename(protocol, job)
    if path.exists():
        r = json.loads(path.read_bytes())
        if r["release"] != release or r["job"] != list(job):
            raise ValueError("Mismatched amplitude checkpoint")
        return
    record = packet(protocol.removeprefix("amplitude-"), 54.4)
    save(path, dict(release=release, job=job, **diagnose(record, *job)))


def satellite(protocol, out, workers):
    if protocol not in ("amplitude-34","amplitude-36"):
        raise ValueError(protocol)
    release = Path("satellite-release.sha256").read_text().strip()
    out.mkdir(parents=True, exist_ok=True)
    spec = jobs()
    head = dict(release=release, protocol=protocol, shards=len(spec), profile=False,
                workers=workers, input_manifest=sha("satellite-inputs/manifest.json"))
    save(out/"campaign.json", head)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for _ in pool.map(work, ((protocol,j,out,release) for j in spec)):
            pass
    results = [json.loads((out/filename(protocol,j)).read_bytes()) for j in spec]
    best = [min(group, key=lambda r:(r["score"],r["shard"])) for _, group in
            itertools.groupby(results, key=lambda r:(r["mask"],r["spin"],r["panel"]))]
    save(out/"summary.json",dict(**head, best=best))


if __name__ == "__main__":
    if sys.argv[1] == "satellite":
        _, protocol, out, workers = sys.argv[1:]
        satellite(protocol, Path(out), int(workers))
    else:
        model, mask, spin, panel, shard = sys.argv[1:]
        packets, hashes = parents("hydrogen-matrix-detector")
        ((_, files),) = packets
        record = files["matrix-detector.json"]
        if (record["model"],record["energy"]) != (model,54.4):
            raise ValueError("Wrong detector")
        result = diagnose(record, int(mask), spin, panel, int(shard))
        evidence("shape-amplitudes",dict(inputs=hashes,**result))
        verdict("diagnostic")
