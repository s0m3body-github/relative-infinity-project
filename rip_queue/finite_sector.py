"""Probe the propagation phase of one older path and one J at a time."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import finite_replay as fr
from .data import save, sha
from .g_return import jsonable

ROOT = fr.ROOT
st = fr.st
p = st.p
ds = p.ds
NAMES = ("finite/free/both", "all/free/both", "williams/direct/both")
ROWS = [63, 65, 68]


def phase(w, j, spec, energy):
    """Substitute only the wave number in exp(i p L). Keep the actual speed in q."""
    i, law, rate, key, offset = spec
    shape = p.gp.rp.SHAPES[i]
    separate, local, arc, negative, mode, spin = p.gp.rp.LAWS[law]
    if not separate or mode == 3:
        raise ValueError("Requires separate outgoing phases")
    length = shape.radius * (np.pi if arc else 1) * (1 + offset)
    sigma = np.sqrt(p.gp.variance(shape))
    b = w["start"]
    idx, ell = w["labels"].T
    levels = w["orbitals"]
    e = levels[idx, 2]
    kin = float(w["energy"]) / ds.es.HARTREE + levels[0, 2] - e
    wave = np.sqrt(2 * kin + (kin / ds.es.C) ** 2)
    q = p.transfer(
        key, e, p.cells(levels)[idx], wave / (1 + kin / ds.es.C**2), length, sigma
    )
    alt = energy / ds.es.HARTREE + levels[0, 2] - e
    if np.any(alt <= 0):
        raise ValueError("Substitution would change the open exits")
    d = q * np.exp(1j * length * np.sqrt(2 * alt + (alt / ds.es.C) ** 2))
    angular = (-1.0) ** ((levels[idx, 0] + ell - j) / 2)
    raw = w["outgoing"] @ ds.es.port(shape, j)
    delta = np.zeros_like(b)
    release = np.zeros_like(b.real)
    for s in (0, 1):
        power = abs(raw[s]) ** 2
        if power.sum() <= 1e-20 or not rate or not ds.es.SPINS[spin][s]:
            continue
        delta[s], release[s] = st.h.solve(
            b[s], power, d, angular, rate, local, mode, negative
        )
    np.testing.assert_allclose(
        (abs(b + delta) ** 2 + release).sum(axis=1), 1.0, rtol=0.0, atol=1.0e-8
    )
    return delta[None], release


def detector(m, folder, n, k, e):
    if k == "base":
        waves = fr.fa.pool.pb.packets(folder, folder, n, e, fr.fa.pool.WIDE)
        raw = p.gd.assemble(folder, n, e, waves)
    else:
        waves, raw = p.enlarged(folder, n, k, e)
    return fr.fa.Direct(n, e, waves, m.beams[f"{n}-54.4"][-1], raw)


def study():
    old, _ = fr.tj.joint.original()
    files = [ROOT / "replay.json", ROOT / "williams/replay.json"]
    runs = [json.loads(path.read_bytes()) for path in files]
    tests = {
        name: runs[int(name.startswith("williams/"))]["tests"][name] for name in NAMES
    }
    out = dict(
        code=sha(__file__), sources=[sha(path) for path in files], tests={}, late={}
    )
    m = ds.sw.Model(st.h.LIVE)
    cat = fr.catalog()
    idx = sorted({i for t in tests.values() for i, *_ in t["events"]})

    def verify(root, run, n, k, e):
        key = f"{n}-{k}-{e}"
        host = (
            "brain-d1"
            if k == "base" and n == 34
            else "brain-d2" if k == "base" else "brain"
        )
        path = root / host / (key + ".json")
        report = json.loads(path.read_bytes())
        if run and any(r["reports"][key] != sha(path) for r in runs):
            raise ValueError("Changed original sector report")
        folder = root / "beam"
        if report["detector"] != sha(p.__file__) or report["inputs"] != [
            sha(f) for f in fr.cr.q.paths(folder, n, k, e)
        ]:
            raise ValueError("Input mismatch")
        return key, detector(m, folder, n, k, e), sha(path)

    for n in (34, 36):
        key, d, digest = verify(ROOT, True, n, "base", 54.3943)
        waves = d.packets
        out["tests"][key] = rows = {}
        for i in (3, 11):
            z, rel, _ = p.scatter(waves, *old[i])
            y = d.counts(z, rel)
            alt = {j: phase(w, j, old[i], 54.4) for j, w in waves.items()}
            changes = {}
            for j in [*waves, "all"]:
                subset = waves.keys() if j == "all" else [j]
                zz = {**z, **{a: alt[a][0] for a in subset}}
                rr = {**rel, **{a: alt[a][1] for a in subset}}
                changes[str(j)] = d.counts(zz, rr) - y
            for name, t in tests.items():
                weight = sum(w for a, w, *_ in t["events"] if a == i)
                if not weight:
                    continue
                base = t["fresh"][key]
                table = {
                    j: st.h.read(np.asarray(base["counts"]) + weight * dy)
                    for j, dy in changes.items()
                }
                rows.setdefault(name, {})[str(i)] = dict(
                    weight=weight, substitutions=table
                )
                for r in ROWS:
                    j = max(
                        (k for k in table if k != "all"),
                        key=lambda k: abs(
                            table[k]["prediction"][r] - base["prediction"][r]
                        ),
                    )
                    print(
                        n,
                        i,
                        name,
                        r,
                        j,
                        base["prediction"][r],
                        table[j]["prediction"][r],
                        table[j]["merged"],
                        table["all"]["prediction"][r],
                        flush=True,
                    )
    for n, k, e in [(34, "base", 54.406), (36, "p2", 54.3943)]:
        key, d, digest = verify(ROOT / "late", False, n, k, e)
        y = {i: d.counts(*fr.scatter(d.packets, cat[i])) for i in idx}
        out["late"][key] = dict(source=digest, tests={})
        for name, t in tests.items():
            r = st.h.read(sum(w * y[i] for i, w, *_ in t["events"]))
            out["late"][key]["tests"][name] = r
            print(name, key, r["original"], r["merged"], flush=True)
    save(ROOT / "sector.json", jsonable(out))


if __name__ == "__main__":
    study()
