"""Bound the Williams observables between strength samples for the finite collision."""

import sys
import numpy as np
from quantum.electron_current.collision_light.readout import SPIN_WEIGHTS
from .backward_comparison import intervals
from .pair_transfer import effective_slope
from .parallel_reductions import parents
from .science import evidence, verdict

ANGLES = (20, 30, 90, 100, 140)
GROUPS = {
    "angular_shape": [0],
    "30_and_90": [1, 2],
    "140_ratio": [3],
    "100_sum_and_split": [4, 5],
    "backward_and_forward_control": [3, 4, 5, 6],
    "all_selected_rows": [1, 2, 3, 4, 5, 6],
}


def disk(h, b, lo, hi):
    # F(x)=cx/(1+ax); its exact difference from F(mid) has one factor (x-mid).
    # Find the point on the complex denominator segment closest to the origin.
    mid = (lo + hi) / 2
    a = b * h - 1
    c = b * (1 + h)
    nearest = np.clip(
        np.divide(
            -a.real, abs(a) ** 2, out=np.zeros_like(b, dtype=float), where=abs(a) > 0
        ),
        lo,
        hi,
    )
    den = 1 + a * mid
    center = c * mid / den
    radius = abs(c) * (hi - lo) / (2 * abs(den) * abs(1 + a * nearest))
    return center, radius


def decode(a):
    a = np.asarray(a)
    return a[..., 0] + 1j * a[..., 1]


def preparation(d):
    vals = [d["amplitudes"][str(a)] for a in ANGLES]
    speeds = np.array([v["speed"] for v in vals])
    base = np.array([decode(v["base"]) for v in vals])
    deltas = {m: np.array([decode(v["delta"][m]) for v in vals]) for m in d["modes"]}

    def band(a, panel):
        (r,) = [r for r in d["rows"] if r["angle"] == a and r["panel"] == panel]
        return [float(v[0]) for v in intervals([r])]

    near, far = [band(a, "2s/2p") for a in (30, 90)]
    bands = np.array(
        [
            [far[0] / near[1], far[1] / near[0]],
            near,
            far,
            band(140, "2s/2p"),
            band(100, "summed"),
            band(100, "2s/2p"),
            band(20, "2s method 2"),
        ]
    )
    return speeds, base, deltas, bands


def compare(d, family, prep):
    speeds, base, deltas, bands = prep
    law, orbit, spin = family.split("/")
    active = []
    for mode, r in d["modes"].items():
        if orbit not in (mode, "both"):
            continue
        indices = np.array([0, 1] if spin == "both" else [int(spin == "triplet")])
        h = np.array([complex(*z) for z in r["poles"]])[indices]
        b = np.array(
            [effective_slope(law, v, r["total_energy"]) for v in r["diagonal"]]
        )[indices]
        active.append((indices, h, b, deltas[mode][:, :, indices]))

    def box(lo, hi):
        center = base.copy()
        error = np.full(base.shape, 1e-7)
        for indices, h, b, delta in active:
            f, r = disk(h, b, lo, hi)
            center[:, :, indices] += delta * f
            error[:, :, indices] += abs(delta) * r
        small = (np.maximum(abs(center) - error, 0) ** 2 @ SPIN_WEIGHTS) * speeds
        large = ((abs(center) + error) ** 2 @ SPIN_WEIGHTS) * speeds
        ps = small[:, 2] + 2 * small[:, 3]
        pl = large[:, 2] + 2 * large[:, 3]
        rl = small[:, 1] / pl
        ru = np.divide(large[:, 1], ps, out=np.full(len(ps), np.inf), where=ps > 0)
        lower = [
            rl[2] / ru[1],
            rl[1],
            rl[2],
            rl[4],
            small[3, 1] + ps[3],
            rl[3],
            small[0, 1],
        ]
        upper = [
            ru[2] / rl[1] if rl[1] > 0 else np.inf,
            ru[1],
            ru[2],
            ru[4],
            large[3, 1] + pl[3],
            ru[3],
            large[0, 1],
        ]
        return np.array(lower), np.array(upper)

    checks = {}
    for name, ids in GROUPS.items():
        still = [(0.0, 1.0, 0)]
        cells = 0
        missed = 0
        witness = None
        while still and cells < 8192:
            lo, hi, depth = still.pop()
            cells += 1
            small, large = box(lo, hi)
            if np.any((large[ids] < bands[ids, 0]) | (small[ids] > bands[ids, 1])):
                continue
            mid = (lo + hi) / 2
            for point in (mid, lo, hi):
                a, b = box(point, point)
                if np.all((a[ids] >= bands[ids, 0]) & (b[ids] <= bands[ids, 1])):
                    witness = point
                    break
            if witness is not None:
                break
            if depth == 24:
                missed += 1
            else:
                still.extend(((lo, mid, depth + 1), (mid, hi, depth + 1)))
        checks[name] = dict(
            outcome="witness"
            if witness is not None
            else "unresolved"
            if still or missed
            else "outside",
            x_witness=witness,
            cells=cells,
            unclassified_cells=missed + len(still) if witness is None else None,
        )
    return checks


def run(model):
    packets, hashes = parents("hydrogen-interior-detector")
    ((p, f),) = packets
    d = f["interior-detector.json"]
    if (p["model"], d["model"], d["energy"]) != (model, model, 54.4):
        raise ValueError("Different Williams collision")
    prep = preparation(d)
    scores = {name: compare(d, name, prep) for name in d["profiles"]}
    evidence(
        "interior-intervals",
        dict(
            model=model,
            inputs=hashes,
            amplitude_margin=1e-7,
            compact_coordinate="x=t/(1+t)",
            bands=prep[-1].tolist(),
            groups=GROUPS,
            scores=scores,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1])
