"""Upper bounds and witnesses for arbitrary common mixtures of frozen collisions."""

import numpy as np
from scipy.optimize import linprog
from .backward_comparison import intervals, signed
from .encounter_fractions import PANELS
from .parallel_reductions import parents
from .science import evidence, verdict


def transfer(n, d, lo, hi, keep, target):
    # Positive denominators turn each measured interval into two linear count constraints.
    if np.min(d) <= 0 or not len(target):
        raise ValueError("Require positive counts and scored targets")
    scale = (hi - lo) * d[:, 0]
    lower = (n - lo[:, None] * d) / scale[:, None]
    upper = (hi[:, None] * d - n) / scale[:, None]
    c = np.vstack((lower[keep], upper[keep]))
    a = np.vstack((lower[target], upper[target]))
    mat = np.vstack((c, a))
    rhs = np.r_[np.zeros(len(c)), np.ones(len(a))]
    m = n.shape[1]
    result = linprog(
        np.r_[np.zeros(m), -1.0],
        A_ub=np.column_stack((-mat, rhs)),
        b_ub=np.zeros(len(mat)),
        A_eq=[np.r_[np.ones(m), 0.0]],
        b_eq=[1.0],
        bounds=[(0, None)] * m + [(None, None)],
        method="highs",
    )
    if not result.success:
        raise ArithmeticError(result.message)
    w = np.maximum(result.x[:-1], 0.0)
    w /= sum(w)
    dual = np.maximum(-result.ineqlin.marginals, 0.0)
    dual /= sum(dual[len(c) :])
    margin = float(min(a @ w))
    bound = float(max(dual @ mat))
    if (len(c) and min(c @ w) < -1e-7) or abs(bound - margin) > 1e-6:
        raise ArithmeticError("Primal and dual mixture bounds do not agree")
    return dict(weights=w.tolist(), margin=margin, upper_bound=bound)


def two_path_window(margins):
    """Intersect affine detector constraints on the share of the second path."""
    lo, hi, left, right = 0.0, 1.0, None, None
    for i, (a, b) in enumerate(margins):
        slope = b - a
        if slope == 0:
            if a < 0:
                return None
            continue
        cross = -a / slope
        if slope > 0 and cross > lo:
            lo, left = cross, i
        if slope < 0 and cross < hi:
            hi, right = cross, i
    return (lo, hi, left, right) if lo <= hi else None


def study():
    packets, hashes = parents("hydrogen-mixture-counts")
    by_key = {f"{p['atom']}@{p['energy']}": f["middle-return.json"] for p, f in packets}
    if set(by_key) != PANELS:
        raise ValueError("Incomplete scattering campaign")
    names = sorted(
        next(iter(by_key.values()))["variants"], key=lambda x: (x != "zero", x)
    )
    rows = []
    nums = []
    dens = []
    keep = []
    targets = {}
    stable = []
    metadata = []
    for key, p in sorted(by_key.items()):
        offset = len(rows)
        if set(p["variants"]) != set(names):
            raise ValueError("Different collision designs")
        v = np.array([p["variants"][k]["counts"] for k in names])
        nums.extend(v[:, :, 0].T)
        dens.extend(v[:, :, 1].T)
        rows.extend(p["rows"])
        keep.extend(offset + i for i in p["selections"]["protected"])
        if key.endswith("@54.4"):
            lo, hi = intervals(p["rows"])
            for i in p["selections"]["reference"]:
                r = p["rows"][i]
                label = f"{r['panel']}/{r['channel']}@{r['angle']}"
                targets.setdefault(label, []).append(offset + i)
                if lo[i] <= v[0, i, 0] / v[0, i, 1] <= hi[i]:
                    stable.append(offset + i)
        metadata.extend([key] * len(p["rows"]))
    if (
        len(keep) != 246
        or len(stable) != 104
        or any(len(ids) != 4 for ids in targets.values())
        or len(targets) != 38
    ):
        raise ValueError("Frozen comparison changed")
    n, d = np.array(nums), np.array(dens)
    lo, hi = intervals(rows)
    old = signed(rows, n[:, 0] / d[:, 0])
    fixed = sorted(set(keep + stable))

    def solve(ids):
        result = transfer(n, d, lo, hi, fixed, ids)
        w = result["weights"]
        y = (n @ w) / (d @ w)
        pulls = signed(rows, y)
        result["signed_rows"] = [
            dict(
                atom=metadata[i],
                angle=rows[i]["angle"],
                channel=rows[i]["channel"],
                baseline=old[i],
                mixture=pulls[i],
                bars=rows[i]["bars"],
            )
            for i in ids
        ]
        return result

    groups = {
        label: solve(ids)
        for label, ids in targets.items()
        if not set(ids) <= set(stable)
    }
    all_ids = [i for ids in targets.values() for i in ids]
    ids = sorted(set(fixed + targets["2s/2p/s_over_p@120"]))
    ix = [names.index(k) for k in ("dipole/1/-2.875", "singlet-ground/1/5.75")]
    facets = np.vstack(((n - lo[:, None] * d)[ids], (hi[:, None] * d - n)[ids]))
    window = two_path_window(facets[:, ix])
    if window is None or not window[0] <= 1 / 8 <= window[1]:
        raise ArithmeticError("Lost eighth-share witness")

    def endpoint(i):
        if i is None:
            return "share domain"
        row = ids[i % len(ids)]
        return dict(
            atom=metadata[row],
            angle=rows[row]["angle"],
            channel=rows[row]["channel"],
            panel=rows[row]["panel"],
            side="upper" if i >= len(ids) else "lower",
        )

    eighth = dict(
        singlet_fraction=list(window[:2]), ends=[endpoint(i) for i in window[2:]]
    )
    return dict(
        two_path_120=eighth,
        inputs=hashes,
        variants=names,
        unchanged_controls=len(keep),
        baseline_williams=len(stable),
        all_williams=solve(all_ids),
        individual=groups,
    )


if __name__ == "__main__":
    evidence("mixture-bounds", study())
    verdict("diagnostic")
