"""Bounds on the total 2s + 2p supply and the 2s integral required by measured angular readings."""

import json
from itertools import combinations
from math import cos, fsum, hypot, pi, radians, sqrt
from pathlib import Path
from ... import readout
from ..material_channels import diagnosis, measurements, model, n3

HERE = Path(__file__).parent
DATA = HERE / "data"


def harmonics(maximum, angle):
    return [readout.harmonic(j, 0, cos(radians(angle))) for j in range(maximum + 1)]


def kernel(maximum, angle):
    return fsum(v * v for v in harmonics(maximum, angle))


def lower_integral(dcs_lower, tail_amplitude, evaluation_norm_squared):
    return max(0.0, sqrt(dcs_lower) - tail_amplitude) ** 2 / evaluation_norm_squared


def joint_bound(obs, vectors):
    normalized = [
        [v / sqrt(q["kernel"]) for v in x] for x, q in zip(vectors, obs, strict=True)
    ]
    gram = [
        [abs(fsum(v * w for v, w in zip(x, y, strict=True))) for x in normalized]
        for y in normalized
    ]
    best = 0.0
    best_angles = []
    for size in range(1, len(obs) + 1):
        for subset in combinations(range(len(obs)), size):
            norm = max(fsum(gram[i][j] for j in subset) for i in subset)
            bound = fsum(obs[i]["minimum_integral"] for i in subset) / norm
            if bound > best:
                best, best_angles = bound, [obs[i]["angle"] for i in subset]
    return best, best_angles


def weighted_lower(obs, harmonics, budget, witness):
    """Weighted Cauchy bound for spin vectors, with a penalty for the wave caps."""
    t = witness["angle_weights"]
    w = witness["wave_weights"]
    if min(t) < 0 or min(w) < 1:
        raise ValueError("Weights require t >= 0 and w >= 1")
    amplitude = fsum(
        a * max(0.0, sqrt(q["s_lower"]) - q["tail_norm"])
        for a, q in zip(t, obs, strict=True)
    )
    denominator = fsum(
        ti
        * tj
        * abs(fsum(x * y / weight for x, y, weight in zip(yi, yj, w, strict=True)))
        for ti, yi in zip(t, harmonics, strict=True)
        for tj, yj in zip(t, harmonics, strict=True)
    )
    penalty = fsum(
        (weight - 1) * fsum(x * x for x in caps)
        for weight, caps in zip(w, budget, strict=True)
    )
    return amplitude**2 / denominator - penalty


def analyze(count, kind, g, order=224, *, return_inputs=False):
    direct = readout.archive(model.DATA / f"born{count}.json")
    projector = readout.archive(model.DATA / f"integral{count}.json")[str(order)]
    ki = direct["ki"]
    s, p = model.material(count)["visible"][1:]
    projected_norm = {s: [], p: []}
    bare_upper = []
    completed = []
    known_s = []
    budgets = {"bare": [], "completed": []}
    for J, row in sorted(n3.outgoing(count, kind, g).items()):
        weight = pi * (2 * J + 1) / ki**2
        cols = []
        for (a, j, spins, first), (b, k, r, i) in zip(
            row, projector["projected"][str(J)], strict=True
        ):
            if (a, j) != (b, k):
                raise ValueError("Mismatched projector")
            if a not in (s, p):
                continue
            proj = complex(r, i)
            projected_norm[a].append(weight * abs(proj) ** 2)
            offset = proj - 1j * first
            cols.append((spins, offset))
            if a == s:
                known_s.append(proj * sqrt(pi * (2 * J + 1)) / (1j * ki))
        offset_norm = hypot(*(abs(off) for _, off in cols))
        budgets["bare"].append([])
        budgets["completed"].append([])
        for spin, ws in enumerate(readout.SPIN_WEIGHTS):
            norm = hypot(*(abs(z[spin]) for z, _ in cols))
            budgets["bare"][-1].append(sqrt(weight * ws) * (norm + abs(cols[0][1])))
            budgets["completed"][-1].append(
                sqrt(weight * ws) * hypot(*(abs(z[spin] + off) for z, off in cols))
            )
            bare_upper.append(weight * ws * (norm + offset_norm) ** 2)
            completed.append(
                weight * ws * fsum(abs(z[spin] + off) ** 2 for z, off in cols)
            )
    tails = {
        a: projector["born_totals"][str(a)] - fsum(projected_norm[a]) for a in (s, p)
    }
    total_tail = sum(tails.values())
    original = model.collision(count)
    inputs = diagnosis.result()
    harmon = []
    obs = []
    for q in inputs:
        angle = q["angle"]
        y = harmonics(len(known_s) - 1, angle)
        speed, spin = readout.amplitudes(original, 54.4, angle, born_only=True)[1]
        # All spins have the same direct tail. Subtract the actual retained Born projection.
        tail = abs(
            sqrt(speed) * spin[0] - sum(v * z for v, z in zip(y, known_s, strict=True))
        )
        lo = q["allowed_marginals"]["two_s"][0]
        diag = fsum(v * v for v in y)
        harmon.append(y)
        obs.append(
            dict(
                angle=angle,
                s_lower=lo,
                tail_norm=tail,
                kernel=diag,
                minimum_integral=lower_integral(lo, tail, diag),
            )
        )
    # Bound simultaneous evaluation by the maximum absolute row sum of its normalized Gram matrix.
    # Choose the strongest of the valid subset inequalities for these same required readings.
    if return_inputs:
        return obs, harmon, budgets
    best, best_angles = joint_bound(obs, harmon)
    limited = {}
    weights = readout.archive(DATA / "dual_weights.json")[str(count)][kind]
    for name, budget in budgets.items():
        cuts = []
        vectors = []
        for q, y in zip(obs, harmon, strict=True):
            high = [0.0, 0.0]
            diag = q["kernel"]
            candidates = []
            for j in reversed(range(len(y))):
                tail = q["tail_norm"] + hypot(*high)
                candidates.append(
                    dict(
                        angle=q["angle"],
                        cut=j,
                        kernel=diag,
                        tail=tail,
                        minimum_integral=lower_integral(q["s_lower"], tail, diag),
                    )
                )
                for spin in (0, 1):
                    high[spin] += abs(y[j]) * budget[j][spin]
                diag -= y[j] ** 2
            cut = max(candidates, key=lambda v: v["minimum_integral"])
            cuts.append(cut)
            vectors.append([v if j <= cut["cut"] else 0.0 for j, v in enumerate(y)])
        bound, angles = joint_bound(cuts, vectors)
        weighted = weighted_lower(obs, harmon, budget, weights[name])
        limited[name] = dict(
            cuts=cuts,
            angles=angles,
            s_lower=bound,
            weighted_lower=weighted,
            required_supply=2.55 + max(weighted, bound) - 1e-8,
        )
    return dict(
        count=count,
        kind=kind,
        g=g,
        order=order,
        quadrature_tail=tails,
        completed_supply=fsum(completed) + total_tail,
        bare_supply_upper=fsum(bare_upper) + total_tail,
        s_lower=best,
        required_supply=2.79 - 0.24 + best,
        bound_angles=best_angles,
        point_bounds=obs,
        partial_wave_limits=limited,
    )


if __name__ == "__main__":
    result = {
        str(n): {
            k: {
                str(order): analyze(n, k, measurements.calibration(n, k), order)
                for order in (144, 224)
            }
            for k in ("raw", "coulomb")
        }
        for n in (34, 36)
    }
    (DATA / "supply.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
