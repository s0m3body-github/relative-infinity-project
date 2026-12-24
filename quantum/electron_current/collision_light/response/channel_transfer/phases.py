"""Use published 54.4 eV 2p phases to diagnose the photon without changing channel norms."""

from collections import defaultdict
from copy import deepcopy
from math import cos, hypot, pi, radians, sqrt

from ... import angular, readout, records
from .. import benchmark
from . import measurements


def replace(run, scheme, branch, through, share=1.0):
    if (
        scheme not in ("70", "80")
        or branch not in ("both", "minus", "plus", "direction", "full")
        or not 0 <= through <= 4
        or not 0 <= share <= 1
        or (share != 1 and branch != "full")
    ):
        raise ValueError("Choose a published matrix and 2p branch through J=0..4")
    key = "54.4"
    blocks = run["partials"][key].copy()
    result = dict(run, partials={**run["partials"], key: blocks})
    for j in range(through + 1):
        blocks[str(j)] = deepcopy(blocks[str(j)])
    groups = defaultdict(list)
    errors = {}
    for row in records.rows(measurements.HERE / "phase54.csv"):
        J, s, j = (int(row[k]) for k in ("J", "spin", "j"))
        if J > through or (branch == "minus" and j > J) or (branch == "plus" and j < J):
            continue
        c = next(c for c in blocks[str(J)]["columns"] if c[:2] == [2, j])
        mag = abs(complex(*c[2 + s]))
        t, delta = benchmark.published(row, scheme)
        if branch == "full":
            ki = sqrt(2 * 54.4 / readout.HARTREE_EV)
            levels = run["target"]["energies"]
            kf = sqrt(ki * ki + 2 * (levels[0] - levels[2]))
            factor = 2 * pi * sqrt(ki * kf)
            z = (1 - share) * complex(*c[2 + s]) - 1j * share * factor * t
            c[2 + s] = [z.real, z.imag]
            errors[J, s, j] = share * factor * delta
            continue
        key = (J, s) if branch == "direction" else (J, s, j)
        groups[key].append((c, mag, t, delta))
    for key, group in groups.items():
        J, s = key[:2]
        length = hypot(*(mag for _, mag, _, _ in group))
        published_length = hypot(*(abs(t) for _, _, t, _ in group))
        ratio = hypot(*(d for _, _, _, d in group)) / published_length
        if not ratio < 1:
            raise ValueError("The published precision leaves the direction unresolved")
        # A ball of radius delta subtends at most asin(delta / published_length).
        error = length * ratio * sqrt(2 / (1 + sqrt(1 - ratio * ratio)))
        for c, _, t, _ in group:
            j = c[1]
            if (J, s, j) in errors:
                raise ValueError("Duplicate published channel")
            # Eq. (44): excitation S is proportional to -iT at common final momentum.
            z = -1j * length * t / published_length
            c[2 + s] = [z.real, z.imag]
            errors[J, s, j] = error
    return result, errors


def reading(run, errors, angle):
    energy = 54.4
    ki = sqrt(2 * energy / readout.HARTREE_EV)
    ground, _, p = run["target"]["energies"]
    kf = sqrt(ki * ki + 2 * (ground - p))
    values = readout.amplitudes(run, energy, angle)
    cosine = cos(radians(angle))
    trace_low = trace_high = numerator = delta_n = 0.0
    for spin, weight in enumerate(readout.SPIN_WEIGHTS):
        norm = []
        error = []
        for m in (0, 1):
            wave = values[2 + m][1][spin]
            e = sum(
                delta
                * sqrt(pi * (2 * J + 1) / (ki * kf))
                * abs(angular.cg(1, m, j, -m, J) * angular.harmonic(j, -m, cosine))
                for (J, s, j), delta in errors.items()
                if s == spin and j >= m
            )
            norm.append(abs(wave))
            error.append(e)
            factor = (kf / ki) * weight * (1 if m == 0 else 2)
            trace_low += factor * max(0, abs(wave) - e) ** 2
            trace_high += factor * (abs(wave) + e) ** 2
        w = (kf / ki) * weight
        numerator += w * (values[3][1][spin] * values[2][1][spin].conjugate()).real
        delta_n += w * (norm[0] * error[1] + norm[1] * error[0] + error[0] * error[1])
    if trace_low <= 0:
        raise ValueError("Unresolved 2p denominator")
    observable = readout.intensities(run, energy, angle)
    possible = [
        n / d
        for n in (numerator - delta_n, numerator + delta_n)
        for d in (trace_low, trace_high)
    ]
    return dict(
        angle_deg=angle,
        two_p=observable["two_p"],
        two_p_interval=[trace_low, trace_high],
        real=observable["real"],
        real_interval=[min(possible), max(possible)],
    )


def diagnostic():
    base = measurements.model_run(profile="orbital")
    out = []
    for scheme in ("70", "80"):
        for branch, through in [("both", j) for j in range(5)] + [
            ("minus", 4),
            ("plus", 4),
            ("direction", 4),
            ("full", 4),
        ]:
            run, errors = replace(base, scheme, branch, through)
            out.append(
                dict(
                    published_states=scheme,
                    branch=branch,
                    through_J=through,
                    minimum_remaining_probability=min(
                        1
                        - sum(
                            abs(complex(*c[s]) + (c[0] == 0)) ** 2
                            for c in block["columns"]
                        )
                        for J, block in run["partials"]["54.4"].items()
                        for s in (2, 3)
                        if int(J) <= through
                    ),
                    readings=[reading(run, errors, a) for a in (20, 30, 140)],
                )
            )
    return out


def witness(share):
    """Retrospective witness on the complex segment between two calculations."""
    base = measurements.model_run(profile="orbital")
    out = []
    for scheme in ("70", "80"):
        run, errors = replace(base, scheme, "full", 4, share=share)

        def predict(e, a, path):
            return readout.intensities(run, e, a)

        controls = {}
        for r in (
            measurements.orbitals(predict),
            records.corrected(predictor=predict),
            records.stokes(predictor=predict),
        ):
            controls[r["case"]] = {
                "within": r["metrics"]["within"],
                "reference_only": [
                    p["setting"]
                    for p in r["comparison"]["points"]
                    if abs(p["observed"] - p["standard"]) <= 2 * p["observed_se"]
                    and abs(p["observed"] - p["hajduch"]) > 2 * p["observed_se"]
                ],
            }
        out.append(
            dict(
                published_states=scheme,
                share=share,
                controls=controls,
                readings=[reading(run, errors, a) for a in (20, 30, 140)],
            )
        )
    return out


def interpolation():
    """Find sufficient integer-percent shares under both printed precision budgets."""
    from . import certificate

    check = certificate.exclusion()
    base = measurements.model_run(profile="orbital")
    allowed = []
    for percent in range(101):
        valid = True
        for scheme in ("70", "80"):
            run, errors = replace(base, scheme, "full", 4, share=percent / 100)
            for a, k, band in (
                (20, "two_p_interval", check["p20_band"]),
                (30, "real_interval", check["real30_band"]),
            ):
                lo, hi = reading(run, errors, a)[k]
                if lo < band[0] or hi > band[1]:
                    valid = False
                    break
            if not valid:
                break
        if valid:
            allowed.append(percent)
    controls = {p: witness(p / 100) for p in allowed}
    transferred = [
        p
        for p, rows in controls.items()
        if all(
            not item["reference_only"]
            for row in rows
            for item in row["controls"].values()
        )
    ]
    return dict(
        sufficient_integer_percentages=allowed,
        one_fifth=witness(0.2),
        with_all_reference_controls=transferred,
        rounding_and_control_checks=controls,
    )
