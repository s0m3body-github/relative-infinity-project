"""Fixed comparisons for total photon counts and the held-out flux records."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from .. import finite, reference
from ..analyse import acceptance_sensitivity
from ..apparatus import CAL
from ..traces.analyse import TARGET, fitted_delay
from ..traces.analyse import measurements as trace_measurements
from ..traces.models import finite_trace, sample, standard_trace
from .model import Pulse, effects, line_modes, literal

HERE = Path(__file__).resolve().parent
BRANCHES = ("all", "g", "e")
PREDICTORS = ("literal", "projected", "full", "finite", "standard")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(out, name, rows):
    with (out / name).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def instant(pulse, times):
    """Full-line carrier interference and fluorescence with a terminal readout."""
    a = pulse.apparatus
    up = a.bath_excited * a.relaxation_rate
    down = a.relaxation_rate - up
    tr = a.relaxation_rate / 2 + a.dephasing_rate

    def generator(t):
        w = a.omega(t, pulse.angle_pi * np.pi) / 2
        return np.array(
            [[-up, -w, -w, down], [w, -tr, 0, -w], [w, 0, -tr, -w], [up, w, w, -down]]
        )

    initial = [1 - a.initial_excited, 0.0, 0.0, a.initial_excited]
    end_effects = np.vstack([e for e in effects().values()])
    terminal = np.zeros((len(end_effects), 4))
    terminal[:, [0, 3]] = end_effects

    def back(t, v):
        return -(v.reshape(-1, 4) @ generator(t)).ravel()

    def integrate(rhs, interval, v):
        sol = solve_ivp(
            rhs,
            interval,
            v,
            method="DOP853",
            dense_output=True,
            max_step=a.pulse_us / 40,
            rtol=1e-10,
            atol=1e-12,
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.sol

    forward = integrate(lambda t, v: generator(t) @ v, (0, a.pulse_us), initial)
    backward = integrate(back, (a.pulse_us, 0), terminal.ravel())
    jump = np.array([[0.0, -np.sqrt(a.line_rate)], [0.0, 0.0]])
    p = terminal @ forward(a.pulse_us)
    parts = {}
    for t in times:
        rho = forward(t).reshape(2, 2)
        eff = backward(t).reshape(-1, 4)
        carrier = pulse.beta * pulse.mode(t)
        amp = eff @ (jump @ rho).ravel() / p
        emission = eff @ (jump @ rho @ jump.T).ravel() / p
        for i, rule in enumerate(effects()):
            sl = slice(3 * i, 3 * i + 3)
            parts[float(t), rule] = (2 * carrier * amp[sl] / 1000, emission[sl] / 1000)
    return parts


def signed(row, predictions):
    row.update(predictions)
    row.update(
        {k + "_minus_observed": v - row["observed"] for k, v in predictions.items()}
    )
    row.update(
        literal_minus_standard=predictions["literal"] - predictions["standard"],
        literal_minus_finite=predictions["literal"] - predictions["finite"],
        projected_minus_full=predictions["projected"] - predictions["full"],
        finite_minus_standard=predictions["finite"] - predictions["standard"],
        full_minus_standard=predictions["full"] - predictions["standard"],
    )
    return row


def summarize(records, keys, maximum=False):
    groups = defaultdict(list)
    for row in records:
        groups[tuple(row[k] for k in keys)].append(row)
    return [
        {
            **dict(zip(keys, group)),
            "points": len(rows),
            **{k: rms([r[k + "_minus_observed"] for r in rows]) for k in PREDICTORS},
            **(
                {
                    k + "_max_abs": max(abs(r[k + "_minus_observed"]) for r in rows)
                    for k in PREDICTORS
                }
                if maximum
                else {}
            ),
        }
        for group, rows in sorted(groups.items())
    ]


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    measurements = read(HERE.parent / "measurements.csv")
    traces = [
        r
        for r in read(HERE.parent / "traces/predictions.csv")
        if r["split"] == "holdout"
    ]
    angles = sorted({float(r["angle_pi"]) for r in measurements + traces})
    all_modes, osc = {}, {}
    census = []
    for angle in angles:
        pulse = Pulse(angle)
        all_modes[angle] = line_modes(pulse)
        osc[angle] = literal(pulse)
        for rule, rr in all_modes[angle].items():
            for i, branch in enumerate(BRANCHES):
                census.append(
                    dict(
                        angle_pi=angle,
                        rule=rule,
                        branch=branch,
                        incident=pulse.beta**2,
                        literal_excess=osc[angle][rule][i],
                        **{k: float(v[i]) for k, v in rr.items()}
                    )
                )
    save(out, "mode_counts.csv", census)
    integrated = []
    for r in measurements:
        angle = float(r["angle_pi"])
        for rule, ap in (("nominal", CAL), ("acceptance", acceptance_sensitivity())):
            fin = finite.predict(angle, apparatus=ap)
            std = reference.predict(angle, apparatus=ap)
            modes = all_modes[angle][rule]
            for i, branch in enumerate(BRANCHES):
                preds = dict(
                    literal=osc[angle][rule][i],
                    projected=modes["mode_excess"][i],
                    full=modes["total_excess"][i],
                    finite=fin[i],
                    standard=std[i],
                )
                integrated.append(
                    signed(
                        dict(
                            angle_pi=angle,
                            branch=branch,
                            rule=rule,
                            observed=float(r[branch]),
                        ),
                        preds,
                    )
                )
    save(out, "integrated.csv", integrated)
    save(
        out,
        "integrated_scores.csv",
        summarize(integrated, ("rule", "branch"), maximum=True),
    )
    delay = fitted_delay()
    resolved = []
    branches = []
    for angle in sorted({float(r["angle_pi"]) for r in traces}):
        rows = [r for r in traces if float(r["angle_pi"]) == angle]
        pulse = Pulse(angle)
        figure = rows[0]["figure"]
        points = {
            t: z
            for (fig, a, t), z in trace_measurements().items()
            if fig == figure and a == angle and 12 <= t <= 388
        }
        ts = sorted((t - delay) / 1000 for t in points)
        parts = instant(pulse, ts)
        for rule, ap in (("nominal", CAL), ("acceptance", acceptance_sensitivity())):
            fin = finite_trace(angle, 1024, ap)
            std = standard_trace(angle, 1024, ap)
            for tick, z in points.items():
                t = (tick - delay) / 1000
                f = pulse.mode(t) ** 2 / 1000
                carrier, emission = parts[t, rule]
                for i, b in enumerate(BRANCHES[1:], start=1):
                    if b in z:
                        preds = dict(
                            literal=f * (pulse.beta**2 + osc[angle][rule][i]),
                            projected=f
                            * (
                                pulse.beta**2 + all_modes[angle][rule]["mode_excess"][i]
                            ),
                            full=f * pulse.beta**2 + carrier[i] + emission[i],
                            finite=sample(fin, tick - delay)[i],
                            standard=sample(std, tick - delay)[i],
                        )
                        branches.append(
                            signed(
                                dict(
                                    angle_pi=angle,
                                    time_ns=tick,
                                    rule=rule,
                                    branch=b,
                                    observed=z[b],
                                ),
                                preds,
                            )
                        )
        for r in rows:
            t = (float(r["time_ns"]) - delay) / 1000
            f = pulse.mode(t) ** 2 / 1000
            contrast = r["observable"] == "e_minus_g"

            def selected(x):
                return x[2] - x[1] if contrast else x[0]

            for rule in effects():
                m = all_modes[angle][rule]
                carrier, emission = parts[t, rule]
                background = 0.0 if contrast else f * pulse.beta**2
                l = background + f * selected(osc[angle][rule])
                pr = background + f * selected(m["mode_excess"])
                full = background + selected(carrier) + selected(emission)
                interf = selected(carrier) - f * selected(m["interference"])
                fluct = selected(emission) - f * selected(m["mode_fluctuations"])
                if abs(full - pr - interf - fluct) > 1e-12:
                    raise ArithmeticError("Flux budget")
                preds = dict(
                    literal=l,
                    projected=pr,
                    full=full,
                    finite=float(r["finite_" + rule]),
                    standard=float(r["standard_" + rule]),
                )
                resolved.append(
                    signed(
                        dict(
                            angle_pi=angle,
                            time_ns=int(float(r["time_ns"])),
                            rule=rule,
                            observable=r["observable"],
                            window=r["window"],
                            observed=float(r["observed"]),
                            shape_per_ns=f,
                            missing_interference=interf,
                            missing_fluctuations=fluct,
                        ),
                        preds,
                    )
                )
    save(out, "traces.csv", resolved)
    save(out, "branch_traces.csv", branches)
    save(out, "branch_scores.csv", summarize(branches, ("rule", "angle_pi", "branch")))
    save(out, "by_window.csv", summarize(resolved, ("rule", "window", "observable")))
    by_angle = summarize(resolved, ("rule", "angle_pi", "observable"))
    save(out, "by_angle.csv", by_angle)
    summary = []
    for rule in effects():
        for ob in ("all", "e_minus_g"):
            matching = [
                r for r in by_angle if r["rule"] == rule and r["observable"] == ob
            ]
            summary.append(
                dict(
                    rule=rule,
                    observable=ob,
                    angles=len(matching),
                    **{
                        k + s: stat([r[k] for r in matching])
                        for k in PREDICTORS
                        for s, stat in (
                            ("_rms", rms),
                            ("_pass", lambda a: sum(x <= TARGET for x in a)),
                        )
                    }
                )
            )
    save(out, "trace_scores.csv", summary)
    shape_limits(out, [r for r in resolved if r["rule"] == "nominal"])


def shape_limits(out, records):
    """Optimistic per-observable fit and simultaneous necessary rank-one bound."""
    floors = []
    ranks = []
    for angle in sorted({r["angle_pi"] for r in records}):
        rows = [r for r in records if r["angle_pi"] == angle]
        series = []
        for ob in ("all", "e_minus_g"):
            z = [r for r in rows if r["observable"] == ob]
            s, y = np.array([[r["shape_per_ns"], r["observed"]] for r in z]).T
            c = (s @ y) / (s @ s)
            floor = rms(y - c * s)
            floors.append(
                dict(
                    angle_pi=angle,
                    observable=ob,
                    points=len(z),
                    best_count=c,
                    rms_floor=floor,
                    over_target=floor > TARGET,
                    interference_rms=rms([r["missing_interference"] for r in z]),
                    fluctuations_rms=rms([r["missing_fluctuations"] for r in z]),
                )
            )
            series.append({r["time_ns"]: r["observed"] for r in z})
        shared = sorted(series[0].keys() & series[1].keys())
        measured = np.array([[s[t] for s in series] for t in shared])
        smallest = np.linalg.svd(measured, compute_uv=False)[-1]
        lower = smallest / np.sqrt(sum(map(len, series)))
        ranks.append(
            dict(
                angle_pi=angle,
                shared_times=len(shared),
                all_count=len(series[0]),
                contrast_count=len(series[1]),
                max_rms_lower_bound=lower,
                over_target=lower > TARGET,
            )
        )
    save(out, "shape_floor.csv", floors)
    save(out, "rank_floor.csv", ranks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/drive-pulse-mode"))
    main(parser.parse_args().out)
