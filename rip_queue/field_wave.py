"""Commission, run and score the conserved pulse study on the shared queue."""

from itertools import product
import os
import sys
import numpy as np
from .science import evidence, verdict, work

MODES = ("supported", "unsupported", "driven")
GRID = ("n", "mode", "radius", "power", "frequency", "speed", "temporal")
LEVELS = (64, 128, 256, 512)


def combinations(n, mode, pilot):
    axes = (
        [n],
        [mode],
        ["0.75"] if pilot else ["0.75", "0.5"],
        [3] if pilot else [3, 6],
        [3] if pilot else [3, 7],
        ["1", "0.8"],
        [1] if pilot else [1, 2],
    )
    return [dict(zip(GRID, values)) for values in product(*axes)]


def assess(packets, n, mode, pilot):
    def key(params):
        return tuple(params[k] for k in GRID)

    expected = combinations(n, mode, pilot)
    indexed = {key(p): files["wave.json"] for p, files in packets}
    if set(indexed) != set(map(key, expected)) or len(packets) != len(expected):
        raise ValueError("Missing or repeated propagation panel")
    rows = []
    for p in expected:
        raw = indexed[key(p)]
        trace = raw["traces"]
        steps = p["n"] * p["temporal"]
        if any(len(z) != steps + 1 for z in trace.values()) or raw["steps"] != steps:
            raise ValueError("Trace belongs to a different grid")
        peaks = raw["peaks"]
        consistent = (
            raw["energy_error"] < 1e-8
            and raw["gauss"] < 1e-8
            and abs(raw["static_charge"]) < 1e-10
            and abs(raw["mass_dipole"] - float(mode == "unsupported")) < 1e-10
            and all(peak > 0 for peak in peaks.values())
        )
        row = {k: v for k, v in raw.items() if k not in ("traces", "residuals")}
        row.update(
            params=p,
            numerics=consistent,
            relative_max=max((e or 0.0) for e in raw["relative"].values()),
            instant_worse={
                k: raw["instant_error"][k] > v for k, v in raw["errors"].items()
            },
            clock_speed_resolved=all(
                raw["wrong_speed_error"][k] > raw["errors"][k]
                for k in ("clock", "slant_clock")
            ),
            signed={k: trace[k][:: steps // 64] for k in trace},
        )
        rows.append(row)
    return dict(
        n=n,
        mode=mode,
        rows=rows,
        integrity=all(r["numerics"] for r in rows),
        largest_relative_error=max(r["relative_max"] for r in rows),
        below_one_percent=sum(r["relative_max"] < 0.01 for r in rows),
        clocks_favour_correct_speed=sum(r["clock_speed_resolved"] for r in rows),
    )


def combine(panels, pilot):
    levels = LEVELS[:2] if pilot else LEVELS
    required = set(product(levels, MODES))
    if {(p["n"], p["mode"]) for p in panels} != required or len(panels) != len(
        required
    ):
        raise ValueError("All grid sizes and controls required")

    def key(params):
        return tuple(params[k] for k in GRID)

    runs = {key(r["params"]): r for panel in panels for r in panel["rows"]}

    def difference(x, y):
        return {k: float(np.max(np.abs(np.subtract(v, y[k])))) for k, v in x.items()}

    sequences = []
    for mode in MODES:
        for params in combinations(levels[-1], mode, pilot):
            rows = [runs[key(dict(params, n=n))] for n in levels]
            fine = rows[-1]
            signals = fine["signed"]
            successive = [
                difference(y["signed"], x["signed"]) for x, y in zip(rows, rows[1:])
            ]
            comparison = {}
            for other in MODES:
                if mode == "supported" and other != mode:
                    comparison[other] = difference(
                        signals, runs[key(dict(params, mode=other))]["signed"]
                    )
            if not pilot and params["temporal"] == 2:
                comparison["larger_step"] = difference(
                    signals, runs[key(dict(params, temporal=1))]["signed"]
                )
            sequences.append(
                dict(
                    params=params,
                    relative_by_grid=[r["relative"] for r in rows],
                    common_time_differences=successive,
                    control_differences=comparison,
                    clock_integrals=[r["clock_integral"] for r in rows],
                    better_than_instantaneous=fine["instant_worse"],
                    resolves_speed=fine["clock_speed_resolved"],
                    below_one_percent=fine["relative_max"] < 0.01,
                    numerics=all(r["numerics"] for r in rows),
                )
            )
    return dict(
        levels=levels,
        sequences=sequences,
        integrity=all(r["numerics"] for r in sequences),
        finest_below_one_percent=sum(r["below_one_percent"] for r in sequences),
        finest_resolve_speed=sum(r["resolves_speed"] for r in sequences),
        finest_favour_retarded_all_sensors=sum(
            all(r["better_than_instantaneous"].values()) for r in sequences
        ),
        meaning="Numerical comparison only. Compare retarded and instantaneous propagation at fixed emitter motion. Signed traces in parent packets. No empirical score.",
    )


def main(action, *args):
    if action == "solve":
        from .progress import report

        os.environ["NUMBA_NUM_THREADS"] = "1"
        os.environ["NUMBA_CACHE_DIR"] = str(work() / "scratch/numba")
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.pulse.solve import (
            run,
        )

        n, mode, radius, power, frequency, speed, temporal = args
        report(0, int(n) * int(temporal), "time steps")
        data = run(
            int(n),
            float(radius),
            int(power),
            int(frequency),
            float(speed),
            mode,
            int(temporal),
            progress=report,
        )
        evidence("wave", data)
        verdict("diagnostic")
        return
    from .parallel_reductions import parents

    pilot = args[0] == "pilot"
    if action == "panel":
        n, mode = int(args[1]), args[2]
        packets, hashes = parents("pulse-grid-" + str(n))
        result = assess(packets, n, mode, pilot)
        passed = result["integrity"]
    elif action == "score":
        packets, hashes = parents("pulse-panel")
        result = combine([files["panel.json"] for params, files in packets], pilot)
        passed = result["integrity"] and (
            pilot or result["finest_below_one_percent"] == len(result["sequences"])
        )
    else:
        raise ValueError(action)
    evidence(action, dict(result, inputs=hashes))
    verdict(
        ("diagnostic" if pilot or action == "panel" else "pass") if passed else "gap"
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
