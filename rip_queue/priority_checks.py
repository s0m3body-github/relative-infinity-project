"""Queue adapters for the published Stanford geometry and the two frozen parity preparations."""

from collections import Counter
import sys
from .data import save, sha
from .science import evidence, verdict, work


def parity(preparation):
    from simulator.evidence import evaluate
    from simulator.parity import assess

    audit = assess(evaluate(preparation), preparation)
    path = work() / "raw/parity.json"
    save(path, audit)
    evidence(
        "parity",
        dict(
            preparation=preparation,
            cases=audit["cases"],
            reference_passing=audit["reference_passing_cases"],
            open_targets=audit["open_targets"],
            outcomes=dict(Counter(r["status"] for r in audit["targets"])),
            protocols_to_review=audit["protocols_to_review"],
            sha256=sha(path),
        ),
    )
    verdict("gap" if audit["numerical_gate"] == "open" else "pass")


if __name__ == "__main__":
    if sys.argv[1] == "stanford":
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.sensitivity import (
            analyse,
        )

        evidence("joint-survey", analyse())
        verdict("diagnostic")
    elif sys.argv[1] == "nonlinear":
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.nonlinear_survey import (
            investigate,
        )

        evidence("geometries", investigate(int(sys.argv[2])))
        verdict("diagnostic")
    elif sys.argv[1] == "parity":
        parity(sys.argv[2])
    elif sys.argv[1] == "tg-direction":
        from foundations.five_dimensional_model.clock_and_fall.tg_direction import geometry

        evidence("geometry", geometry())
        verdict("diagnostic")
    elif sys.argv[1] == "stanford-direction-score":
        from .parallel_reductions import parents
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.directional_bound import split_test

        packets, hashes = parents("stanford-direction-ball")
        series = {}
        for params, files in packets:
            row = files["survey-ball.json"]
            if params["resolution"] != sys.argv[2] or params["reading"] != row["case"]:
                raise ValueError("Mixed Stanford placement protocols")
            series[row["case"]] = row
        control = sys.argv[3] if len(sys.argv) > 3 else "wide-control"
        if set(series) != {"upper-431", "upper-895", control}:
            raise ValueError("Missing Stanford phase")
        result = split_test(series["upper-431"], series[control], control.replace("-", "_"))
        evidence("signed-comparison", dict(**result, inputs=hashes,
                 upper_895_forecasts=series["upper-895"]["forecasts"]))
        verdict("gap" if result["excluded_all_real_gains"] else "diagnostic")
    elif sys.argv[1] == "stanford-direction-ball":
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.directional_bound import bound

        evidence("survey-ball", bound(*sys.argv[2:]))
        verdict("diagnostic")
    elif sys.argv[1] == "stanford-direction":
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.directional_response import analyse

        evidence("directional-phase", analyse(*sys.argv[2:]))
        verdict("diagnostic")
    elif sys.argv[1] == "shell-capacity":
        import json
        from foundations.five_dimensional_model.clock_and_fall import capacity

        evidence("shell-capacity", json.loads(json.dumps(capacity.experiment(), default=capacity.stored)))
        verdict("diagnostic")
    else:
        raise SystemExit("Unknown priority experiment")
