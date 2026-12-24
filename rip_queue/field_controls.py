"""Reproduce the two-field controls through the durable queue, including the readout."""

import sys
from foundations.five_dimensional_model.clock_and_fall.charged_pair import (
    experiment,
    followup,
    polygon,
    report,
    solar,
    bounds,
)
from .science import evidence, verdict

BRANCHES = {
    "geometry": experiment.scan,
    "response": experiment.scan,
    "joint": followup.run,
    "trace": followup.run,
    "rays": polygon.scan,
    "limits": polygon.scan,
}


def evaluate():
    from .parallel_reductions import parents

    packets, hashes = parents("field-controls")
    runs = {p["branch"]: files["panel.json"] for p, files in packets}
    if set(runs) != set(BRANCHES) | {"clocks"}:
        raise ValueError("Incomplete controls")
    measured = runs.pop("clocks")
    check = report.crosscheck({key: panel["rows"] for key, panel in runs.items()})
    if (
        len(measured["rows"]) != 69
        or abs(measured["fit"]["gr_chi2"] - 74.640189484) >= 1e-8
    ):
        raise ValueError("Solar fit changed")
    consistent = (
        check["polygon"]["checked"] == 16
        and check["joint"]["max_tide_error"] < 1e-9
        and check["trace"]["max_errors"][-1] < 2e-5
        and check["geometry"]["count"] == 3321
        and check["response"]["count"] == 1025
        and check["joint"]["count"] == 72
        and check["trace"]["count"] == 2860
        and check["polygon"]["count"] == 7625
        and measured["fit"]["contrast"]["widths"] > 1e7
    )
    evidence(
        "controls",
        dict(
            check=check,
            solar=measured["fit"],
            inputs=hashes,
            meaning="Pass means reproduction of the published-data fit and synthetic controls, including the excluded solar law.",
        ),
    )
    verdict("pass" if consistent else "gap")


def main(branch):
    if branch == "score":
        return evaluate()
    if branch == "clocks":
        fit, rows = solar.compare()
        panel = dict(
            fit=fit,
            rows=rows,
            intervals={k: list(map(float, v)) for k, v in bounds.enclosure().items()},
        )
    else:
        panel = BRANCHES[branch](branch)
    evidence("panel", panel)
    verdict("diagnostic")


if __name__ == "__main__":
    main(sys.argv[1])
