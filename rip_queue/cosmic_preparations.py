"""Matched fresh draws for smaller electron excess and a changed local field curvature."""

import sys
from .clock_transfer import scores, paired
from .cosmic_draws import draw, calibration_spectra
from .parallel_reductions import parents
from .science import evidence, verdict

DRAWS = range(256, 288)
HISTORIES = {
    "previous": (1.0, 0.0125),
    "quarter": (1.0, 0.00625),
    "weaker": (0.5, 0.0125),
    "stronger": (2.0, 0.0125),
}


FRESH = range(288, 352)
MASS_HISTORIES = {
    "previous_small": (1e-29, 1.0, 0.00625),
    "slower": (3e-30, 1.0, 0.00625),
    "faster": (3e-29, 1.0, 0.00625),
    "smaller": (1e-29, 1.0, 0.003125),
}


def run(scale, index, mass_scan=False):
    indices = FRESH if mass_scan else DRAWS
    histories = (
        MASS_HISTORIES if mass_scan else {k: (1e-29, *v) for k, v in HISTORIES.items()}
    )
    if index not in indices:
        raise ValueError("Wrong validation sample")
    p = draw(scale, index)
    results = {}
    for key, fine in (("nominal", False), ("fine", True)):
        panel = {}
        with calibration_spectra(p, refined_control=fine) as read:
            for name, (mass, coupling, excess) in histories.items():
                row = read(
                    mass, coupling, excess, f"fresh-{index}", fine, local_field=True
                )
                panel[name] = scores(row, "candidate")
                ref = scores(row, "standard")
                if "reference" in panel and panel["reference"] != ref:
                    raise ValueError("Changed matched reference")
                panel["reference"] = ref
                evidence(f"{name}-{key}", row)
        results[key] = panel
    evidence(
        "preparations",
        dict(
            scale=scale,
            index=index,
            external=p,
            histories=histories if mass_scan else HISTORIES,
            results=results,
        ),
    )
    verdict("diagnostic")


def summary(scale, mass_scan=False):
    histories = MASS_HISTORIES if mass_scan else HISTORIES
    packets, hashes = parents(
        "cosmic-overnight-history" if mass_scan else "cosmic-small-excess"
    )
    draws = {}
    for p, files in packets:
        r = files["preparations.json"]
        i = r["index"]
        if (
            p != {"scale": scale, "index": i}
            or r["external"] != draw(scale, i)
            or r["scale"] != scale
        ):
            raise ValueError("Mixed inputs")
        draws[i] = r["results"]
    if set(draws) != set(FRESH if mass_scan else DRAWS):
        raise ValueError("Incomplete paired sample")
    evidence(
        "preparation-comparison",
        dict(
            inputs=hashes,
            scale=scale,
            models={name: paired(draws, name) for name in histories},
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    if sys.argv[1] == "mass":
        if len(sys.argv) == 3:
            summary(sys.argv[2], True)
        else:
            run(sys.argv[2], int(sys.argv[3]), True)
    elif len(sys.argv) == 2:
        summary(sys.argv[1])
    else:
        run(sys.argv[1], int(sys.argv[2]))
