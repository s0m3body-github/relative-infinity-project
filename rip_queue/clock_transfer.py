"""Transfer a frozen cosmological electron history to clocks and differential fall."""

from functools import lru_cache
import json
import sys

from cosmology.expansion_rate.acoustic.recombination.scalar import bounds
from cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks.records import (
    HERE,
)
from .cosmic_draws import SEED, calibration_spectra, decisions, draw, frequency
from .parallel_reductions import parents
from .science import evidence, verdict

WITNESSES = (61, 76, 92, 111)
FRESH = range(128, 256)
EXCESSES = {"original": 0.025, "half": 0.0125}


def reading(prediction, observed, se):
    residual = prediction - observed
    pull = residual / se
    return dict(
        prediction=prediction,
        observed=observed,
        se=se,
        residual=residual,
        pull=pull,
        passes=bool(abs(pull) <= 1.96),
    )


@lru_cache(maxsize=1)
def clock_fits():
    exact = json.loads((HERE / "clock-fits.json").read_bytes())
    intervals = json.loads((HERE / "interval-fits.json").read_bytes())["optical_to_cs"]
    fits = {}
    for name, row, errors in (
        ("primary", exact["bipm"], "errors"),
        ("free_era", exact["checks"]["instrument and reference era"], "errors"),
        ("full_instrument", intervals["all, instrument"], "se"),
        ("full_era", intervals["all, instrument and era"], "se"),
        (
            "full_evaluation",
            intervals["B by cited evaluation, instrument and era"],
            "se",
        ),
    ):
        fits[name] = (row["drift"], row[errors][0])
    return fits


def clock_scores(drift):
    return {name: reading(drift, *fit) for name, fit in clock_fits().items()}


def flight_score(beta):
    observed, se, _, _ = bounds.flight_limit()
    return reading(float(bounds.earth_eta(beta)), observed, se)


def scores(row, who):
    windows = decisions(row, who)
    if who == "candidate":
        drift = row["ytterbium"]["predicted"]
        beta = row["local_field"]["beta"]
    else:
        drift = row["ytterbium"]["reference"]
        beta = 0.0
    return dict(
        windows=windows,
        six=all(windows.values()),
        clocks=clock_scores(drift),
        flight=flight_score(beta),
    )


def run(scale, index):
    if index not in FRESH and not (scale == "red" and index in WITNESSES):
        raise ValueError("Draw belongs to neither the replication nor the four replays")
    p = draw(scale, index)
    results = {}
    for resolution, fine in (("nominal", False), ("fine", True)):
        panel = {}
        with calibration_spectra(p, refined_control=fine) as read:
            for name, excess in EXCESSES.items():
                row = read(1e-29, 1, excess, f"draw-{index}", fine, local_field=True)
                panel[name] = scores(row, "candidate")
                standard = scores(row, "standard")
                if "reference" in panel and panel["reference"] != standard:
                    raise ValueError("The fixed-mass comparison changed between fields")
                panel["reference"] = standard
                evidence(f"{name}-{resolution}", row)
        results[resolution] = panel
    evidence(
        "clock-transfer",
        dict(
            scale=scale,
            index=index,
            seed=SEED,
            inputs=p,
            mass_eV=1e-29,
            coupling=1,
            initial_excesses=EXCESSES,
            results=results,
        ),
    )
    verdict("diagnostic")


def accepted(row):
    seven = row["six"] and row["clocks"]["primary"]["passes"]
    return {
        "six": row["six"],
        "seven": seven,
        "eight": seven and row["flight"]["passes"],
    }


def paired(draws, candidate, reference="reference"):
    """Keep the same draw and require both numerical resolutions for each model."""
    category = {
        (True, True): "both",
        (True, False): "field_only",
        (False, True): "reference_only",
        (False, False): "neither",
    }
    counts = {}
    for criterion in ("six", "seven", "eight"):
        groups = {
            key: [] for key in ("both", "field_only", "reference_only", "neither")
        }
        changes = {name: [] for name in (candidate, reference)}
        for i, record in sorted(draws.items()):
            passed = []
            for model in (candidate, reference):
                nominal = accepted(record["nominal"][model])[criterion]
                fine = accepted(record["fine"][model])[criterion]
                if nominal != fine:
                    changes[model].append(i)
                passed.append(nominal and fine)
            groups[category[tuple(passed)]].append(i)
        both = len(groups["both"])
        counts[criterion] = dict(
            **groups,
            resolution_changes=changes,
            field_rate=frequency(both + len(groups["field_only"]), len(draws)),
            reference_rate=frequency(both + len(groups["reference_only"]), len(draws)),
        )
    return counts


def summarize(scale):
    packets, hashes = parents("cosmic-clock-transfer")
    fresh, replays = {}, {}
    for params, files in packets:
        row = files["clock-transfer.json"]
        i = params["index"]
        if (
            row["scale"] != scale
            or params["scale"] != scale
            or row["index"] != i
            or row["seed"] != SEED
            or row["inputs"] != draw(scale, i)
            or row["initial_excesses"] != EXCESSES
            or row["mass_eV"] != 1e-29
            or row["coupling"] != 1
        ):
            raise ValueError("Unmatched field, calibration or draw")
        (fresh if i in FRESH else replays)[i] = row["results"]
    if set(fresh) != set(FRESH) or set(replays) != (
        set(WITNESSES) if scale == "red" else set()
    ):
        raise ValueError("Incomplete replication or replay")
    comparisons = {name: paired(fresh, name) for name in EXCESSES}
    comparisons["half_against_original"] = paired(fresh, "half", "original")
    evidence(
        "clock-transfer-scores",
        dict(
            scale=scale,
            seed=SEED,
            fresh=comparisons,
            original_draw_replays=replays,
            inputs=hashes,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    task, scale, *args = sys.argv[1:]
    if task == "draw":
        run(scale, int(args[0]))
    elif task == "summarize":
        summarize(scale)
    else:
        raise ValueError("Use draw or summarize")
