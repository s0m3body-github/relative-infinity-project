"""Predict six instrument readings on common draws from the external calibrations."""

from contextlib import contextmanager
from functools import partial
import json
from pathlib import Path
import sys
import tempfile
import numpy as np
from scipy.stats import beta
from cosmology.expansion_rate.acoustic import distances, records as acoustic
from cosmology.expansion_rate.acoustic.recombination import evolve
from cosmology.expansion_rate.acoustic.recombination.supplies.growth import (
    records,
    spectra,
)
from .cosmic_alternatives import Solver, field_readings
from .parallel_reductions import parents
from .science import dataset, evidence, verdict, work

SEED = 20261207
SAMPLES = 128
MASSES = (29, 30)


def draw(scale, index):
    name = {"high": "galaxy electron", "red": "red-giant electron"}[scale]
    names, mean, covariance = evolve.controls(name)
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([SEED, index])))
    sample = mean + np.linalg.cholesky(covariance) @ rng.standard_normal(len(names))
    return dict(zip(names, map(float, sample), strict=True))


def decisions(row, who):
    sky = row[who + "_sky"]
    ruler = row["acoustic" if who == "candidate" else "standard_acoustic"]
    results = {
        "acoustic": ruler["chi2"] <= acoustic.THRESHOLD,
        "desi": sky["desi"]["chi2"] <= records.LIMIT,
        "act": sky["act"]["chi2"] <= records.LIMIT,
    }
    for clock in ("methanol", "ytterbium"):
        data = row[clock]
        value = data["predicted" if who == "candidate" else "reference"]
        results[clock] = abs(value - data["measured"]) <= 1.96 * data["se"]
    y = row["firas"]["total_micro_y" if who == "candidate" else "reference"]
    results["firas"] = abs(y) <= row["firas"]["limit"]
    return {name: bool(passed) for name, passed in results.items()}


def frequency(k, n):
    low = float(beta.ppf(0.025, k, n - k + 1)) if k else 0.0
    high = float(beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0
    return dict(count=k, draws=n, fraction=k / n, interval_95=[low, high])


@contextmanager
def calibration_spectra(p, *, refined_control=False):
    """Share the two conventional spectra across fields on exactly these inputs."""
    src = dataset("cosmic-transfer") / "build/brain-compute/parallel/cosmic"
    obs = records.archive()["observations"]
    fid = spectra.read_spectrum(src / "fiducial.npz")
    with np.load(src / "desi-window.npz") as windows:
        k, window = windows["k"], windows["window"]
    rows, cov = distances.observations()
    with tempfile.TemporaryDirectory(dir=work() / "scratch") as path:
        root = Path(path)
        sky, bg = Solver(src, root, "class-growth.bin"), Solver(
            src, root, "class-history.bin"
        )
        control = spectra.read_spectrum(
            spectra.spectrum(sky, None, p, 0, 0, refined=refined_control)
        )
        nonlinear = spectra.read_spectrum(
            spectra.spectrum(
                sky, None, p, 0, 0, nonlinear=True, refined=refined_control
            )
        )
        yield partial(
            field_readings,
            p,
            bg=bg,
            sky=sky,
            ctrl=control,
            nl=nonlinear,
            obs=obs,
            fid=fid,
            k=k,
            window=window,
            rows=rows,
            cov=cov,
        )


def run(scale, index):
    p = draw(scale, index)
    values = {}
    with calibration_spectra(p) as read:
        for exp in MASSES:
            results = {}
            for refined in [False, True] if index < 8 else [False]:
                row = read(10.0 ** (-exp), 1, 0.025, f"draw-{index}", refined)
                row["decisions"] = {
                    who: decisions(row, who) for who in ("candidate", "standard")
                }
                results["fine" if refined else "nominal"] = row
            values[str(exp)] = results
    evidence(
        "calibration-draw",
        dict(scale=scale, index=index, seed=SEED, parameters=p, by_exponent=values),
    )
    verdict("diagnostic")


def summarize(scale):
    packets, hashes = parents("cosmic-calibration-draw")
    draws = {}
    for params, files in packets:
        data = files["calibration-draw.json"]
        i = params["index"]
        if (
            params["scale"] != scale
            or data["index"] != i
            or data["seed"] != SEED
            or data["parameters"] != draw(scale, i)
        ):
            raise ValueError("Mismatched cosmic draw")
        draws[i] = data["by_exponent"]
    if set(draws) != set(range(SAMPLES)):
        raise ValueError("Incomplete external input draws")
    scores = {}
    for exp in map(str, MASSES):
        scores[exp] = {}
        for who in ("candidate", "standard"):
            joint = []
            clocks = []
            counts = {}
            changes = []
            for i, d in sorted(draws.items()):
                panel = d[exp]["nominal"]["decisions"][who]
                if all(panel.values()):
                    joint.append(i)
                if panel["methanol"] and panel["ytterbium"]:
                    clocks.append(i)
                if "fine" in d[exp] and panel != d[exp]["fine"]["decisions"][who]:
                    changes.append(i)
                for k, passed in panel.items():
                    counts[k] = counts.get(k, 0) + passed
            scores[exp][who] = dict(
                joint=frequency(len(joint), SAMPLES),
                joint_indices=joint,
                both_clocks=frequency(len(clocks), SAMPLES),
                refined_decision_changes=changes,
                panels={k: frequency(v, SAMPLES) for k, v in counts.items()},
            )
    evidence("joint-score", dict(scale=scale, seed=SEED, results=scores, inputs=hashes))
    verdict("diagnostic")


def combined():
    result = {}
    for path in Path("/parents").glob("*.json"):
        packet = json.loads(path.read_bytes())
        name = packet["run"]["recipe"]
        if name == "parallel-extended-summary":
            result["controlled_experiments"] = packet["files"]["campaign-score.json"][
                "data"
            ]
        elif name == "cosmic-draw-frequency":
            row = packet["files"]["joint-score.json"]["data"]
            result[row["scale"]] = dict(draw_summary=path.stem, results=row["results"])
        else:
            raise ValueError("Unexpected final result")
    if set(result) != {"high", "red", "controlled_experiments"}:
        raise ValueError("Incomplete final research scores")
    evidence("campaign-score", result)
    verdict("diagnostic")


if __name__ == "__main__":
    task, *args = sys.argv[1:]
    if task == "draw":
        run(args[0], int(args[1]))
    elif task == "summarize":
        summarize(args[0])
    elif task == "combined":
        combined()
