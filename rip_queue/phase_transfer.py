"""Use one phase profile across targets and beams, with an angular holdout."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from copy import copy
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from .exit_phase import HELD, PhaseFit, optimize, sine_profiles


def build_inputs(path, low=False):
    from .data import save
    from .g_return import jsonable
    from .interior_intervals import decode
    from .orbital_shape import raw_target
    from .replay_g_return import INPUTS, archive_packet, detector, packet

    data = {}
    energies = (HELD, 50.0, 16.5) if low else (HELD, 50.0)
    for model in ("34", "36", "12", "g2"):
        for energy in (HELD,) if model == "g2" else energies:
            ref = packet("34" if model == "g2" else model, energy, INPUTS)
            run = archive_packet() if model == "g2" else raw_target(int(model), energy)
            if model != "g2":
                actual = detector(run, ref["rows"], model, energy)
                np.testing.assert_allclose(
                    decode(actual["base"]), decode(ref["base"]), rtol=0, atol=1e-7
                )
            data[f"{model}-{energy:g}"] = dict(energy=energy, rows=ref["rows"], run=run)
    save(path, jsonable(data))


@lru_cache(maxsize=1)
def source(path):
    return json.loads(path.read_bytes())


@lru_cache(maxsize=24)
def basis(path, key, last):
    d = source(path)[key]
    return PhaseFit(d["run"], d["rows"], 0, last, "split", energy=d["energy"])


def models(path, last, family, order, law):
    out = {}
    for key, d in source(path).items():
        beam = copy(basis(path, key, last))
        beam.phase = sine_profiles(beam.names, family, last, order, d["energy"], law)
        beam.size = beam.phase.shape[1]
        out[key] = beam
    return out


def retained(x, size, method):
    if method == "low":
        return np.arange(size)
    if method == "largest":
        return np.sort(np.argsort(-abs(x), kind="stable")[:size])
    raise ValueError(method)


def training_pairs(beams, panel):
    return [
        (model, model.training_mask(panel if key.endswith("54.4") else "all"))
        for key, model in beams.items()
        if not key.startswith("12-")
        and not (panel == "other-beams" and key.endswith("54.4"))
    ]


def fit(job):
    path, last, family, order, law, seed, panel, *reduction = job
    beams = models(path, last, family, order, law)
    extra = {}
    start = None
    if reduction:
        old, size, method = reduction
        indices = retained(old, size, method)
        for model in beams.values():
            model.phase = model.phase[:, indices]
            model.size = size
        start = old[indices]
        extra = dict(retained=indices.tolist(), method=method)
    train = training_pairs(beams, panel)
    x = optimize(train, seed, start)
    residuals = np.concatenate([model.residual(x)[0][mask] for model, mask in train])
    results = {}
    for key, model in beams.items():
        err = model.residual(x)[0]
        ok = abs(err) <= 1
        results[key] = dict(
            priority=int(ok[model.mask].sum()),
            total=int(model.mask.sum()),
            worst=float(max(abs(err[model.mask]))),
            detector=int(ok[: len(model.rows)][model.mask[: len(model.rows)]].sum()),
        )
    if reduction:
        full = np.zeros_like(old)
        full[indices] = x
        x = full
    return dict(
        last=last,
        family=family,
        order=order,
        law=law,
        seed=seed,
        panel=panel,
        **extra,
        coefficients=x.tolist(),
        loss=float(max(abs(residuals))),
        passes=int(sum(abs(residuals) <= 1)),
        train=len(residuals),
        results=results,
    )


def jobs(path, shard, repeats, other=False):
    for last in (32, 40, 48, 64):
        for order in (3, 4, 6, 8, 12, 16):
            for family in ("split", "spin"):
                for law in ("constant", "impact", "transit"):
                    for seed in range(shard, repeats, 2):
                        for panel in (
                            ("other-beams",) if other else ("hold-backward", "all")
                        ):
                            yield path, last, family, order, law, seed, panel


def folds(path, shard, repeats):
    """Reserve each nominal 54.4 eV angle across all targets and both detectors."""
    for angle in (4, 6, 8, 10, 15, 20, 25, 30, 40, 60, 70, 80, 90, 100, 120, 140):
        for family, order in (("spin", 16), ("split", 12)):
            for seed in range(shard, repeats, 2):
                yield path, 40, family, order, "constant", seed, f"angle-{angle}"


def reductions(path, shard, repeats, results):
    searches = [json.loads(line) for line in results.read_bytes().splitlines()]
    if len(searches) != len(list(jobs(path, shard, repeats))):
        raise ValueError("Incomplete fit batch")
    for r, job in zip(searches, jobs(path, shard, repeats), strict=True):
        if (r["last"], r["family"], r["order"], r["law"], r["seed"], r["panel"]) != job[
            1:
        ]:
            raise ValueError("Mismatched phase fit")
        # Selection uses only the score before the backward angle is revealed.
        if r["panel"] != "hold-backward" or r["loss"] > 1:
            continue
        x = np.asarray(r["coefficients"])
        for k in (12, 16, 20, 24, 28, 32, 36, 40, 44, 48, 56, 64):
            if k < len(x):
                for method in ("low", "largest"):
                    yield *job, x, k, method


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--shard", type=int, choices=(0, 1))
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--repeats", type=int, default=6)
    parser.add_argument(
        "--low", action="store_true", help="Include 16.5 eV when preparing inputs"
    )
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--reduce", type=Path)
    modes.add_argument("--folds", action="store_true")
    modes.add_argument("--other-beams", action="store_true")
    args = parser.parse_args()
    if not args.output:
        build_inputs(args.inputs, args.low)
        return
    if args.shard is None:
        parser.error("Choose an independent seed shard")
    params = args.inputs, args.shard, args.repeats
    todo = (
        reductions(*params, args.reduce)
        if args.reduce
        else folds(*params) if args.folds else jobs(*params, other=args.other_beams)
    )
    with args.output.open("x") as stream, ProcessPoolExecutor(args.workers) as pool:
        for item in pool.map(fit, todo):
            print(json.dumps(item, allow_nan=False), file=stream, flush=True)


if __name__ == "__main__":
    main()
