"""Transfer the historical calibration unchanged and score the three energy laws on the reserved panel."""

import argparse
from pathlib import Path
from ... import generate, readout
from .. import experiment, mixture
from ..angular_exchange import heldout, exchange
from ..channel_transfer import transfer
from ..spectral_target import reduce
from . import crossing, material

DATA = Path(__file__).parent / "data"


def columns(n, seeded, e):
    if not seeded:
        path = (
            heldout.HERE / f"data/target{n}-50.json"
            if e == 50
            else experiment.COLUMNS / f"target{n}.json"
        )
        run = readout.archive(path)
        key = str(float(e))
        return dict(run, partials={key: run["partials"][key]})
    cfg, direct, data = reduce.load(n, 40, float(e), material.source(n, e))
    blocks, _ = reduce.outgoing(data, direct, "raw", 0)
    run = reduce.low_columns(data, direct, cfg, blocks)
    key = str(float(e))
    for j, r in run["partials"][key].items():
        r["flux_error"] = data["partials"][key][j]["defect"]
    return run


def run(n, seeded):
    training = columns(n, seeded, 100)
    dirs = exchange.modes(training, "outside")
    median, roots = exchange.calibration_from_run(training, dirs)
    out = dict(orbitals=n, seeded=seeded, median=median, training=roots, models={})
    if median["observed"] is None:
        return out
    for energy in (50.0, 54.0, 54.4, 100.0, 200.0):
        raw = columns(n, seeded, energy)
        directions = exchange.modes(raw, "outside")
        settings = reduce.angle_sets(energy)[1]
        for mode in ("per-encounter", "transit", "orbital"):
            model = out["models"].setdefault(mode, {})

            def rotation(x):
                return crossing.angle(mode, x, energy, raw)

            alpha = rotation(median["observed"])
            detected = exchange.transform(raw, {energy: alpha}, "outside", directions)
            readings = {
                a: readout.intensities(detected, energy, a) for a in sorted(settings)
            }
            entry = dict(angle=alpha, readings=readings)
            if energy == 50:
                panel = []
                for r in heldout.observations():
                    a = r["angle_deg"]
                    curve = transfer.curve(raw, energy, a, "excitation", directions)
                    value = readings[a]["excitation"]
                    if abs(value - curve.value(alpha)) > 1e-10:
                        raise ArithmeticError("Two finite detectors differ")
                    row = dict(
                        r,
                        finite=value,
                        signed_bars=mixture.signed_error(value, r),
                        reference_bars=mixture.signed_error(r["standard"], r),
                    )
                    for key, l, h in (
                        ("bars", "lower", "upper"),
                        ("pixels", "pixel_lower", "pixel_upper"),
                    ):
                        row[key] = (
                            curve.envelope(rotation(median[l]), rotation(median[h]))
                            if median[l] is not None and median[h] is not None
                            else None
                        )
                    panel.append(row)
                entry["panel"] = panel
            model[str(energy)] = entry
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("states", type=int)
    p.add_argument("--seeded", action="store_true")
    args = p.parse_args()
    generate.save_json(
        DATA / f"crossing-{args.states}-{'seeded' if args.seeded else 'original'}.json",
        run(args.states, args.seeded),
    )
