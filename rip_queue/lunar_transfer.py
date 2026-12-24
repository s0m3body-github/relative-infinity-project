"""Transfer the independently fitted 2026 material law to the original rigid-rotation test."""

from contextlib import closing
import json
import os
import sys

from .data import sha
from .science import dataset, evidence, verdict, work


def run(resolution):
    os.environ["NUMBA_CACHE_DIR"] = str(work() / "scratch/numba")
    os.environ["NUMBA_NUM_THREADS"] = "1"
    from astropy.utils import iers
    from jplephem.pck import PCK
    from jplephem.spk import SPK
    import numpy as np
    from gravity.orbits.lunar_echo import normal_points as points
    from gravity.orbits.lunar_echo.attitude import fit as material
    from gravity.orbits.lunar_echo.interior import fit as interior
    from gravity.orbits.lunar_echo.light_time import Geometry
    from gravity.orbits.lunar_echo.records import paired_night_difference, stats
    from gravity.orbits.lunar_echo.rotation import fit as rigid, records
    from gravity.orbits.lunar_echo.rotation.propagation import environment

    step, spacing = {"nominal": (0.5, 0.25), "fine": (0.25, 0.125)}[resolution]
    cal = material.HERE / "data/combined.json"
    meta = json.loads(cal.read_bytes())
    if sha(cal) != json.loads((cal.parent / "freeze.json").read_bytes())["combined"]:
        raise ValueError("The original mantle and core calibration changed")
    if (meta["training_nights"], meta["training_points"], len(meta["parameters"])) != (
        503,
        3676,
        15,
    ):
        raise ValueError("Incomplete material calibration")
    inputs = [(p, row) for p, row in records.inputs() if p.utc >= "2021"]
    obs = [p for p, _ in inputs]
    readings, original, standard, _ = records.errors(inputs)
    anchors = list(points.brackets(obs))
    epochs = [obs[i] for i, *_ in anchors]
    if len(epochs) != 358 or len({p.utc[:10] for p in epochs}) != 80:
        raise ValueError("The original reflector sample changed")
    iers.conf.auto_download = False
    directory = dataset("lunar-kernels")
    with (
        SPK.open(str(directory / rigid.KERNEL)) as ep,
        closing(PCK.open(str(directory / rigid.SPIN))) as pck,
        iers.earth_orientation_table.set(iers.IERS_B.open()),
    ):
        geom = Geometry(ep, pck, obs)
        end = float(np.ceil(max(geom.epoch)) + 1)
        forcing = environment(ep, rigid.START, end + 1, spacing)
        track = interior.trajectory(
            ep,
            pck,
            "both",
            np.array(meta["parameters"]),
            end,
            step,
            spacing,
            forcing,
            np.array(meta["core_seed_rad_day"]),
            figure=meta["figure"],
            geodetic=meta["geodetic"],
        )
        clocks = geom.predict(track.position, attitude=track.attitude)[0]
        de421 = geom.predict(geom.baseline)[0]

    def residuals(times):
        errors = (times - np.array([float(p.time_s) for p in obs])) * (points.C / 2)
        return [
            float(errors[i] - (1 - w) * errors[a] - w * errors[b])
            for i, a, b, w in anchors
        ]

    new, ref = residuals(clocks), residuals(de421)
    rows = []
    for (i, a, b, w), reading, old, historical, d, s in zip(
        anchors,
        readings,
        original.predictions,
        standard.predictions,
        new,
        ref,
        strict=True,
    ):
        if abs(historical - reading.value - s) > 0.0001:
            raise ArithmeticError(
                "DE421 failed the 0.1 mm same-detector reproduction check"
            )
        rows.append(
            dict(
                utc=obs[i].utc,
                target=points.TARGETS[obs[i].target],
                anchor_utc=[obs[a].utc, obs[b].utc],
                upper_anchor_weight=w,
                measured_m=reading.value,
                formal_se_m=reading.standard_error,
                material_residual_m=d,
                rigid_residual_m=old - reading.value,
                de421_residual_m=s,
            )
        )
    score = stats(epochs, new)
    evidence(
        "reflectors",
        dict(
            step_days=step,
            forcing_spacing_days=spacing,
            calibration_sha256=sha(cal),
            material_parameters=meta["parameters"][13:],
            last_training=meta["last_training"],
            material=score,
            rigid=original.metrics,
            de421=stats(epochs, ref),
            limit_m=records.LIMIT,
            paired_with_de421=paired_night_difference(epochs, new, ref),
            contrasts=rows,
        ),
    )
    verdict("pass" if score["equal_night_rms_m"] <= records.LIMIT else "gap")


if __name__ == "__main__":
    run(sys.argv[1])
