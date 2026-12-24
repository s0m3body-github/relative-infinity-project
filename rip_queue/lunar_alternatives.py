"""Transfer correlated early lunar calibrations across four measured reflector panels."""

from contextlib import closing
import json
from math import cos, sin, tau
import os
import sys
import numpy as np
from .data import sha
from .science import dataset, evidence, verdict, work


def displaced(parameters, covariance, setting, *, intermediate=False):
    """Shift lag and friction on their marginal ellipse, profiling the other early inputs."""
    if intermediate and not 17 <= setting <= 32:
        raise ValueError("Unknown intermediate displacement")
    if not intermediate and not 0 <= setting <= 16:
        raise ValueError("Unknown early-fit displacement")
    if not setting:
        return np.array(parameters, copy=True)
    radius, sector = divmod(setting - 1, 8)
    if intermediate:
        radius, sector = divmod(setting - 17, 8)
        radius -= 0.5
        sector += 0.5
    phi = tau * sector / 8
    c = np.asarray(covariance)
    lower = np.linalg.cholesky(c[-2:, -2:])
    u = np.linalg.solve(lower.T, (radius + 1) * np.array([cos(phi), sin(phi)]))
    return np.asarray(parameters) + c[:, -2:] @ u


def run(model, resolution, setting, *, intermediate=False):
    os.environ["NUMBA_CACHE_DIR"] = str(work() / "scratch/numba")
    os.environ["NUMBA_NUM_THREADS"] = "1"
    from astropy.utils import iers
    from jplephem.pck import PCK
    from jplephem.spk import SPK
    from gravity.orbits.lunar_echo import normal_points as points
    from gravity.orbits.lunar_echo.attitude.forecast import station_geometry
    from gravity.orbits.lunar_echo.attitude.records import DATA, csv_rows
    from gravity.orbits.lunar_echo.interior import fit as interior
    from gravity.orbits.lunar_echo.interior.records import fresh_points
    from gravity.orbits.lunar_echo.records import stats, paired_night_difference
    from gravity.orbits.lunar_echo.rotation import fit as rigid, records
    from gravity.orbits.lunar_echo.rotation.propagation import environment

    path = DATA / (model + ".json")
    if sha(path) != json.loads((DATA / "freeze.json").read_bytes())[model]:
        raise ValueError("Unrecognized early lunar calibration")
    m = json.loads(path.read_bytes())
    if m["active_indices"] != list(range(15)) or (
        m["training_nights"],
        m["training_points"],
    ) != (503, 3676):
        raise ValueError("Early calibration indices or training sample changed")
    parameters = displaced(
        m["parameters"], m["monthly_covariance"], setting, intermediate=intermediate
    )
    step, spacing = {"nominal": (0.5, 0.25), "fine": (0.25, 0.125)}[resolution]
    samples = {
        "original": [p for p, _ in records.inputs() if p.utc >= "2021"],
        "2025": fresh_points(interior.HERE / "data"),
    }
    for r in csv_rows(DATA / "observations.csv"):
        samples.setdefault(r["station"], []).append(
            points.Point(
                r["utc"],
                int(r["target"]),
                float(r["roundtrip_s"]),
                float(r["error_ps"]) if r["error_ps"] else None,
                *(
                    float(r[k])
                    for k in ("pressure_hpa", "temperature_c", "humidity_pct")
                ),
            )
        )
    expected = {"original": 358, "2025": 79, "7045": 33, "7845": 128}
    kernel = dataset("lunar-kernels")
    panels = {}
    iers.conf.auto_download = False
    with (
        SPK.open(str(kernel / rigid.KERNEL)) as ep,
        closing(PCK.open(str(kernel / rigid.SPIN))) as pck,
        iers.earth_orientation_table.set(iers.IERS_B.open()),
    ):
        geometries = {
            k: station_geometry(ep, pck, "7845" if k == "7845" else "7045", rows)
            for k, rows in samples.items()
        }
        end = float(np.ceil(max(max(g.epoch) for g in geometries.values())) + 1)
        forcing = environment(ep, rigid.START, end + 1, spacing)
        track = interior.trajectory(
            ep,
            pck,
            "both",
            parameters,
            end,
            step,
            spacing,
            forcing,
            np.array(m["core_seed_rad_day"]),
            figure=m["figure"],
            geodetic=m["geodetic"],
        )
        for k, g in geometries.items():
            rows = samples[k]
            anchors = list(points.brackets(rows))
            if len(anchors) != expected[k]:
                raise ValueError(f"Changed number of lunar differences for {k}")
            measured = np.array([float(p.time_s) for p in rows])

            def contrasts(times):
                d = (times - measured) * (points.C / 2)
                return [
                    float(d[i] - (1 - w) * d[a] - w * d[b]) for i, a, b, w in anchors
                ]

            new = contrasts(g.predict(track.position, attitude=track.attitude)[0])
            ref = contrasts(g.predict(g.baseline)[0])
            epochs = [rows[i] for i, *_ in anchors]
            panels[k] = dict(
                candidate=stats(epochs, new),
                de421=stats(epochs, ref),
                paired=paired_night_difference(epochs, new, ref),
                residuals=[
                    (p.utc, p.target, x, y)
                    for p, x, y in zip(epochs, new, ref, strict=True)
                ],
            )
    good = all(
        p["candidate"]["equal_night_rms_m"] <= records.LIMIT for p in panels.values()
    )
    evidence(
        "lunar-joint",
        dict(
            model=model,
            calibration_sha256=sha(path),
            setting=setting,
            parameters=parameters.tolist(),
            resolution=resolution,
            limit_m=records.LIMIT,
            panels=panels,
            all_four=good,
        ),
    )
    verdict("pass" if good else "gap")


if __name__ == "__main__":
    run(
        sys.argv[1],
        sys.argv[2],
        int(sys.argv[3]),
        intermediate=sys.argv[4:] == ["intermediate"],
    )
