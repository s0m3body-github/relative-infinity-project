"""Transfer one directional gravity response across the Stanford tungsten phases."""

import itertools
import math
import numpy as np

from ... import tg_direction as tg
from .. import phase, records
from . import population
from .trajectories import ANGLE


HEIGHT = 0.043118634
DIAGONAL = records.POSITION_SE / math.sqrt(2)
STATIONS = dict(
    centre=(0.0, 0.0),
    toward=(0.005, 0.0),
    away=(-0.005, 0.0),
    up=(0.0, 0.005),
    down=(0.0, -0.005),
    toward_up=(DIAGONAL, DIAGONAL),
    away_up=(-DIAGONAL, DIAGONAL),
    toward_down=(DIAGONAL, -DIAGONAL),
    away_down=(-DIAGONAL, -DIAGONAL),
)
MESHES = {"coarse": (512, 2, 8), "fine": (1024, 4, 12)}
POSITIVE = [(-1.0, 2.0)]
STRENGTH = -phase.RECOIL_MASS * phase.G * phase.MASS / phase.HBAR


def arms(height, dz, count, read):
    weight, half, centre, baseline = np.array(list(phase.time_samples(height, count))).T
    middle = np.array([centre, centre + half, centre - half]) + dz
    separation = np.array([half, half / 13, half / 13])
    a, b = middle + separation, middle - separation
    sites = np.stack((a, b, a - baseline, b - baseline), axis=1)
    channels = []
    for potential in read(sites):
        diff = potential[:, 0] - potential[:, 1] - potential[:, 2] + potential[:, 3]
        triple = STRENGTH * np.array([1, 13, 13]) * (diff @ weight)
        channels.append(records.channels(tuple(map(float, triple))))
    return {name: (channels[0][name], channels[1][name]) for name in records.NAMES}


def error_bound(x, mesh, channel):
    """Exact-arithmetic absolute Gauss truncation bound for either phase coefficient."""
    nt, nr, na = mesh
    b = phase.INNER - abs(x)
    time_radius = 0.003
    speed = phase.GRAVITY * (phase.T + abs(phase.APEX_DELAY)) + 30 * phase.RECOIL
    assert time_radius * (speed + phase.GRAVITY * time_radius / 2) < b / 2
    assert 2 * phase.OUTER * abs(x) * math.expm1(1) < b * b / 2
    error = (phase.T / nt / time_radius) ** 8 + ((phase.OUTER - phase.INNER) / nr / (b / 5)) ** 8
    if x:
        error += (2 * ANGLE / na) ** 8
    gauss = math.factorial(4) ** 4 / (9 * math.factorial(8) ** 2)
    scale = {"wide": 1, "upper": 13, "lower": 13, "beyond": 14}[channel]
    return 4 * 2 * phase.T * abs(STRENGTH) * scale * gauss * 8 / b * error


def constraints(entries):
    feasible = POSITIVE
    for _, allowed in entries:
        feasible = tg.intersection(feasible, allowed)
    conflict = next(
        (
            [left, right]
            for (left, ia), (right, ib) in itertools.combinations(entries, 2)
            if not tg.intersection(tg.intersection(POSITIVE, ia), ib)
        ),
        None,
    )
    return dict(positive_gain_intervals=feasible, conflicting_pair=conflict)


def analyse(station, resolution):
    x, z = STATIONS[station]
    mesh = MESHES[resolution]
    nt, nr, na = mesh
    settings = records.calibrated_settings()
    heights = sorted({r["height"] for r in settings})
    read = tg.sector_moments(x, nr, na, np)
    fields = {h: arms(h, z, nt, read) for h in heights}
    centre = (
        fields[HEIGHT]
        if station == "centre"
        else arms(HEIGHT, 0.0, nt, tg.sector_moments(0, nr, na, np))
    )
    anchor = next(r for r in settings if (r["height"], r["channel"]) == (HEIGHT, "upper"))
    gain = (anchor["observed"] - anchor["local"]) / centre["upper"][1]
    gradients = {}
    if station == "centre":
        for h in heights:
            gradients[h] = arms(h, 0.0, nt, lambda sites: tg.axis_gradients(sites, nr))
    rows = []
    fixed, primary, reference_primary = [], [], []
    nominal_error = 0.0
    for r in settings:
        h, name = r["height"], r["channel"]
        k, q = fields[h][name]
        y, se = r["observed"], r["se"]
        standard = r["reference"] - y
        reference_z = standard / math.hypot(se, r["reference_position_se"])
        ref_pass = abs(reference_z) <= 2
        required = ref_pass or (h, name) == (HEIGHT, "upper")
        key = f"{100*h:+.5f} cm {name}"
        bound = error_bound(x, mesh, name)
        # Every nonnegative angular response has |gain| <= 2. Allow 1 microradian
        # of floating roundoff per coefficient as well as Gauss truncation.
        width = 2 * se + 3 * (bound + 1e-6)
        endpoints = sorted(((y - width - k) / q, (y + width - k) / q)) if q else None
        allowed = (
            [endpoints] if endpoints is not None else (POSITIVE if abs(k - y) <= width else [])
        )
        if required:
            fixed.append((key, allowed))
        row = dict(
            height_m=h,
            channel=name,
            observed=y,
            statistical_se=se,
            scalar=k,
            directional=q,
            bound_per_coefficient=bound,
            published_midpoint=r["reference"],
            published_band=r["trace"],
            reference_minus_observed=standard,
            reference_z=reference_z,
            reference_pass=ref_pass,
            required=required,
            trained_prediction=k + gain * q,
            trained_minus_observed=k + gain * q - y,
        )
        if gradients:
            gq = gradients[h][name]
            nominal_error = max(nominal_error, abs(k - r["local"]))
            allowed = tg.allowed_gain(r["local"], q, y, se, r["gradient"], gq)
            if ref_pass:
                reference_primary.append((key, allowed))
            if required:
                primary.append((key, allowed))
            fit_gradient = [a + gain * b for a, b in zip(r["gradient"], gq)]
            row.update(
                scalar_position_gradient=r["gradient"],
                directional_position_gradient=gq,
                trained_pointwise_z=(r["local"] + gain * q - y)
                / math.hypot(se, records.POSITION_SE * math.hypot(*fit_gradient)),
                positive_pointwise_intervals=tg.intersection(POSITIVE, allowed),
            )
        rows.append(row)
    # Keep every run, including the two discordant upper readings at the same height.
    individual = []
    for run in phase.readings():
        (contrast,) = phase.reductions([run])
        values = {}
        for row in rows:
            if row["height_m"] != run.height:
                continue
            name = row["channel"]
            y, se = (
                (contrast["beyond"], contrast["beyond_error"])
                if name == "beyond"
                else (getattr(run, name), getattr(run, name + "_error"))
            )
            values[name] = dict(
                observed=y,
                statistical_se=se,
                trained_minus_observed=row["trained_prediction"] - y,
                standard_minus_observed=row["published_midpoint"] - y,
            )
        individual.append(dict(height_m=run.height, run=run.number, channels=values))
    result = dict(
        station=station,
        atomic_offset_xz_m=[x, z],
        mesh=mesh,
        calibration="Nominal 4.3118634 cm upper pooled central value alone",
        gain=gain,
        nonnegative_response_gain_domain=POSITIVE,
        required="Every published pointwise pass plus the 4.31 cm upper bounded-placement target",
        common_station_two_statistical_errors=constraints(fixed),
        pooled=rows,
        individual=individual,
    )
    if gradients:
        assert nominal_error < 1e-6
        pop = population.report()
        result.update(
            reference_passing_pointwise=constraints(reference_primary),
            reference_passing_components=len(reference_primary),
            original_pointwise_criterion=constraints(primary),
            maximum_scalar_replay_difference_rad=nominal_error,
            population_changes_rad=[0.0, 0.0],
            shared_balanced_covariance=pop["shared_covariance_rad2"],
        )
    return result
