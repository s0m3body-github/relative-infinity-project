"""Refit the initial orbit and radio delay on dated controls using the standard library."""

import csv
from collections import Counter, defaultdict
from dataclasses import dataclass
from math import cos, fsum, hypot, radians, sqrt
from statistics import median

from .records import DATA, SPLIT, range_rows, sky_rows
from gravity.orbits.linear_tide.precession import rows, projection

SATURN = ("SatX", "SatY", "SatZ", "SatVX", "SatVY", "SatVZ")
EARTH = ("EarthX", "EarthY", "EarthZ", "EarthVX", "EarthVY", "EarthVZ")
NOMINAL = SATURN + ("bias",)
C_HALF = 299792458 / 2


@dataclass
class Datum:
    utc: str
    label: str
    kind: str
    observed: float
    scale: float
    multiplicity: int
    partial: dict


def mars_coefficient():
    control = rows()[0]
    factor = sum(projection(control)) / 2
    return tuple(
        float(factor) * 1e27 * v
        for v in (
            -float(control["perihelion_mas_per_century"]),
            float(control["half_width_mas_per_century"]),
        )
    )


def load(path=DATA / "design-de421.csv"):
    with path.open(newline="") as stream:
        coeff = list(csv.DictReader(stream))
    rr = range_rows()
    sr = sky_rows()
    if len(coeff) != len(rr) + 2 * len(sr):
        raise ValueError("One transfer row is required for every supplied reading")
    counts = Counter((r.utc, r.station) for r in rr)
    data = []
    for i, rec in enumerate(coeff):
        model = float(rec["nominal"])
        kind = rec["kind"]
        x = {
            k: float(v)
            for k, v in rec.items()
            if k not in ("utc", "label", "kind", "nominal")
        }
        if i < len(rr):
            r = rr[i]
            key = (r.utc, r.station)
            label = f"DSS-{r.station}"
            assert (rec["utc"], rec["label"], kind) == (r.utc, label, "range")
            y = (r.echo - model) * C_HALF
            scale = 15 if r.utc < "2006-10" else 11 if r.utc < "2009-05" else 30
            data.append(Datum(r.utc, label, kind, y, scale, counts[key], x))
        else:
            t, ra, dec, ra_err, dec_err = sr[(i - len(rr)) // 2]
            direction = (i - len(rr)) % 2
            label = ("RA", "Dec")[direction]
            assert (rec["utc"], rec["label"], kind) == (t, label, "sky")
            # Nominal here is a tangent-plane observed-minus-model reduction in mas.
            scale = 1000 * (ra_err * cos(radians(dec)) if direction == 0 else dec_err)
            data.append(Datum(t, label, kind, model, scale, 1, x))
    return data


def dot(a, b):
    return fsum(x * y for x, y in zip(a, b, strict=True))


def least_squares(matrix, target, weights):
    """Streaming Givens QR; columns may be in different physical units."""
    n = len(matrix[0])
    upper = [[0.0] * (n + 1) for _ in range(n)]
    for row, y, w in zip(matrix, target, weights, strict=True):
        v = [z * w for z in (*row, y)]
        for j in range(n):
            radius = hypot(upper[j][j], v[j])
            if not radius:
                continue
            c, s = upper[j][j] / radius, v[j] / radius
            for k in range(j, n + 1):
                old = upper[j][k]
                upper[j][k], v[k] = c * old + s * v[k], c * v[k] - s * old
    beta = [0.0] * n
    for j in range(n - 1, -1, -1):
        if abs(upper[j][j]) < 1e-14:
            raise ValueError("Unidentified fit column")
        beta[j] = (upper[j][-1] - dot(upper[j][j + 1 : n], beta[j + 1 :])) / upper[j][j]
    return beta


def calibrate(
    data,
    fixed=0.0,
    columns=NOMINAL,
    huber=1.5,
    bias_sd=C_HALF * 1e-8,
    angles=True,
    omit_year=None,
    cutoff=SPLIT,
):
    controls = [
        d
        for d in data
        if d.utc < cutoff and d.utc[:4] != omit_year and (angles or d.kind == "range")
    ]
    mat = [[d.partial[k] for k in columns] for d in controls]
    target = [d.observed - fixed * d.partial["lambda27"] for d in controls]
    weight = [1 / (d.scale * sqrt(d.multiplicity)) for d in controls]
    if bias_sd is not None:
        mat.append([float(k == "bias") for k in columns])
        target.append(0.0)
        weight.append(1 / bias_sd)
    robust = weight.copy()
    last = None
    for _ in range(160):
        beta = least_squares(mat, target, robust)
        pred = [dot(v, beta) for v in mat]
        if huber is None or (
            last is not None and max(abs(a - b) for a, b in zip(pred, last)) < 1e-7
        ):
            return dict(zip(columns, beta, strict=True)) | {
                "lambda27": fixed
                + (beta[columns.index("lambda27")] if "lambda27" in columns else 0.0)
            }
        for i, d in enumerate(controls):
            if d.kind == "range":
                standardized = abs(pred[i] - target[i]) / d.scale
                robust[i] = weight[i] * sqrt(min(1, huber / max(standardized, 1e-20)))
        last = pred
    raise ArithmeticError("Early calibration failed to converge")


def predict(row, parameters):
    return fsum(row.partial[k] * v for k, v in parameters.items())


def independent_tags(data, values):
    groups = defaultdict(list)
    for d, v in zip(data, values, strict=True):
        groups[(d.utc, d.label)].append(v)
    return [fsum(g) / len(g) for g in groups.values()]


def metrics(data, values):
    r = independent_tags(
        data, [v - d.observed for d, v in zip(data, values, strict=True)]
    )
    return dict(
        unique_tags=len(r),
        median_abs_m=median(map(abs, r)),
        mean_signed_m=fsum(r) / len(r),
        tag_rms_m=sqrt(fsum(v * v for v in r) / len(r)),
        within_180m=sum(abs(v) <= 180 for v in r),
    )


def pair(data, **options):
    mars, _ = mars_coefficient()
    return calibrate(data, mars, **options), calibrate(data, 0.0, **options)
