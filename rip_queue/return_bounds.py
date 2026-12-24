"""Necessary detector inequalities for arbitrary complex hydrogen sources."""

from fractions import Fraction as F
from math import cos, pi, radians, sqrt
import numpy as np

from quantum.electron_current.collision_light.angular import cg, harmonic
from quantum.electron_current.collision_light.readout import HARTREE_EV

from quantum.electron_current.collision_light.readout import SPIN_WEIGHTS
from .backward_comparison import intervals
from .matrix_search import Detector
from .phase_memory import reference_mask


def forms(speeds, design):
    """Numerator and denominator of each reading for v=(1, z1, ...)."""

    def product(i, j):
        return speeds[i] * (design[j].conj().T * SPIN_WEIGHTS) @ design[i]

    e, s, p0, p1 = (product(i, i) for i in range(4))
    p = p0 + 2 * p1
    c = product(3, 2)
    one = np.zeros_like(p)
    one[0, 0] = 1
    return dict(
        elastic=(e, one),
        two_s=(s, one),
        two_p=(p, one),
        excitation=(s + p, one),
        s_over_p=(s, p),
        lam=(p0, p),
        real=((c + c.conj().T) / 2, p),
        imag=((c - c.conj().T) / (2j), p),
    )


def inequalities(rows, by_angle, width=1.0):
    """Each lower and upper cut must be nonnegative for a passing readout."""
    lo, hi = intervals(rows)
    cuts, labels = [], []
    for i, row in enumerate(rows):
        n, d = by_angle[row["angle"]][row["channel"]]
        obs = row["data"]["observed"]
        cuts.extend(
            (
                n - (obs + width * (lo[i] - obs)) * d,
                (obs + width * (hi[i] - obs)) * d - n,
            )
        )
        labels.extend(((i, "lower"), (i, "upper")))
    return np.array(cuts), labels


def maximum(q, radius):
    """Maximize (1,z)* Q (1,z) over |z| <= radius, including the interior."""
    a, d, b = q[0, 0].real, q[1, 1].real, abs(q[0, 1])
    r = min(radius, -b / d) if d < 0 else radius
    return float(a + 2 * r * b + d * r**2)


def separate(cuts):
    """Find nonnegative weights making a negative definite linear combination.

    The optimizer only proposes weights. Check the actual combination after
    rounding. Absence of a separating combination does not establish a fit.
    """
    from cvxopt import matrix, solvers

    count, n, _ = cuts.shape
    norms = np.linalg.norm(cuts, axis=(1, 2))
    scaled = cuts / np.where(norms > 0, norms, 1)[:, None, None]
    real = np.concatenate((scaled.real, -scaled.imag), axis=2)
    imag = np.concatenate((scaled.imag, scaled.real), axis=2)
    operators = np.concatenate((real, imag), axis=1)
    columns = np.vstack((operators.reshape(count, -1), np.eye(2 * n).reshape(1, -1)))
    result = solvers.sdp(
        matrix(np.r_[np.zeros(count), -1.0]),
        Gl=matrix(-np.eye(count, count + 1)),
        hl=matrix(0.0, (count, 1)),
        Gs=[matrix(columns.T)],
        hs=[matrix(0.0, (2 * n, 2 * n))],
        A=matrix(np.r_[np.ones(count), 0.0], (1, count + 1)),
        b=matrix(1.0),
        options={
            "show_progress": False,
            "abstol": 1e-10,
            "reltol": 1e-9,
            "feastol": 1e-10,
        },
    )
    if result["x"] is None:
        return None
    w = np.maximum(0.0, np.array(result["x"]).ravel()[:-1])
    w = np.round(w, 10) / np.where(norms > 0, norms, 1)
    combined = np.einsum("i,ijk->jk", w, cuts)
    margin = -float(np.linalg.eigvalsh(combined)[-1])
    if margin <= 1e-9 or not np.isfinite(margin):
        return None
    return dict(weights=w.tolist(), margin=margin)


def angular_columns(energy, angles, speeds, sectors):
    """Map every independent 2s and 2p S-matrix change to the detector."""
    incident = sqrt(2 * energy / HARTREE_EV)
    columns, names = [], []
    for j in sectors:
        for l in (0, 1):
            for ell in range(abs(j - l), j + l + 1, 2):
                for spin in (0, 1):
                    col = np.zeros((len(angles), 4, 2), complex)
                    for m in range(l + 1):
                        idx = 1 + l + m
                        radial = (
                            sqrt(pi * (2 * j + 1)) * 1j ** (j - ell) / (1j * incident)
                        )
                        col[:, idx, spin] = (
                            radial
                            * cg(l, m, ell, -m, j)
                            * np.array(
                                [harmonic(ell, -m, cos(radians(a))) for a in angles]
                            )
                            / np.sqrt(speeds[:, idx])
                        )
                    columns.append(col)
                    names.append((j, 1 + l, ell, spin))
    return np.stack(columns, axis=-1), names


def angular_design(record, sectors):
    det = Detector(record, record["rows"])
    cols, names = angular_columns(record["energy"], det.angles, det.speed, sectors)
    return det, cols, names


def negative(q, margin):
    """Prove Q + margin I < 0 by integer leading minors, with outward rounding."""
    real, imag = (q.real, q.imag) if isinstance(q, np.ndarray) else q
    if not (np.array_equal(real, real.T) and np.array_equal(imag, -imag.T)):
        raise ValueError("Non-Hermitian detector")
    values = np.block([[real, -imag], [imag, real]])
    n = len(values)
    # Truncation costs less than one integer unit per entry. Subtract n
    # units on the diagonal to cover the full row sum of this error.
    scale = 2**60
    a = [[int(-F(x) * scale) for x in row] for row in values]
    previous = 1
    for i in range(n):
        a[i][i] -= n + 1 + int(F(margin) * scale)
    for k in range(n):
        pivot = a[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, n):
            for j in range(i, n):
                numerator = pivot * a[i][j] - a[k][i] * a[k][j]
                a[i][j], remainder = divmod(numerator, previous)
                if remainder:
                    raise ArithmeticError("Inexact leading minor")
        previous = pivot
    return True


def count_weights(channel, limit):
    """Coefficients of the unnormalized 2s, p0, p1 intensities and constant."""
    return {
        "two_s": (1, 0, 0, -limit),
        "two_p": (0, 1, 2, -limit),
        "excitation": (1, 1, 2, -limit),
        "s_over_p": (1, -limit, -2 * limit, 0),
        "lam": (0, 1 - limit, -2 * limit, 0),
    }[channel]


def verify_bound(record, result, *, test=(10, "excitation"), required=None):
    """Rebuild the weighted count inequalities independently using rationals."""
    det, cols, _ = angular_design(record, range(result["last_j"] + 1))
    design = np.concatenate((det.base[..., None], cols), axis=-1)
    n = design.shape[-1]
    real, imag = (np.full((n, n), F(0), dtype=object) for _ in range(2))
    table = record["rows"]
    lo, hi = intervals(table)
    priority = reference_mask(table)
    eps = F(str(result["amplitude_error"]))
    error = F(0)
    for term in result["terms"]:
        i, side = term["row"], term["side"]
        row = table[i]
        if side not in ("lower", "upper", "test"):
            raise ValueError("Unregistered comparison")
        # All Williams endpoints here have at most seven decimal places.
        limit = F(str(round((lo if side == "lower" else hi)[i], 12)))
        if side == "test":
            if (row["angle"], row["channel"]) != test:
                raise ValueError("Unexpected forward observable")
            limit = F(str(result["limit"]))
            # A derived lower bound uses the detector direction and channel only.
            # The caller supplies its proof from other, reference-passing readings.
            if required is None and not priority[i]:
                raise ValueError("Unregistered comparison")
            if limit > (F(str(lo[i])) if required is None else required):
                raise ValueError("Bound does not exclude the required lower endpoint")
        elif not priority[i]:
            raise ValueError("Unregistered comparison")
        elif not result["first"] <= row["angle"] <= result["last"]:
            raise ValueError("Control outside the specified range")
        w = F(str(term["weight"]))
        if w <= 0:
            raise ValueError("The sum requires positive weights")
        if side == "upper":
            w = -w
        coefficients = count_weights(row["channel"], limit)
        real[0, 0] += w * coefficients[3]
        a = det.angles.index(row["angle"])
        for c, coeff in enumerate(coefficients[:3], 1):
            if not coeff:
                continue
            for spin, share in enumerate(SPIN_WEIGHTS):
                k = w * coeff * F(share) * F(det.speed[a, c])
                z = design[a, c, spin]
                x, y = (np.array([F(v) for v in part]) for part in (z.real, z.imag))
                real += k * (np.outer(x, x) + np.outer(y, y))
                imag += k * (np.outer(x, y) - np.outer(y, x))
                # Bound any complex baseline perturbation <= eps in this
                # channel. The homogenizing coordinate also satisfies |1|<=||v||.
                error += abs(k) * eps * (2 * sum(abs(x) + abs(y)) + eps)
    if sum(t["side"] == "test" for t in result["terms"]) != 1:
        raise ValueError("Missing or repeated forward test")
    if not negative((real, imag), error):
        raise ArithmeticError("The proposed combination does not certify exclusion")
    return float(error)


def common_bound():
    """Rounded integer weights from the 36-orbital search, in detector row order."""
    weighted = [
        (6, "upper", 206),
        (8, "lower", 97),
        (15, "upper", 35),
        (40, "upper", 282),
        (48, "upper", 143),
        (52, "lower", 510),
        (60, "upper", 4),
        (61, "upper", 68),
        (63, "lower", 163),
        (65, "upper", 41),
        (67, "upper", 27),
        (0, "test", 27),
    ]
    return dict(
        last_j=2,
        first=20,
        last=120,
        limit=7.30,
        amplitude_error=1e-5,
        terms=[dict(row=i, side=side, weight=w) for i, side, w in weighted],
    )


def forward_bound(record, last_j, first=20, last=120, limit=7.30, amplitude_error=1e-7):
    """Try to exclude the stated 10 degree total using the other angles alone."""
    det, cols, _ = angular_design(record, range(last_j + 1))
    # An invertible change of units helps the numerical search. Apply it
    # identically to every cut, then recheck in the original coordinates.
    cols *= np.max(abs(det.base)) / np.max(abs(cols), axis=(0, 1, 2))
    design = np.concatenate((det.base[..., None], cols), axis=-1)
    tab = {
        a: forms(speed, z)
        for a, speed, z in zip(det.angles, det.speed, design, strict=True)
    }
    rows = record["rows"]
    ids = [
        i
        for i, keep in enumerate(reference_mask(rows))
        if keep and first <= rows[i]["angle"] <= last
    ]
    (test,) = [
        i
        for i, r in enumerate(rows)
        if r["angle"] == 10 and r["channel"] == "excitation"
    ]
    cuts, labels = inequalities([rows[i] for i in ids], tab)
    labels = [(ids[i], side) for i, side in labels] + [(test, "test")]
    n, d = tab[10]["excitation"]
    trial = separate(np.concatenate((cuts, (n - limit * d)[None])))
    if trial is None:
        return None
    terms = [
        dict(row=i, side=side, weight=w)
        for (i, side), w in zip(labels, trial["weights"], strict=True)
        if w > 0
    ]
    result = dict(
        last_j=last_j,
        first=first,
        last=last,
        limit=limit,
        amplitude_error=amplitude_error,
        terms=terms,
    )
    result["error_allowance"] = verify_bound(record, result)
    return result
