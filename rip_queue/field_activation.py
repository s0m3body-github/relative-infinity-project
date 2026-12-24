"""Transfer intermittent and coherent strengths with a common hydrogen threshold."""

import numpy as np
from .backward_comparison import intervals

POWERS = (1, 2, 4)
THRESHOLD_EV = 10.2
TRAINING_EV = 100.0


def activation(energy, power):
    """Fraction of the fitted response, anchored at the original training energy."""
    return float(
        np.clip((energy - THRESHOLD_EV) / (TRAINING_EV - THRESHOLD_EV), 0, 1) ** power
    )


def allowed_share(angles, zero, trained, low, high):
    """Intersect the two-sided absolute-count inequalities with the probability interval."""
    lower, upper = 0.0, 1.0
    left = right = None
    for angle, a, b, lo, hi in zip(angles, zero, trained, low, high, strict=True):
        if a == b:
            if not lo <= a <= hi:
                return dict(allowed=None, constant_failure=angle)
            continue
        limits = sorted(((lo - a) / (b - a), (hi - a) / (b - a)))
        if limits[0] > lower:
            lower, left = float(limits[0]), angle
        if limits[1] < upper:
            upper, right = float(limits[1]), angle
    return dict(
        allowed=[lower, upper] if lower <= upper else None,
        lower=lower,
        upper=upper,
        lower_angle=left,
        upper_angle=right,
    )


def training_loss(y, observed, low, high):
    residual = y - observed
    return float(
        np.sum(
            (residual / np.where(residual < 0, observed - low, high - observed)) ** 2
        )
    )


def compare(results, rows, energy):
    """Mix the recorded intensities for intermittent events, retaining absolute calibration."""
    lo, hi = intervals(rows)
    angles = [r["angle"] for r in rows]
    obs = np.array([r["data"]["observed"] for r in rows])
    out = {}
    for detector in ("before_encounter", "frozen"):
        counts = {k: np.asarray(v[detector]["orbitals"]) for k, v in results.items()}
        zero, trained = (counts[k] for k in ("zero", "trained"))
        limits = {"plotted": allowed_share(angles, zero[:, 2], trained[:, 2], lo, hi)}
        if energy == 30:
            limits["outer"] = allowed_share(
                angles, zero[:, 2], trained[:, 2], *intervals(rows, True)
            )
        profiles = dict(counts)
        for k in POWERS:
            p = activation(energy, k)
            profiles[f"intermittent-{k}"] = zero + p * (trained - zero)
        reads = {}
        for name, z in profiles.items():
            values = z[:, 2]
            if not np.allclose(z[:, 0] + z[:, 1], values, rtol=1e-12, atol=1e-14):
                raise ArithmeticError("Orbital counts do not sum")
            reads[name] = dict(
                orbitals=z.tolist(),
                signed=(values - obs).tolist(),
                passes=int(((lo <= values) & (values <= hi)).sum()),
                misses=[
                    a
                    for a, ok in zip(
                        angles, (lo <= values) & (values <= hi), strict=True
                    )
                    if not ok
                ],
            )
        out[detector] = dict(angles=angles, allowed=limits, profiles=reads)
    return out


def training():
    from quantum.electron_current.collision_light.response import mixture
    from quantum.electron_current.collision_light.response.distorted_return import model

    rows = list(mixture.measurements())
    field = model.FIELDS["channel"]
    prior = model.load_fit(field)["primary"]
    det, *_ = field.prepare(34, TRAINING_EV, [r["angle_deg"] for r in rows])
    zero, trained = det.roots([0, prior["strength"]])[:, :, 2] ** 2
    observed, lo, hi = (
        np.array([r[k] for r in rows]) for k in ("observed", "lower", "upper")
    )
    loss = training_loss(trained, observed, lo, hi)
    if abs(loss - prior["objective"]) > 1e-8:
        raise ArithmeticError("Original laboratory objective changed")
    # The asymmetric squared loss is convex along a line of event mixtures.
    widths = np.where(trained < observed, observed - lo, hi - observed)
    derivative = float(2 * np.sum((trained - observed) * (trained - zero) / widths**2))
    return dict(
        angles=[r["angle_deg"] for r in rows],
        observed=observed.tolist(),
        lower=lo.tolist(),
        upper=hi.tolist(),
        zero=zero.tolist(),
        trained=trained.tolist(),
        loss_zero=training_loss(zero, observed, lo, hi),
        loss_trained=loss,
        derivative_at_one=derivative,
        passes_zero=int(((lo <= zero) & (zero <= hi)).sum()),
        passes_trained=int(((lo <= trained) & (trained <= hi)).sum()),
    )


def sector_masks(energy):
    from quantum.electron_current.collision_light.readout import HARTREE_EV

    all_j = set(range(113))
    k = np.sqrt(2 * energy / HARTREE_EV)
    masks = {}
    for j in (2, 3, 4):
        masks[f"J={j}"] = {j}
        masks[f"all except J={j}"] = all_j - {j}
    masks["J=2..4"] = {2, 3, 4}
    for high in (1, 4, 8, 16):
        low = set(range(high + 1))
        masks[f"J<={high}"] = low
        masks[f"J>{high}"] = all_j - low
    for radius in (2, 6, 12):
        inner = {j for j in all_j if (j + 0.5) / k < radius}
        masks[f"b<{radius}"] = inner
        masks[f"b>={radius}"] = all_j - inner
    return masks


def splice(off, on, energy, selected):
    key = str(energy)
    old = off["partials"][key]
    new = on["partials"][key]
    if old.keys() != new.keys():
        raise ValueError("Both endpoints need the same partial waves")
    return dict(
        off, partials={key: {j: new[j] if int(j) in selected else old[j] for j in old}}
    )


def selective_counts(off, on, energy, rows, anchor, coords, fraction):
    from .extended_beam_audit import frozen_counts

    return {
        name: frozen_counts(
            splice(off, on, energy, chosen), energy, rows, anchor, coords, fraction
        )
        for name, chosen in sector_masks(energy).items()
    }
