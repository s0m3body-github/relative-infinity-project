"""Two causal modes with common time constants in three atom interferometers."""

import sys
import numpy as np
from gravity.tungsten_phase import analyse, apparatus
from .. import phase, records
from . import (
    phase_oscillator as oscillator,
    return_phases as trace,
    return_validation as validation,
)


def simplex_fit(offset, slopes):
    """Least squares over two nonnegative shares whose sum is at most one."""
    corners = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    free = np.linalg.lstsq(slopes, -offset, rcond=None)[0]
    candidates = [free] if min(free) >= 0 and sum(free) <= 1 else []
    for a, b in zip(corners, np.roll(corners, -1, axis=0)):
        direction = slopes @ (b - a)
        size = direction @ direction
        step = np.clip(-direction @ (offset + slopes @ a) / size, 0, 1) if size else 0
        candidates.append(a + step * (b - a))
    return min(
        candidates, key=lambda x: (np.linalg.norm(offset + slopes @ x), sum(x), *x)
    )


def study(resolution, damping):
    ratio = int(damping) / 1000
    nt, _, nft, disk = trace.MESHES[resolution]
    rows = records.calibrated_settings()
    keys = [(r["height"], r["channel"]) for r in rows]
    train = keys.index((trace.HEIGHT, "upper"))
    obs = np.array([r["observed"] for r in rows])
    se = np.array([r["se"] for r in rows])
    standard = np.array(
        [
            (r["reference"] - r["observed"])
            / np.hypot(r["reference_position_se"], r["se"])
            for r in rows
        ]
    )
    base = []
    for potential in (
        trace.axis_potential,
        oscillator.radial_gradient,
        oscillator.vertical_gradient,
    ):
        traces = trace.stanford_traces(nt, potential)
        base.append([traces[k] for k in keys])
    base = np.array(base)
    base[1:] *= records.POSITION_SE
    s0 = base[:, :, -1]
    ds = np.diff(base, axis=2)
    flo, _ = trace.florence_trace(apparatus.NOMINAL, nft, disk)
    f0, fse = analyse.published_transfer()
    strength = (f0 - 0.000007) / flo[-1]
    curve, cal = validation.curvature_trace(nft, disk)
    c0 = curve[-1]
    offset = np.array(
        [(s0[0, train] - obs[train]) / se[train], (f0 - analyse.MEASURED) / fse]
    )

    def mode(period):
        def weights(n, dt):
            return oscillator.oscillating_weights(2 * n, dt / n, ratio, period)

        return (
            ds @ weights(nt, phase.T) - s0,
            0.000007
            + strength * (np.diff(flo) @ weights(nft, apparatus.NOMINAL.pulse_spacing))
            - f0,
            np.diff(curve) @ weights(nft, cal["pulse_spacing_s"]) - c0,
            validation.finite_gain(2 * cal["pulse_spacing_s"], period, ratio, 1.0),
        )

    # Each period is an absolute duration, shared by all three instruments.
    factors = (0.25, 0.5, 1.0, 2.0, 4.0)
    periods = [
        [x * spacing for x in factors]
        for spacing in (phase.T, apparatus.NOMINAL.pulse_spacing)
    ]
    modes = {t: mode(t) for group in periods for t in group}
    modes[0.0] = (np.zeros_like(s0), 0.0, 0.0, 1.0)

    def score(p, q):
        a, b = modes[p], modes[q]
        slopes = np.array([[a[0][0, train], b[0][0, train]], [a[1], b[1]]]) / np.array(
            [[se[train]], [fse]]
        )
        x, y = simplex_fit(offset, slopes)
        s = s0 + x * a[0] + y * b[0]
        sp = (s[0] - obs) / np.sqrt(se**2 + s[1] ** 2 + s[2] ** 2)
        c = c0 + x * a[2] + y * b[2]
        err = cal["prefix_error_rad"] * ((1 - x - y) + x * a[3] + y * b[3])
        held = (abs(standard) <= 2) & (np.arange(len(rows)) != train)
        return dict(
            periods_s=[p, q],
            shares=[x, y],
            training_pulls=(offset + slopes @ [x, y]).tolist(),
            pointwise_pulls=sp.tolist(),
            nominal_stat_pulls=((s[0] - obs) / se).tolist(),
            reference_passing_held=[int(sum((abs(sp) <= 2) & held)), int(sum(held))],
            curvature_rad=c,
            curvature_bound_rad=err,
            curvature_pull=(c - cal["observed_rad"]) / cal["se_rad"],
        )

    return dict(
        resolution=resolution,
        damping=ratio,
        readings=keys,
        training_row=train,
        reference_pulls=standard.tolist(),
        curvature_calibration=cal,
        prompt=score(0.0, 0.0),
        single=[score(p, 0.0) for p in sorted(modes) if p],
        paired=[score(p, q) for p in periods[0] for q in periods[1]],
    )


if __name__ == "__main__":
    from rip_queue.science import evidence, verdict

    evidence("paired-returns", study(*sys.argv[1:]))
    verdict("diagnostic")
