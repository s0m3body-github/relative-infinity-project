"""Sensitivity of the 2015 double phase to position and velocity at the first laser pulse."""

import json
from dataclasses import replace

from . import gravity, source


def sensitivity():
    field, pulses = gravity.published_inputs()
    low, high, _, slope = source.fit_layers(source.training_fields(field))
    ta = pulses.period + pulses.apex_after_middle

    # z0 + v0 t - g t²/2 gives apex at ta and z_apex = z0 + v0²/(2g).
    def phase_shift(dz, dv):
        changed = replace(
            pulses,
            lower_apex=pulses.lower_apex + dz + ta * dv + dv**2 / (2 * pulses.fall_g),
            apex_after_middle=pulses.apex_after_middle + dv / pulses.fall_g,
        )
        components = source.source_phases((low, high), changed, "potential", panels=8)
        background = (
            gravity.K * pulses.period**2 * slope * 1e-6 * (dz + pulses.period * dv)
        )
        return [w * (p + background) for w, p in zip([1, -2, 1], components)]

    def derivative(h, axis):
        plus, minus = (
            (phase_shift(h, 0), phase_shift(-h, 0))
            if axis == "z"
            else (phase_shift(0, h), phase_shift(0, -h))
        )
        return [(p - m) / (2 * h) for p, m in zip(plus, minus)]

    result = {}
    for axis in ("z", "v"):
        fine, coarse = derivative(1e-5, axis), derivative(1e-4, axis)
        result[axis] = {
            "individual_jacobian": fine,
            "common_jacobian": sum(fine),
            "stepsize_check_max": max(abs(x - y) for x, y in zip(fine, coarse)),
            "common_increment_for_published_statistical_error": 0.0006 / abs(sum(fine)),
        }
    lo, hi = -0.006, 0.0
    target = 0.5533
    if not sum(phase_shift(lo, 0)) > target > sum(phase_shift(hi, 0)):
        raise ValueError("Measured phase outside the selected height branch")
    for _ in range(24):
        mid = (lo + hi) / 2
        if sum(phase_shift(mid, 0)) > target:
            lo = mid
        else:
            hi = mid
    result["illustrative_common_z_shift_to_observed_m"] = (lo + hi) / 2
    return result


if __name__ == "__main__":
    print(json.dumps(sensitivity(), indent=2))
