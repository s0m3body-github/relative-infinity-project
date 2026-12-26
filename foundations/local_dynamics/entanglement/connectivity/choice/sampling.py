"""Plug-in Monte Carlo standard errors for independent pairs at one setting."""
import math

INDICATORS = {"index_changed", "record_changed", "a_changed", "b_changed", "product_changed"}
SIGNS = {"first", "independent", "send_a", "send_b", "product", "minimum",
         "a_sender", "b_receiver", "a_receiver", "b_sender"}


def standard_errors(means, n):
    """Use one second moment per observable, preserving both replays of each pair."""
    if n <= 0 or int(n) != n or not all(math.isfinite(x) for x in means.values()):
        raise ValueError("Invalid pair count or means")
    if any(not 0 <= means[key] <= 1 for key in INDICATORS & means.keys()):
        raise ValueError("Invalid proportion")
    changed = means.get("product_changed")
    if {"a_changed", "b_changed", "record_changed"} <= means.keys():
        a, b, union = (means[k] for k in ("a_changed", "b_changed", "record_changed"))
        if not max(a, b) <= union <= min(1., a+b+1e-14):
            raise ValueError("Inconsistent union of sign changes")
        # A product flips iff exactly one sign flips, including in the old archive
        # where only the two marginals and their union are available.
        xor = 2*union - a - b
        if changed is not None and abs(changed-xor) > 1e-14:
            raise ValueError("Mismatched product flips")
        changed = xor
    errors = {}
    for key, mean in means.items():
        if key in INDICATORS:
            second = mean
        elif key in SIGNS:
            second = 1.
        elif key == "local_chsh":
            second = 4.
        elif key == "order_delta" and changed is not None:
            second = 4*changed
        else:
            raise ValueError(f"No second moment for {key}")
        variance = second - mean**2
        if variance < -1e-14:
            raise ValueError(f"Inconsistent second moment for {key}")
        errors[key] = math.sqrt(max(0., variance)/n)
    return errors


def pair_estimates(block_stats, n):
    means = {k: v[0] for k, v in block_stats.items()}
    se = standard_errors(means, n)
    return ({k: [v, se[k]] for k, v in means.items()},
            {k: v[1] for k, v in block_stats.items()})
