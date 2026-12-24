"""Finite enclosures for a common material strength under several counting protocols."""


def intersection(first, second):
    return [
        [max(a, c), min(b, d)]
        for a, b in first
        for c, d in second
        if max(a, c) <= min(b, d)
    ]


def excitation_from_ratio(elastic, observed, width):
    if elastic < 0 or not 0 <= width < observed:
        raise ValueError(
            "A ratio bound requires a positive denominator and measured ratio"
        )
    return elastic / (observed + width), elastic / (observed - width)


def minimum_loss_change(
    lower, upper, anchor, xmin, xmax, sd_low, sd_high, *, minimum=min, maximum=max
):
    """Least loss difference over one prediction interval and the same uncertain observation."""

    def loss(delta):
        return (maximum(0, -delta) / sd_low) ** 2 + (maximum(0, delta) / sd_high) ** 2

    def change(x):
        closest = minimum(upper, maximum(lower, x))
        return loss(closest - x) - loss(anchor - x)

    # Convexity makes loss(p-x)-loss(anchor-x) monotone in x for each fixed p.
    return minimum(change(xmin), change(xmax))
