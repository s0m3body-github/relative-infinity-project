"""Draw preparations and a separate permutation for opaque trial IDs."""

import secrets


def draw():
    """Return the states in preparation order and their shuffled indices."""
    rng = secrets.SystemRandom()

    def ordinary_state():
        return [rng.uniform(0.25, 0.875), rng.choice((-1, 1))]

    states = [ordinary_state() for _ in range(12)]
    states.append([0, 1])
    states.extend(ordinary_state() for _ in range(2))
    order = list(range(len(states)))
    rng.shuffle(order)
    return dict(states=states, order=order)
