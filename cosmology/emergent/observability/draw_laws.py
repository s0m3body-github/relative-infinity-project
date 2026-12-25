"""Draw independent couplings on the scheduled node, followed by two controls."""

import secrets


def draw():
    rng = secrets.SystemRandom()
    laws = [rng.uniform(0.18, 0.48) for _ in range(13)]
    laws.extend([0.0, 1e-6])
    return {"laws": laws}
