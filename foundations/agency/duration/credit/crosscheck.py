"""Second calculation from the verified first-attempt blocks using NumPy."""

from itertools import product
import numpy as np

from . import prefix


def independent(person, templates, ms, extra):
    """No normalized coordinates, scoring functions or grouping from the primary fit."""
    keys = list(templates)
    x = np.asarray(list(templates.values()))
    mu = x.mean()
    centers = np.array([a * x + (1 - a) * mu for a in (0.4, 0.7, 1.0)])
    corners = np.diff(np.asarray(list(product((-1, 1), repeat=4))), axis=1) * ms * 0.001
    if not ms:
        corners = corners[:1]
    bank = np.zeros((3, 3, 3))
    for block in person:
        ids = list(range(18))
        for t in range(16):
            if t >= len(block.rows) and block.status == "gap" and t > len(block.rows):
                break
            q = np.zeros((3, 3))
            if t < len(block.rows):
                row = block.rows[t]
                label = keys.index(row.key)
                y = np.asarray(row.y)
                if len(y) == 3 and min(y) > 2 * ms / 1000:
                    differences = (y + corners)[:, None, None, :] - centers[
                        None, :, ids, :
                    ]
                    errors = np.sum(differences**2, axis=-1)
                    for i, width in enumerate((0.1 * mu, 0.2 * mu, 0.4 * mu)):
                        raw = errors / (-2 * width**2)
                        normalized = raw[:, :, ids.index(label)] - np.logaddexp.reduce(
                            raw, axis=2
                        )
                        q[:, i] = np.exp(np.min(normalized, axis=0))
                ids.remove(label)
            wagers = np.array([0.25, 0.5, 0.75]) * (16 - t) / 16
            bank += np.log1p(wagers * (q[:, :, None] / (2 / (18 - t) + extra) - 1))
    return float(np.mean(np.exp(bank)))


def recompute(name, rda, logs, issued):
    people, templates = prefix.cohort(name, rda, logs)
    relative = {}
    for mode, ms, extra in (("two", 0, 0), ("20ms", 20, 0), ("20ms_extra05", 20, 0.05)):
        raw = [independent(p, templates, ms, extra) for p in people]
        raw.extend([0.0] * (prefix.SIZES[name] - len(raw)))
        ranked = np.sort(raw)
        means = np.cumsum(ranked) / np.arange(1, len(raw) + 1)
        check = dict(
            mean=means[-1],
            median=np.median(raw),
            without_max=means[-2],
            exceptions=np.count_nonzero(means >= 60),
        )
        relative[mode] = max(
            float(abs(v - issued[mode][k]) / max(1e-100, abs(issued[mode][k])))
            for k, v in check.items()
        )
    return relative


if __name__ == "__main__":
    import json
    from pathlib import Path
    import sys

    root = Path(sys.argv[1])
    saved = json.loads(Path(__file__).with_name("results.json").read_text())
    print(
        json.dumps(
            {name: recompute(name, root, root, saved[name]) for name in prefix.SIZES},
            sort_keys=True,
            indent=2,
            allow_nan=False,
        )
    )
