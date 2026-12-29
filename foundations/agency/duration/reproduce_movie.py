"""Replay the Sherman contrast from four deposited files, emitting aggregates only."""
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path

HERE = Path(__file__).parent
REFERENCE = HERE / "movie-aggregate.json"
REPLAY = HERE / "movie-replay.json"


def difference(left, right, path="root"):
    """Match keys, counts and verdicts exactly. Return the largest float discrepancy."""
    if type(left) is type(right):
        if isinstance(left, dict) and left.keys() == right.keys():
            return max((difference(left[k], right[k], f"{path}.{k}") for k in left), default=0.)
        if isinstance(left, list) and len(left) == len(right):
            return max((difference(x, y, f"{path}[{i}]")
                        for i, (x, y) in enumerate(zip(left, right))), default=0.)
        if isinstance(left, float):
            if isfinite(left) and isfinite(right) and abs(left - right) <= 1e-10:
                return abs(left - right)
        elif left == right:
            return 0.
    raise ValueError(f"mismatch at {path}")


def verify_inputs(sources, *, include_data=True):
    for name, digest in sources.items():
        if not include_data and "/data/" in name:
            continue
        with Path(name).open("rb") as stream:
            value = sha256()
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                value.update(chunk)
        if value.hexdigest() != digest:
            raise ValueError(f"wrong input {name}")


def aggregate(rows):
    from . import score
    if set(rows) != set(score.PARTS):
        raise ValueError("incomplete set of folds")
    audit = score.review(rows)
    if audit["flags"]:
        raise ValueError("failed movie checks")
    del audit["jackknife_replicates"]
    # Normalize NumPy results and tuples as in the original JSON reduction.
    return json.loads(json.dumps(audit, allow_nan=False))


def main():
    saved = json.loads(REFERENCE.read_text())
    verify_inputs(saved["sources"])
    from . import score
    obtained = aggregate({part: score.evaluate(part) for part in score.PARTS})
    gap = difference(saved["audit"], obtained)
    print(json.dumps(dict(max_absolute_difference=gap, audit=obtained), allow_nan=False))


if __name__ == "__main__":
    main()
