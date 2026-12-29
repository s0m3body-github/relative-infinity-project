"""Compare every setting and coupling across all orders with the full target."""

from .packet import submit, tests
from .cluster import SETTINGS, verify

PARTS = ["".join(map(str, k)) for k in SETTINGS]


def evaluate(k):
    if k == "tests":
        return tests(
            "foundations.present.answers.test_cluster",
            "foundations.present.answers.test_pair",
        )
    return dict(flags=[], **verify(tuple(map(int, k))))


def review(rows):
    coverage = [sum(rows[k]["changed"][j] // 8 for k in PARTS) for j in range(4)]
    blocks = sum(rows[k]["blocks"] for k in PARTS)
    fixed = all(rows[k]["fixedPairChanges"] == rows[k]["maxPair"] == 8 for k in PARTS)
    return dict(
        flags=(
            []
            if coverage == [5, 5, 3, 3] and fixed and blocks == 2688
            else ["order checks"]
        ),
        tests=rows["tests"]["tests"],
        coverage=coverage,
        blocks=blocks,
        fixedPairAttainsMaximum=fixed,
    )


if __name__ == "__main__":
    submit(
        "clusterorder",
        PARTS,
        [
            "cluster.py",
            "pair.py",
            "test_cluster.py",
            "test_pair.py",
            "../../../repo/publication/diligence/papers/scope.py",
            "../../../repo/publication/diligence/papers/bancal.py",
        ],
        evaluate,
        review,
    )
