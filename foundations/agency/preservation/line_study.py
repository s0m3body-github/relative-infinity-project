"""Full local sign encoders and a masked reference over all 27 worlds."""
from fractions import Fraction as F
from .batch import plain, submit, tests
from .line import audit, worlds

PARTS = sorted(worlds())


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.preservation.test_line",
                     "foundations.agency.diagnosis.test_rates")
    return plain(audit(worlds()[k]))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    if F(rows["a0"]["twice"]) >= F(rows["a0"]["blank"]):
        flags.append("blank")
    def bigger(x, y):
        return [k for k in PARTS if F(rows[k][x]) > F(rows[k][y])]
    return dict(flags=flags, tests=rows["tests"]["tests"], cases=len(PARTS),
                reference={s: float(F(rows["a0"][s])) for s in
                           ("blank", "twice", "best_first", "optimum", "write_flip", "per_pair")},
                better_than_blank=bigger("best_first", "blank"),
                free_both=bigger("optimum", "blank"), repeat=bigger("twice", "blank"))


if __name__ == "__main__":
    submit("keepsign", PARTS, ["test_line.py"], evaluate, review)
