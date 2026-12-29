"""Compare exact norms, including asymmetric, clipped and odd-width supports."""
from .batch import submit,tests
from .window import window_test

SIZES = (*range(1,41),48,56,64)
PARTS = list(map(str,range(len(SIZES))))


def evaluate(part):
    if part=="tests":
        return tests("foundations.agency.through.counting.test_window")
    return window_test(SIZES[int(part)])


def review(rows):
    a = [rows[k] for k in PARTS]
    return dict(flags=[r["n"] for r in a if r["flags"]],tests=rows["tests"]["tests"],
                sizes=len(a),last=a[-1],**{k:sum(r[k] for r in a)
                                          for k in ("windows","full","direct","reports")})


if __name__=="__main__":
    submit("window",PARTS,["window.py","test_window.py"],evaluate,review)
