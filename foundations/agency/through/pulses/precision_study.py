"""Optimal relative ambiguity and noise amplification on a fixed grid."""
from fractions import Fraction as F
from .batch import submit,tests
from .chebyshev import challenge, coefficients, error_budget

PARTS = [str(n) for n in range(1,33)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.pulses.test_chebyshev")
    a = F(int(k),33)
    ns = [F(0),F(1,10**6),F(1,1000),F(1,100)]
    degrees = range(1,13)
    errors = [challenge(a,d) for d in degrees]
    budgets = {str(n):[error_budget(a,d,n) for d in degrees] for n in ns}
    choices = {k:dict(degree=vals.index(min(vals))+1,bound=float(min(vals)),last=float(vals[-1]))
               for k,vals in budgets.items()}
    return dict(flags=["numeric check"] if max(errors)>1e-12 else [],floor=str(a),
                worst=max(errors),choices=choices,
                exact=[str(coefficients(a,d)[1]) for d in degrees])


def review(rows):
    flags = []
    if any(rows[k]["choices"]["0"]["degree"]!=12 for k in PARTS):
        flags.append("noiseless")
    shorter = {n:sum(rows[k]["choices"][n]["degree"]<12 for k in PARTS)
               for n in rows["1"]["choices"]}
    sample = {}
    for d in range(1,13):
        v,e = coefficients(F(1,4),d)
        sample[str(d)] = dict(relative=float(e),gain=float(sum(map(abs,v))),
                              bound=float(error_budget(F(1,4),d,F(1,1000))))
    return dict(flags=flags,tests=rows["tests"]["tests"],shorter=shorter,
                sample=sample,largest_residual=max(rows[k]["worst"] for k in PARTS))


if __name__=="__main__":
    submit("pulseprecision",PARTS,["challenge.md","chebyshev.py","test_chebyshev.py"],evaluate,review)
