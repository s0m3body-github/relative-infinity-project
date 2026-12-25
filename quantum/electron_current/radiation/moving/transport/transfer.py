"""Temporal current at fixed spacelike transfer, including unequal external energies."""
from decimal import Decimal as D, localcontext
from pathlib import Path

from . import precision as hp
from .stability import constants, filtered_kernel
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("model.py", "precision.py", "stability.py", "transfer.md",
                                "transfer-push.json", "test_transfer.py")]
CASES = {"original": (".2", ".98", ".5"), "higher": (".2", ".98", ".75"),
         "light-low": (".35", ".987", ".25"), "light-high": (".35", ".987", ".75"),
         "heavy-low": (".65", ".987", ".25"), "heavy-high": (".65", ".987", ".75")}


def forecast(m, M, Q, n):
    N, Np, _, F = hp.continuum(m, M, n, Q)
    # Integrate the cube of the Feynman denominator by parts in u.
    change = D(0)
    for z, w in hp.panels([D(i)/16 for i in range(17)], n):
        b = z*(1-z)
        a = z*m*m+(1-z)*(1-m)**2-b*M*M
        c = Q*Q*z*z/4
        r = (c/(a+c)).sqrt()
        atanh = ((1+r)/(1-r)).ln()/2
        second = (1/((a+c)*a)+atanh/(r*(a+c)**2))/2
        third = (1/a**2+3*second)/(4*(a+c))
        change += 2*w*b*b*third/(4*hp.PI)
    slope = (change-F*Np)/N
    hop = constants(n)[1]
    breit = -hop*Q*Q*slope/(4*N)
    symmetric = 2*(1+Q*Q/(4*M*M))*breit
    rest = symmetric+hop*Q*Q*(1-F)/(4*M*M*N)
    return F, slope, breit, symmetric, rest


def temporal(left, right, E, Ep, r, rp):
    ni = nf = rho = D(0)
    for (f, u, a, b), (fp, v, c, bp) in zip(left, right, strict=True):
        if b != bp or u <= r or v <= rp:
            raise ArithmeticError("spectator or pole")
        ni += f/(u-r)**2
        nf += fp/(v-rp)**2
        time = D(0)
        for sign in (-1, 1):
            t = 1/(a+b-sign*E)
            same = t/(c+b-sign*Ep)
            opposite = (t+1/(c+b+sign*Ep))/(a+c+sign*(Ep-E))
            time += sign*((a+c)*same+(a-c)*opposite)
        # f includes the squared neutral vertex and integration weight.
        rho += f*time/(4*c*(a+b))
    return rho/((E+Ep)*(ni*nf).sqrt())


def level(m, M, Q, F, n, inv):
    alpha, hop = constants(n)
    zero = D(0)
    def kernel(p):
        return list(filtered_kernel(m, M, inv, p, n, alpha))
    rest = kernel(zero)
    base = sum(f/w for f, w, _, _ in rest)
    def shift(rows, p, law):
        if law == "fixed":
            return zero
        k = 2*inv*hp.sine(p/(2*inv))
        x = hop*k*k/(inv**4*base) if law == "hop" else zero
        return hp.pole(rows, base/(1-x), zero)

    right = kernel(Q/2)
    left = [right[i ^ 1] for i in range(len(right))]  # consecutive +k and -k
    out = {"breit": {}, "rest": {}, "mismatch": {}}
    for law in ("fixed", "filter", "hop"):
        r = shift(right, Q/2, law)
        E = (M*M+Q*Q/4+r).sqrt()
        form = temporal(left, right, E, E, r, r)
        out["breit"][law] = str((form-F)*inv**4)
        # Solve q²-omega²=Q² and the final-state pole simultaneously.
        rp = zero
        for _ in range(8):
            q = (Q*Q+((Q*Q+rp)/(2*M))**2).sqrt()
            final = kernel(q)
            rp = shift(final, q, law)
            Ep = (M*M+q*q+rp).sqrt()
            mismatch = q*q-(Ep-M)**2-Q*Q
            if abs(mismatch) < D("1e-32"):
                break
        form = temporal(rest, final, M, Ep, zero, rp)
        out["rest"][law] = str((form-F)*inv**4)
        out["mismatch"][law] = str(mismatch)
    return out


def calculate(case, n, pitches=(64, 128, 256)):
    m, M, Q = map(D, CASES[case])
    F, slope, breit, symmetric, rest = forecast(m, M, Q, n)
    return dict(order=n, F=str(F), slope=str(slope), breit=str(breit), rest=str(rest),
                symmetric=str(symmetric),
                levels={str(inv): level(m, M, Q, F, n, inv) for inv in pitches})


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_transfer")
    flags, comparisons = [], {}
    with localcontext() as ctx:
        ctx.prec = 52
        low, high = (calculate(part, n) for n in hp.ORDERS)
        mismatch = max(abs(D(v)) for data in (low, high) for row in data["levels"].values()
                       for v in row["mismatch"].values())
        if mismatch > D("1e-20"):
            flags.append("transfer")
        for frame in ("breit", "rest"):
            reference = D(high[frame])
            for law in ("filter", "fixed", "hop"):
                key = frame+"-"+law
                actual, coarse = (D(d["levels"]["256"][frame][law]) for d in (high, low))
                delta = (actual-(reference if law == "filter" else 0))/abs(reference)
                refinement = abs(actual-coarse)/abs(reference)
                comparisons[key] = dict(error=float(delta), change=float(refinement))
                if abs(delta) > D(".01") or refinement > D(".001"):
                    flags.append(key)
        omitted = (D(high["levels"]["256"]["rest"]["filter"])-D(high["symmetric"]))/abs(D(high["rest"]))
    return dict(inputs=CASES[part], coarse=low, fine=high, comparisons=comparisons,
                mismatch=float(mismatch), omitted=float(omitted), flags=flags)


def review(rows):
    new = [rows[k] for k in CASES if k != "original"]
    checks = [t for k in CASES for t in rows[k]["comparisons"].values()]
    misses = sum(abs(r["omitted"]) > .01 for r in new)
    return dict(new=len(new), omitted_misses=misses, comparisons=len(checks),
                mismatch=max(rows[k]["mismatch"] for k in CASES),
                error=max(abs(t["error"]) for t in checks), change=max(t["change"] for t in checks),
                flags=[] if misses else ["no discrimination"])


if __name__ == "__main__":
    run("emitter-frame", ["tests", *CASES], FILES, evaluate, review)
