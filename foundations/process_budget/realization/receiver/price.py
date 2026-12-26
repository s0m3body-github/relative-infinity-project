"""Independent determinant and tail check on the hardest product-source exclusions."""
from flint import acb, acb_mat, arb
from . import fit, score


def minors(a):
    for k in range(1,len(a)+1):
        det = acb_mat([row[:k] for row in a[:k]]).det()
        if not det.imag.contains(0) or not det.real>0:
            raise ArithmeticError("Nonpositive price")


def check(row):
    r = row["sides"]
    lo = row["lo"]
    n,m,d = lo["n"],lo["m"],lo["d"]
    # Rebuild complete sources by a binomial amplitude recurrence.
    cols,tail = [],[]
    for k in range(-8,9):
        z = acb(0,k*arb.pi()/128).exp()
        v = [((2+z)/3)**n]
        for j in range(n):
            v.append(v[-1]*(z-1)/(z+2)*(arb(2*(n-j))/(1+j)).sqrt())
        loss = sum((q*q.conjugate()).real for q in v[m:])
        if not (loss+sum((q*q.conjugate()).real for q in v[:m])).contains(1):
            raise ArithmeticError("Incomplete source")
        # Difference of full and unnormalized restricted rank-one operators
        # has positive eigenvalue (loss+sqrt(4 loss - 3 loss^2))/2.
        a = max(arb(0),loss.upper())
        tail.append((a+(4*a-3*a*a).sqrt())/2 if a>0 else arb(0))
        cols.append(v[:m])
    h = fit.unpack(lo["h"],m,1)
    minors(h)
    for x in range(18,67,12):
        b = [v.copy() for v in h]
        for i,col in enumerate(cols):
            weight = arb(sum(d[4*i+j] for j,t in enumerate((24,36,48,60)) if abs(t-x)<12))/r
            for j,u in enumerate(col):
                for l,v in enumerate(col):
                    b[j][l] -= weight*u*v.conjugate()
        minors(b)
    trace = sum(h[j][j].real for j in range(m))
    margin = sum(abs(w)*tail[j//4] for j,w in enumerate(d))
    denom = sum(map(abs,d))
    grids = {g:[arb(str(a)) for v in score.tables(g) for a in v] for g in (60,90,120)}
    results = {}
    for key in ("60","90","120","both"):
        chosen = [grids[g] for g in (60,90)] if key=="both" else [grids[int(key)]]
        total = sum(max((w*x).lower() for x in y) for w,y in zip(d,zip(*chosen),strict=True))
        err = (total-trace-margin)/denom
        results[key] = dict(lower=float(err),allowance=float(err-arb(".01")),
                            excluded=bool(err>arb(".01")))
    return dict(n=n,tail=float(margin/denom),grids=results,
                flags=[] if results["both"]["excluded"] else ["no separation"])
