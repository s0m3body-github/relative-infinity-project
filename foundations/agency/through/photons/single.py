"""Check the maximum single-spike-event contrast for a single flash."""
from math import ceil,expm1,log,sqrt
from .gate import aperture


def one(a,b):
    if a==b:
        return 0.
    if not b:
        return -expm1(-a)
    from scipy.special import pdtr
    k = ceil((a-b)/log(a/b))
    return float(pdtr(k-1,b)-pdtr(k-1,a))


def switched(a,b):
    if a==b or not b:
        return one(a,b)
    from scipy.stats import skellam
    return float(skellam.cdf(0,b,a)-skellam.cdf(0,a,b))


def compare(items,variant):
    full,weighted,_ = aperture()
    cells = [z["reports"][variant]["levels"] for z in items]
    size = 2*sum(len(cell)-1 for cell in cells if cell)
    rows = []
    for z,levels in zip(items,cells):
        if not levels:
            continue
        low = levels[0]
        for high in levels[1:]:
            margin = sqrt(.5*(1/low[1]+1/high[1])*log(2*size/.05))
            for j in (2,3):
                delta = high[j]/high[1]-low[j]/low[1]
                lower = max(0.,abs(delta)-margin)
                if lower<=0:
                    continue
                a,b = high[0]*full,low[0]*full
                s,t = one(a,b),switched(a,b)
                u,v = one(high[0]*weighted,low[0]*weighted),switched(high[0]*weighted,low[0]*weighted)
                if min(t-s,v-u)<-1e-10:
                    raise ArithmeticError("discarding second sample")
                rows.append(dict(new=z["affected"],post=j==3,lo=[low[j],low[1]],hi=[high[j],high[1]],
                                 means=[b,a],delta=delta,lower=lower,one=s,two=t,
                                 weighted_one=u,weighted_two=v,
                                 excess=lower-s,paired_excess=lower-t))
    return dict(nonzero=len(rows),full=[sum(r["lower"]>r[c]+1e-10 for r in rows) for c in ("one","two")],
                weighted=[sum(r["lower"]>r[c]+1e-10 for r in rows) for c in ("weighted_one","weighted_two")],
                worst=max(rows,key=lambda x:x["excess"]),failed=[r for r in rows if r["excess"]>1e-10])
