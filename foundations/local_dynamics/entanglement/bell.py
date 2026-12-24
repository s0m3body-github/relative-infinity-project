"""Event-ready records. A trial enters before evaluating the two readouts."""
import csv
from itertools import product
import math
import numpy as np
from scipy.stats import binom, fisher_exact
from .batch import DATA, main

TAU = 2 * 5.4e-6
LOCAL = .75 + 3*(TAU + TAU**2)


def sign(a, b, plus):
    return (-1)**(a * (b ^ plus))


def vertices(plus):
    # A history fixed before fresh settings selects at most a mixture of these.
    for x0, x1, y0, y1 in product((-1, 1), repeat=4):
        yield sum(x*y == sign(a, b, plus) for a,x in enumerate((x0,x1))
                  for b,y in enumerate((y0,y1)))


def trial_record(campaign, shift, duration):
    first = campaign == "1"
    files = [("1", 5426350)] if first else [("2_old",5426000), ("2_new",5425300)]
    accepted = []
    for label, start0 in files:
        start = (start0, 5425700 if first else 5425100)
        width = 52450 if first else 50000
        with (DATA / f"delft{label}.csv").open(newline="") as stream:
            for index, row in enumerate(csv.reader(stream), 1):
                day,run,t,c,u,d,a,b,_,_,r,s,e,f,g,h = map(int, row[1:])
                plus = int(c == d)
                if (first and plus) or e or f or 0 < g <= 250 or 0 < h <= 250:
                    continue
                if not 0 <= t - start[c] - shift < width:
                    continue
                if not 0 <= u - start[d] - shift - 250000 < ((4000,2500)[d] if plus else width):
                    continue
                x, y = (1 if 10620 < v <= 10620+duration else -1 for v in (r,s))
                accepted.append((plus,a,b,x,y,day,label,index))
    return accepted


def table(part, plus):
    counts = np.zeros((4,4), dtype=int)
    for _,a,b,x,y,*_ in part:
        counts[2*a+b, 2*int(x<0)+int(y<0)] += 1
    n = counts.sum(axis=1)
    if n.min() == 0:
        raise ValueError("Empty setting")
    corr = (counts @ [1,-1,-1,1])/n
    orient = np.array([sign(a,b,plus) for a,b in product((0,1), repeat=2)])
    # Compare P(local + | same local setting, remote 0 vs 1). No sign relabelling.
    marginal = {}
    for station, vals in (("A", counts[:,0]+counts[:,1]), ("B", counts[:,0]+counts[:,2])):
        for bit in (0,1):
            sel = [2*bit,2*bit+1] if station=="A" else [bit,bit+2]
            obs = np.array([vals[sel],n[sel]-vals[sel]])
            p = vals[sel]/n[sel]
            marginal[station+str(bit)] = dict(delta=float(p[1]-p[0]),
                                               fisher=float(fisher_exact(obs)[1]))
    return dict(counts=counts.tolist(), settings=n.tolist(), E=corr.tolist(),
                S=float(orient@corr), se=float(np.sqrt(((1-corr**2)/n).sum())),
                signed=(orient*corr).tolist(), marginal=marginal, n=len(part))


def summarize(records):
    k = sum(sign(a,b,plus) == x*y for plus,a,b,x,y,*_ in records)
    n = len(records)
    parts = {label:table(chunk,i) for i,label in enumerate(("minus","plus"))
             if (chunk := [r for r in records if r[0]==i])}
    return dict(n=n, wins=k, p=float(binom.sf(k-1,n,LOCAL)),
                S=sum(r["n"]*r["S"] for r in parts.values())/n,
                se=math.sqrt(sum((r["n"]*r["se"])**2 for r in parts.values()))/n,
                **parts)


def run(campaign, shift, duration):
    sample = trial_record(campaign, int(shift), int(duration))
    result = summarize(sample)
    result["accepted"] = [[r[-2],r[-1]] for r in sample]
    return result


def reduce(rows):
    for plus in (0,1):
        assert max(vertices(plus)) == 3
    one,two = [rows[c,"0","3700"] for c in ("1","2")]
    if (one["n"],one["wins"],two["n"],two["wins"]) != (245,196,300,237):
        raise ValueError("Published controls did not replay")
    # Calibration from 2015 only, equal marginals and isotropic visibility.
    v = min(1., math.sqrt(2)*(2*one["wins"]/one["n"]-1))
    transfer = {}
    for m in ("minus","plus"):
        s = two[m]
        k = round((s["n"]+np.dot(s["settings"],s["signed"]))/2)
        def score(q):
            return dict(predicted_wins=q*s["n"], prediction_minus_data=q*s["n"]-k,
                        oriented_residuals=[2*q-1-r for r in s["signed"]],
                        log_score=k*math.log(q)+(s["n"]-k)*math.log(1-q))
        transfer[m] = dict(n=s["n"],wins=k, joint=score((1+v/math.sqrt(2))/2),
                           symmetric_local=score(.75), ideal=score((1+1/math.sqrt(2))/2))
    def compact(row):
        return {key:row[key] for key in ("wins","n","S","p")}
    return dict(primary=[{k:w for k,w in r.items() if k!="accepted"} for r in (one,two)],
                visibility=v,transfer=transfer,local_win_ceiling=LOCAL,
                sensitivities={"/".join(k):compact(r) for k,r in sorted(rows.items())})


if __name__ == "__main__":
    main(run, reduce)
