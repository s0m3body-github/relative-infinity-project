"""Audit the finite-window packets using the unchanged propagation and independent loss scale."""
from math import log,exp
import json

from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import packet as x, common as c


def bounds(n):
    v = x.f.OBS[n]["count"]
    return v["value"]-2*(v["value"]-v["low"]),v["value"]+2*(v["high"]-v["value"])


def lifetime(read,orders):
    # Intersect bands in the reciprocal decay length. The two-recoil
    # normalization stays fixed. All ratios here precede spontaneous loss.
    lower,upper = 0.,float("inf")
    for n in orders:
        a,b = bounds(n)
        assert 0<a<b
        ratio = read[n]["number"]/read[2]["number"]
        lower = max(lower,log(ratio/b)/(n-2))
        upper = min(upper,log(ratio/a)/(n-2))
    if lower>upper or upper<=0:
        return None
    assert lower>0.
    ans = [1/upper,1/lower]
    for s in ans:
        for n in orders:
            a,b = bounds(n)
            value = exp(-(n-2)/s)*read[n]["number"]/read[2]["number"]
            assert a-1.e-10<=value<=b+1.e-10
    return ans


def main():
    old = json.loads((c.HERE/"packet_results.json").read_bytes())
    original,ids = parents("world-packet-run")
    assert old["inputs"]==ids and old["flags"]==["tests"]
    source = old["sources"]
    assert source["packet.py"]==sha(c.HERE/"packet.py")
    rows = {}
    for pars,packet in original:
        k = pars["part"]
        p = packet["reading.json"]
        assert p["parameters"]==pars and p["sources"]==source
        rows[k] = p["row"]
    assert set(rows)==set(x.PARTS)
    tests = c.tests("packet","reentry")
    assert tests["ok"] and tests["tests"]==7
    # The original clock and mask grouping must reproduce the archived extrema.
    trials = {}
    for a,b,d,w in x.OPTIONS:
        base = f"{a}_{b}_{d}_{w}"
        def group(n,m):
            tag = base if n!=2 else f"{a}_locked_1000_{w}"
            return rows[f"{n}_{tag}_{m}"]
        for mask in group(2,"fine")["data"]:
            def read(m):
                return {n:group(n,m)["data"][mask] for n in x.f.ORDERS}
            hi,lo = read("fine"),read("low")
            def normalized(read,s):
                return read[90]["number"]/read[2]["number"]*exp(-88/s)
            primary = lifetime(hi,(16,60,90))
            low = lifetime(lo,(16,60,90))
            delays = [x.f.count.compare(hi[n]["time"],x.f.OBS[n]["time"])["pull"]
                      if hi[n]["time"] else 1.e6 for n in (60,90)]
            # With a common pulse spacing the mirror distance follows directly
            # from the signed recoil sequence in the frozen camera model.
            gap = 2*x.p.RECOIL*45*(x.T-44*d*1.e-6)
            trials[base+"/"+mask] = dict(gap=gap,primary=primary,low=low,
                    all=lifetime(hi,(16,30,60,90)),single=lifetime(hi,(90,)),
                    delay=max(map(abs,delays)),observed=hi[90],anchor=hi[2],delay_pulls=delays,
                    count75=normalized(hi,75),count55=normalized(hi,55),
                    count55_change=abs(normalized(hi,55)-normalized(lo,55)),
                    contrast=hi[90]["contrast"],centre=hi[90]["centre"],
                    integrated=group(90,"fine")["contrast"])
    def summarize(sub):
        def window(which):
            valid = [k for k,y in sub.items() if y[which]]
            if not valid:
                return dict(number=0)
            k = max(valid,key=lambda key:sub[key][which][1])
            return dict(number=len(valid),best=k,interval=sub[k][which],
                        with_delay=sum(sub[j]["delay"]<=2 for j in valid),
                        measured=sum(sub[j][which][1]>=55 and sub[j][which][0]<=95 for j in valid))
        if not sub:
            return dict(settings=0)
        example = min(sub,key=lambda k:sub[k]["count55"])
        return dict(settings=len(sub),best=example,case=sub[example],
                minimum={k:min(y[k] for y in sub.values())
                         for k in ("count55","count75","centre","contrast","integrated")},
                max_change=max(y["count55_change"] for y in sub.values()),
                max_anchor_change=max(abs(y["primary"][1]-y["low"][1])
                    if y["primary"] and y["low"] else 0. for y in sub.values()),
                disagree=sum(bool(y["primary"])!=bool(y["low"]) for y in sub.values()),
                windows={k:window(k) for k in ("single","primary","all")})
    full = summarize(trials)
    assert abs(full["minimum"]["count55"]-old["resolved"]["range90"]["count"][0])<1.e-10
    assert abs(full["minimum"]["contrast"]-old["resolved"]["range90"]["contrast"][0])<1.e-10
    evidence("summary",dict(original=sha(c.HERE/"packet_results.json"),inputs=ids,tests=tests,
        sources={q:sha(c.HERE/q) for q in ("test_packet.py","packet_check.py","packet.py")},
        previous=rows["tests"],full=full,
        by_spacing={str(d):summarize({k:y for k,y in trials.items() if int(k.split("_")[2])==d})
                    for d in (300,1000,3000)},
        rounded=summarize({k:y for k,y in trials.items() if abs(y["gap"]-.54)<=.005}),
        nominal=summarize({k:y for k,y in trials.items() if k.startswith("nominal_")})))
    verdict("diagnostic" if not full["disagree"] else "gap")


if __name__=="__main__":
    main()
