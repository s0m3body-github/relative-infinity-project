"""Test if the short-wait tag exceeds the sampled range of untagged phase errors."""
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import store, environment


def score():
    data, hashes = parents(("contact-predict","contact-predict-phase","contact-return-fine",
                            "contact-return-fast","contact-return-scan"))
    cells = {}
    for p, files in data:
        row = files["return.json"]
        key = (p["drive"],p["level"],p["pause"])
        ms,wait,cfg,cycles,depths = environment.inputs(*key)
        if (row["cfg"]!=cfg or row["cycles"]!=cycles or row["angle"]!=store.THETA
                or abs(row["store_energy"]-store.STORE_E)>1.e-9 or row["depths"]!=list(depths)
                or any(row[k]!=v for k,v in p.items()) or abs(row["elapsed"]-cycles*(ms+wait))>1.e-7):
            raise ValueError("unmatched control")
        cells.setdefault(key,{})[p["arm"]] = row
    optical = cells.pop(("5","nominal","observed"))
    if set(optical)!=set(store.PHASES)|{"store","bare"}:
        raise ValueError("incomplete phase average")
    five = environment.reduce_one("5","observed",optical)
    if set(cells)!={("2.5",l,w) for l in ("coarse","short","fine") for w in ("0.1","0.25")}:
        raise ValueError("wrong waits")
    waits = {}
    for (d,l,w),g in cells.items():
        required = {"flip","store"}
        if (l,w)!=("fine","0.25"):
            required.update(store.PHASES[::2])
        if set(g)!=required:
            raise ValueError("missing matched arm")
        out = {}
        for m in store.METHODS:
            tag = g["flip"][m]["image"]-g["store"][m]["image"]
            q = dict(tag=tag,return_change=g["flip"][m]["first_return"]-g["store"][m]["first_return"])
            signals = [v[m]["image"] for k,v in g.items() if k.startswith("noise")]
            if signals:
                span = max(signals)-min(signals)
                q.update(phase_span=span,margin=abs(tag)-span)
            out[m] = q
        waits.setdefault(l,{})[w] = out
    return dict(five=five,waits=waits,inputs=hashes)


if __name__=="__main__":
    evidence("checks",score())
    verdict("diagnostic")
