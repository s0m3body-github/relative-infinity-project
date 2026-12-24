"""Check the frozen registered simulator without substituting a new optical fit."""
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict

if __name__=="__main__":
    packets,ids=parents(("simulator-tests","measurement-replay","parity-register"))
    rows={tuple(sorted(p.items())):v for p,v in packets}
    if len(rows)!=5:
        raise ValueError("two preparations and one discovery run required")
    tests=rows[()]["simulator-tests.json"]
    if not tests["tests"] or any(tests[k] for k in ("failures","errors","unexpected_successes")):
        raise ValueError("regression failure")
    out={}
    for prep in ("ideal","stage-survival"):
        raw=rows[(("case","all"),("preparation",prep))]["measurements.json"]
        audit=rows[(("preparation",prep),)]["parity.json"]
        if audit["cases"]!=raw["cases"] or len(raw["readings"])!=raw["cases"]:
            raise ValueError("incomplete register")
        target,=[z for z in raw["readings"] if z["case"]=="j0651-quarter-stellar-clock"]
        out[prep]=dict(parity=audit,counts=raw["scores"],observations=raw["observations"],original=target)
    evidence("summary",dict(inputs=ids,tests=tests,results=out))
    verdict("diagnostic")
