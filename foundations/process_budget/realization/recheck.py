"""Validate published integer witnesses directly. Does not call the optimization routines."""
from itertools import product
import json
from . import certificate as c, counting, transfer as t


def get(name):
    return json.loads((c.HERE/(name+".json")).read_text())


def require_keys(obj,keys):
    if set(obj)!=set(keys):
        raise ValueError("Missing or unexpected record")


def count_pair(tag,r,a,x):
    if x["sides"]!=r or x["angle"]!=a:
        raise ValueError("Analyzer mismatch")
    y = c.load(tag) if tag!="90" else t.tables("fine")[tag]
    n = x["n"]
    hi = counting.primal(y,r,a,n,x["kernel"])
    lo = counting.separate(y,r,a,n-1,x["dual"])
    if abs(x["upper_error"]-hi)>1e-12 or abs(x["excluded_error"]-lo)>1e-12:
        raise ArithmeticError("Incorrect reported errors")
    return n


def verify():
    first = get("measurements")["results"]
    later = get("transfer")["results"]
    counts,old,universal = {},{},{}
    for r,n in ((1,16),(2,33)):
        for tag in ("40","40b"):
            result = c.assess(c.load(tag),r,n)
            if not (result["robust"] and result["labels"]==3 and result["passive_excluded"]):
                raise ArithmeticError("Missing original certificate")
            old[tag+"-"+str(r)] = [n,result["buffer"]]
        for kind in ("fine","band"):
            name = f"{kind}-{r}"
            record = later[name]
            if record["unit"]!=t.UNIT or record["sides"]!=r or record["which"]!=kind:
                raise ValueError("Wrong witness ID or scale")
            proof = t.validate(kind,r,record["raw"])
            require_keys(record["records"],proof["records"])
            if proof["flags"] or not all(z["robust"] for z in proof["records"].values()):
                raise ArithmeticError(name+" failed")
            universal[name] = [n, min(z["buffer"] for z in proof["records"].values())]
        for tag,a in product(("40","40b","90"),(0,-2)):
            row = (later[f"refit-{r}-{-a}"] if tag=="90" else first[f"count-{tag}-{r}-{-a}"])
            counts[f"{tag}/{r}/{a}"] = count_pair(tag,r,a,row)
    return dict(original=old,grid=universal,analyzers=counts,flags=[])


if __name__=="__main__":
    print(json.dumps(verify(),indent=2))
