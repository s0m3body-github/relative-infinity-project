"""Higher corrections of a matched clock path and the two derivative-normalized pulse histories."""
import json
from functools import lru_cache
from rip_queue.data import sha
from . import scheduled, clock_digits as d

D = d.D
NOVEL = ("0.06","0.03","0.015","0.0075","0.00375")
OLD = scheduled.AREA/"clock_digits_results.json"
PULSES = scheduled.AREA/"memory_limit_results.json"


@lru_cache(None)
def first():
    return json.loads(OLD.read_bytes())


def trial(key):
    level,path,letter,num = key.split("_")
    precision,steps,order = ((78,88,168) if level=="low" else (92,104,196))
    with d.context(precision):
        r,t,q = map(D,first()["root_coefficients"][-1])
        k = D(num)
        correction = {"two":D(0),"four":q,"estimated":D(".00257")}[path]
        slope = r+t*k**2+correction*k**4
        value = d.shoot(d.angle(letter),k,k*slope,steps,order)
        return dict(value=str(value),slope=str(slope))


def collapse():
    old = json.loads(PULSES.read_bytes())
    if old["flags"]:
        raise ArithmeticError("unverified pulse data")
    out = {}
    for typ,series in old["series"].items():
        result = out[typ] = {}
        for duration,y in series.items():
            T = int(duration)
            z = result[duration] = {}
            for key in ("cut","mean","end"):
                v = y[key]
                z[key] = dict(leading=T*1.e6*v["phase"]/y["J"],next=T**3*1.e6*v["phase"]/y["J2"],
                    after_subtraction=v["coefficient"],normalized_step=T**3*1.e6*v["mesh"]/y["J2"])
    return out


def reduce(rows,flags):
    out = {}
    with d.context(70):
        for path in ("two","four","estimated"):
            panel = out[path] = {}
            prev = None
            for num in NOVEL:
                q = {}
                for level in ("low","high"):
                    a,b = [rows[f"{level}_{path}_{i}_{num}"] for i in ("A","C")]
                    if "value" in a and "value" in b:
                        q[level] = D(b["value"])-D(a["value"])
                if len(q)!=2:
                    prev = None
                    continue
                z = q["high"]
                change = abs(z-q["low"])
                ok = abs(z)>4*max(change,D("1e-35"))
                row = panel[num] = dict(value=str(z),change=str(change),resolved=ok,
                                     coefficient=str(z/D(num)**(10 if path=="four" else 8)))
                if prev and ok:
                    row["factor"] = str(prev/z)
                prev = z if ok else None
    return dict(panels=out,pulse=collapse())


if __name__=="__main__":
    scheduled.study("clock-order","clock_path_order",{"digits":sha(OLD),"pulse":sha(PULSES),
        "propagation":sha(scheduled.AREA/"clock_digits.py")},trial,reduce)
