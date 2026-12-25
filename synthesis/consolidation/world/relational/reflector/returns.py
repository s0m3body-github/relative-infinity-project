"""Clock records for one pulse between two freely recoiling oscillators."""
from functools import lru_cache
import json
from pathlib import Path
import os
import subprocess

from rip_queue.data import sha
from simulator import relational
from .batch import HERE, run, tests
from .circulation import propagate

SOURCE = HERE/"circulation.cpp"
ARCHIVE = HERE.parent/"exchange-results.json"
PREVIOUS = HERE/"mirror-field.json"
FILES = [SOURCE, ARCHIVE, PREVIOUS, HERE/"circulation.py", HERE/"initial.json",
         HERE/"test_return.py", HERE/"return-push.json",
         HERE/"return-protocol.md", HERE/"protocol.md", "simulator/relational.py"]
COUPLINGS = {"off":0., "narrow":.25, "unit":1., "four":4., "wide":16.}
CASES = {f"e{j}-{length}-{name}":(10**-j,length,g)
         for j in (2,4) for length in (128,512) for name,g in COUPLINGS.items()}


@lru_cache(maxsize=1)
def kernel():
    path = Path("build/reflector")/("propagate-"+sha(SOURCE)[:20])
    path.parent.mkdir(parents=True,exist_ok=True)
    if not path.exists():
        temp = path.with_suffix(f".{os.getpid()}.bin")
        subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off",str(SOURCE),"-o",str(temp)],
                       check=True)
        os.replace(temp,path)
    return path


def single(k, length, g, resolution, cpp=False):
    prior, = [v for v in json.loads(ARCHIVE.read_bytes())["results"].values()
              if v.get("mass")==1 and v.get("k")==k]
    names = ("right","left")
    controls = []
    windows = []
    for side,rate in enumerate((relational.RIGHT,relational.LEFT)):
        hits = prior["history"][side::2]
        times = [h[names[side]]/rate for h in hits]
        ends = [(a+b)/2 for a,b in zip(times,times[1:])]+[times[-1]+(times[-1]-times[-2])/2]
        windows.extend(x*length for x in ends)
        controls.append([dict(ideal_clock=t,ideal_energy=h["excess"]/2,window_end=e)
                         for h,t,e in zip(hits,times,ends,strict=True)])
    if cpp:
        inputs = " ".join(map(str,(length,k,g,1/resolution,*windows)))
        values = iter(map(float,subprocess.run([str(kernel())],input=inputs,text=True,
                                    stdout=subprocess.PIPE,check=True).stdout.split()))
    else:
        values = propagate(k,length,g,resolution,windows)
    seen = set()
    for _ in range(16):
        side,index = int(next(values)),int(next(values))
        seen.add((side,index))
        e,moment,radiated,escaped = [next(values) for _ in range(4)]
        h = controls[side][index]
        clock = moment/(e*length) if e>=1.e-8*k else None
        h.update(clock=clock,energy=e,signed_energy=e/h["ideal_energy"]-1,
                 cumulative_return=radiated,cumulative_escape=escaped)
    if len(seen)!=16:
        raise ArithmeticError("invalid contact readout")
    de,dp,margin,leak,remaining,right_eta,right_u,left_eta,left_u = values
    right,left = controls
    previous,ref = 0.,0.
    for i,(r,l) in enumerate(zip(right,left,strict=True)):
        interval = l["clock"]-previous if previous is not None and l["clock"] is not None else None
        ideal = l["ideal_clock"]-ref
        l.update(interval=interval,ideal_interval=ideal,
                 signed_interval=None if interval is None else interval/ideal-1)
        r["product_error"] = interval*r["energy"]/(2*k)-1 if interval and r["clock"] is not None else None
        if i<7:
            a,b = r["clock"],right[i+1]["clock"]
            ok = a is not None and b is not None and l["clock"] is not None
            l["product_error"] = l["energy"]*(b-a)/(2*k)-1 if ok else None
        previous,ref = l["clock"],l["ideal_clock"]
    isolated = None
    if k==.01 and g and length==512:
        label, = (name for name,c in COUPLINGS.items() if c==g)
        alone = json.loads(PREVIOUS.read_bytes())["results"]["free-16-line-"+label]["fine"]
        isolated = (right[0]["cumulative_return"]-alone["out_left"])/k
    return dict(k=k,L=length,g=g,resolution=resolution,right=right,left=left,
                balance=max(de,dp),energy_error=de,momentum_error=dp,causal_margin=margin,
                escaped_fraction=leak,in_flight_fraction=remaining,
                outward_rapidities=[right_eta,left_eta],retained=[right_u,left_u],
                isolated_delta=isolated)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_return")
    a,b = (single(*CASES[part],n) for n in (32,64))
    flags = []
    pairs = [(old,new) for name in ("left","right") for old,new in zip(a[name],b[name],strict=True)]
    diff_e = max(abs(x["energy"]-y["energy"])/b["k"] for x,y in pairs)
    diff_t = max(abs(x["clock"]-y["clock"]) for x,y in pairs if None not in (x["clock"],y["clock"]))
    if any((x["clock"] is None)!=(y["clock"] is None) for x,y in pairs):
        flags.append("missing on one mesh")
    if diff_t>=1.e-4 or diff_e>=1.e-5:
        flags.append("refinement")
    for run_result in (a,b):
        if not (run_result["balance"]<1.e-5 and run_result["causal_margin"]>0.):
            flags.append("conservation or causality")
        if b["g"]>=1 and abs(run_result["isolated_delta"] or 0.)>=1.e-4:
            flags.append("isolated contact")
    return dict(coarse=a,fine=b,clock_refinement=diff_t,energy_refinement=diff_e,flags=flags)


def review(rows):
    flags,trend = [],{}
    for key in CASES:
        z = rows[key]["fine"]
        intervals = [h["signed_interval"] for h in z["left"] if h["signed_interval"] is not None]
        products = [h["product_error"] for h in z["right"]+z["left"][:-1] if h["product_error"] is not None]
        trend[key] = dict(returns=sum(h["clock"] is not None for h in z["left"]),
            interval_max=max(map(abs,intervals),default=None),
            product_max=max(map(abs,products),default=None),product_count=len(products),
            eighth_interval=z["left"][-1]["signed_interval"],
            eighth_energy=z["left"][-1]["signed_energy"],escape=z["escaped_fraction"])
        if not z["g"] and trend[key]["returns"]:
            flags.append(key+" unforced return")
    for j in (2,4):
        far,near = [trend[f"e{j}-{L}-wide"] for L in (512,128)]
        if (far["returns"]!=8 or far["product_count"]!=15 or far["interval_max"]>=.02
                or far["product_max"]>=.1):
            flags.append(f"e{j} clock or energy test")
        if (None in (far["eighth_interval"],near["eighth_interval"])
                or abs(far["eighth_interval"])>=abs(near["eighth_interval"])):
            flags.append(f"e{j} length trend")
    for L in (128,512):
        if abs(trend[f"e2-{L}-wide"]["eighth_energy"])>=abs(trend[f"e2-{L}-unit"]["eighth_energy"]):
            flags.append(f"{L} coupling trend")
    maxima = {key:max(rows[p][key] for p in CASES) for key in ("clock_refinement","energy_refinement")}
    for key in ("energy_error","momentum_error","isolated_delta"):
        maxima[key] = max(abs(rows[p][mesh][key] or 0.) for p in CASES for mesh in ("coarse","fine"))
    cpp = {}
    for saved in json.loads((HERE/"initial.json").read_bytes()):
        record = saved["reading"]["data"]
        part = record["parameters"]["part"]
        pairs = [(old,new) for mesh in ("coarse","fine") for side in ("left","right")
                 for old,new in zip(record["row"][mesh][side],rows[part][mesh][side],strict=True)]
        cpp[part] = dict(energy=max(abs(x["energy"]-y["energy"]) for x,y in pairs),
                         clock=max(abs(x["clock"]-y["clock"]) for x,y in pairs
                                   if None not in (x["clock"],y["clock"])))
        if (any((x["clock"] is None)!=(y["clock"] is None) for x,y in pairs)
                or cpp[part]["clock"]>=1.e-4 or cpp[part]["energy"]>=1.e-7):
            flags.append(part+" implementation discrepancy")
    return dict(flags=flags,trend=trend,maxima=maxima,cpp=cpp)


if __name__=="__main__":
    run("mirror-returns", (*CASES,"tests"),FILES,evaluate,review)
