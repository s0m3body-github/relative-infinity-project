"""Prespecified screening and transfer checks. Each parent has its own pin."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict

PINS = {
    "carry": ("b8bf38eca11447df9fd5e82d9ba5e096", "415ca9d4162d6d79899235e0e99fbbe4957424ea"),
    "units": ("1316c0e7d790490280cf45025f42ac3a", "0956d7fca5b9272e6140964b0267d657085e1d40"),
    "stagger": ("aee34b4baba84571bbdb1d1c9406995e", "87037baf8f49f4a36be1efd76c070af61878ad1b"),
    "halves": ("2e934446955944e0a88fa8542ec5c3ab", "d183d85cd6dbcc28291893b69baec0460cf06a4b"),
    "walk": ("c85c2739120245319d24e2530c9adfa5", "6e17247117dbfb5c15bfebaa0f0ae92808805c2f"),
    "clockfall": ("67980a13f3b943768e3984c09653285c", "7b66953f28c1199218ade3473ba762abf0772196"),
    "turn": ("8fa082489fc047f0b13a2a0da2c357d6", "0afa3b03fef25d5ba192278970b346abc716eba1"),
    "frames": ("3daf19b9d8334bab91d828d096c68ed5", "4212d8733535d459c413438e7989a23903f9aca5"),
    "constituents": ("4c052e39f00d4ad0a3fa72c073532cc9", "1d3a1fbcb09cdbf9259f7e08cd0ee5637bf85004"),
}
ERRORS = ("visible_error","signal_error","abs_flux","visible_broken","power_bias","coherent_bias")
EXTERNAL = {"one-mark","two-marks","given4"}


def field(data):
    rows = data["rows"]
    groups = {"train":[],"offset":[],"fine":[]}
    for key in sorted(rows):
        n,_,d = key.split("/")
        groups["fine" if int(n)>=256 else "offset" if int(d)==8 else "train"].append(key)
    table = {}
    for i,bits in enumerate(data["bits"]):
        def profile(keys,j):
            def values(name,moment="mean"):
                return np.array([rows[key][name][moment][j][i] for key in keys])
            bad = bool(values("wraps").max() or values("rewind").max() or
                       values("activity").min()<=0)
            z = values("visible_error")
            where = np.unravel_index(z.argmax(),z.shape)
            mean = values("visible_error_delta")
            se = values("visible_error_delta","se")
            worst = {k:float(abs(values(k)).max()) for k in ERRORS+(
                "swap","boost","aperture_shift","square_shift","relabel") if k in rows[keys[0]]}
            return dict(rejected=bad,worst=worst,rms=float(np.sqrt(z.max())),
                        location=[keys[where[0]],int(where[1])],
                        paired_at_peak=[float(mean[where]),float(se[where])],
                        smaller=int((mean<0).sum()),larger=int((mean>0).sum()),
                        inactive_groups=int((values("activity")==0).sum()),
                        max_mean_wraps=float(values("wraps").max()))
        reports = [{name:profile(keys,j) for name,keys in groups.items()}
                    for j in range(len(data["rules"]))]
        eligible = [j for j,(rule,_) in enumerate(data["rules"]) if j>=2 and
                    rule not in EXTERNAL and not reports[j]["train"]["rejected"]]
        pick = min(eligible,key=lambda j:reports[j]["train"]["rms"],default=None)
        better = pick is not None and all(not reports[pick][g]["rejected"] and
                reports[pick][g]["rms"]<reports[2][g]["rms"] for g in ("offset","fine"))
        table[str(bits)] = dict(pick=pick,improved_both=better,all_rules=reports)
    return table


def summarize(name,data):
    if name=="walk":
        rows = {}
        center = next(r for r in data["observations"] if r["panel"]=="4B" and int(r["site"])==0)
        for tag,result in data["rows"].items():
            panel = result["panels"]["4B"]
            z = np.array(panel["residual"][6])/float(center["se"])
            rows[tag] = dict(data["summary"][tag],return_z=z.tolist(),
                             mc_se=panel["mc_se"][6],
                             min_probability=np.min([r["minimum"] for r in result["panels"].values()],axis=0).tolist())
        return dict(rules=data["rules"],rows=rows,center=center)
    if name=="clockfall":
        out = {}
        for tag,row in data["rows"].items():
            m,d,law,bits,n = tag.split("/")
            key = "/".join([law,bits,n])
            acc = out.setdefault(key,{})
            for k in ("lift","motion","first","fall","norm","asymmetry","drift"):
                acc[k] = np.maximum(acc.get(k,0.),row[k]["error"]).tolist()
            for k in ("wraps","invalid"):
                acc[k] = np.maximum(acc.get(k,0.),row[k]["maximum"]).tolist()
            acc["slow_reference_error"] = max(acc.get("slow_reference_error",0.),
                                               abs(row["motion"]["mean"][0]-row["slow"]))
        return dict(rules=data["rules"],worst=out)
    if name=="constituents":
        return data["summary"]
    if name=="carry":
        row = data["rows"]["512/free/5"]
        if max(row["activity"]["mean"][5][0])!=0:
            raise ValueError("missing inactive control")
    return dict(rules=data["rules"],scores=field(data))


def review():
    root = Path("/parents")
    if {p.stem for p in root.glob("*.json")} != {key for key,rev in PINS.values()}:
        raise ValueError("unexpected set of parents")
    results, hashes = {}, {}
    for name,(key,rev) in PINS.items():
        path = root/(key+".json")
        d = json.loads(path.read_bytes())
        r = d["run"]
        if (r["id"]!=key or r["revision"]!=rev or r["recipe"]!="capacity-"+name+"-score"
                or r["status"]!="completed" or not verified_steps(r,d["receipts"])):
            raise ValueError("invalid study evaluation")
        data = d["files"]["readings.json"]["data"]
        expected = {"walk":360,"clockfall":405,"constituents":200}.get(name,384)
        if len(data["inputs"])!=expected:
            raise ValueError("incomplete evaluation")
        hashes[key] = sha(path)
        results[name] = summarize(name,data)
    return dict(studies=results,inputs=hashes)


if __name__ == "__main__":
    from . import test_compare
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_compare)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise ValueError("holdout check")
    if sys.argv[1:] == ["test"]:
        evidence("screen",dict(verified=True))
        verdict("pass")
    else:
        evidence("review",review())
        verdict("diagnostic")
