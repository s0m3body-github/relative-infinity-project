"""Distinguish a failed strict archive comparison from the wave forecast."""
import json
from pathlib import Path
import sys
from rip_queue.data import sha
from ..reflector.batch import run
from . import replay, wave

HERE = Path(__file__).parent
FILES = replay.FILES + [HERE/name for name in ("replay.py","initial-replay.json","wave.py")]
CASES = ("main-plus","main-minus","disabled-plus","disabled-minus","spin-minus",
         "wait-plus","wait-minus","low-plus","high-minus","g64-plus","g64-minus")
PARTS = ("audit",*CASES)


def audit():
    prior = replay.read("initial-replay")
    if prior["failure"]["part"]!="wave_main-plus" or "changes/fraction differs" not in prior["failure"]["log"]:
        raise ValueError("retain the cross-platform replay failure")
    rows = {}
    seen = set()
    for entry in prior["packets"]:
        data = entry["reading"]["data"]
        part = data["parameters"]["part"]
        if part in rows or data["row"]["flags"]:
            raise ValueError("replay "+part)
        rows[part] = data["row"]
        for path,digest in data["sources"].items():
            if (path,digest) not in seen and sha(path)!=digest:
                raise ValueError(path)
            seen.add((path,digest))
    if rows.keys()!=set(replay.PARTS)-{prior["failure"]["part"]}:
        raise ValueError("missing replay data")
    replay.same(replay.audit(),rows["audit"],"audit")
    return dict(reused=sorted(rows.keys()),matched=sum(r.get("matches",False) for r in rows.values()),
                tests=rows["tests"],source_files=len(rows["audit"]["sources"]),
                proper={k:rows["proper-"+k] for k in ("plus","minus")},
                retained=prior["failure"],flags=[])


def evaluate(part):
    if part=="audit":
        return audit()
    baseline = replay.read("observer-wave")["results"][part]
    current = wave.evaluate(part)
    # Retain exactly the original replay test, even when it fails.
    strict = None
    try:
        replay.same(json.loads(json.dumps(current,allow_nan=False)),baseline,part)
    except ValueError as exc:
        strict = str(exc)
    v,line = wave.PARTS[part]
    third = wave.solve(v,line,1.e-12,.125)
    gap = {}
    for key,trial in (("current",current["fine"]),("tighter",third)):
        ref = baseline["fine"]
        gap[key] = dict(fraction=trial["fraction"]-ref["fraction"],
                        C=max(abs(trial["states"][n]["C"]-ref["states"][n]["C"]) for n in ref["states"]),
                        position=trial["states"]["end"]["x"]-ref["states"]["end"]["x"],
                        proper=trial["states"]["end"]["proper"]-ref["states"]["end"]["proper"])
    flags = list(current["flags"])
    # The forecast uses 1e-5 for fractions, normalized C and balances.
    for key,d in gap.items():
        if max(abs(d["fraction"]),d["C"])>=1.e-5:
            flags.append(key)
    if max(third["errors"].values())>=1.e-5:
        flags.append("balance")
    return dict(strict_difference=strict,delta=gap,fraction=third["fraction"],
                refined=third,original_step_error=baseline["changes"]["fraction"],
                repeated_step_error=current["changes"]["fraction"],flags=flags)


def review(rows):
    flags = []
    for case in ("main","wait"):
        if rows[case+"-plus"]["fraction"]<=.8 or rows[case+"-minus"]["fraction"]>=.1:
            flags.append(case)
    if abs(rows["disabled-plus"]["fraction"]-rows["disabled-minus"]["fraction"])>=1.e-8:
        flags.append("isolation")
    return dict(max_changes={key:max(abs(d[key]) for name in CASES for d in rows[name]["delta"].values())
                              for key in ("fraction","C","position","proper")},
                strict_differences={p:rows[p]["strict_difference"] for p in CASES if rows[p]["strict_difference"]},
                prior_strict_failure=rows["audit"]["retained"]["id"],flags=flags)


if __name__=="__main__":
    if sys.argv[1:2]==["--queue"]:
        del sys.argv[1]
        run("observer-verify",PARTS,FILES,evaluate,review)
    else:
        for name in sys.argv[1:] or ("audit","main-plus","main-minus"):
            if name not in PARTS:
                raise SystemExit("unknown case "+name)
            row = evaluate(name)
            print(name,json.dumps(row,indent=2))
            if row["flags"]:
                raise SystemExit("inspect physical comparisons")
