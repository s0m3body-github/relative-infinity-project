"""Replay and reduce exactly the submitted grid. Preserve the issued code and flags."""
from pathlib import Path
import hashlib
import json
from . import reader_replay_issued as issued
from .reader_replay_issued import prepare, initial, integrate, PARTS
from ..reflector.batch import run

HERE = Path(__file__).parent
FILES = [*issued.FILES,HERE/"reader_replay_issued.py"]


def load_packets():
    rows = {}
    evidence = json.loads((HERE/"reuse-replay-packets.json").read_bytes())
    for item in evidence["packets"]:
        record = item["record"]
        data = record["data"]
        raw = (json.dumps(data,allow_nan=False,separators=(",",":"))+"\n").encode()
        if hashlib.sha256(raw).hexdigest()!=record["sha256"]:
            raise ValueError("reading bytes "+item["id"])
        for name,value in data["sources"].items():
            f = Path(name)
            if f.name=="reader_replay.py":
                f = HERE/"reader_replay_issued.py"
            if hashlib.sha256(f.read_bytes()).hexdigest()!=value:
                raise ValueError(name)
        part = data["parameters"]["part"]
        if part in rows:
            raise ValueError("duplicate "+part)
        rows[part] = data["row"]
    return rows


def balance(z,received):
    def norm(a):
        return a[0]**2+a[1]**2
    return (sum(norm(z[k]) for k in ("source","remaining","exported","collected"))
            -norm(z["start"])-norm(received))


def account(row):
    """No trajectory changes. Account from the recorded incoming amplitude."""
    result = dict(ideal=0.,balance=0.,arrival=0.,flags=[])
    if "tests" in row:
        result["flags"] = row["flags"]
        return result
    for solver in ("split","ode"):
        trial = row[solver]
        for j,z in enumerate(trial["reads"]):
            if "relay" in trial:
                received = trial["relay"][j]["received"]
                wanted = trial["relay"][j-1]["stored"] if j else [row["prep"]["feed"][0],0.]
                diff = max(abs(a-b) for a,b in zip(wanted,received))
                result["arrival"] = max(result["arrival"],diff)
            else:
                received = [row["prep"]["feed"][j],0.]
            result["ideal"] = max(result["ideal"],abs(z["action_residual"]))
            result["balance"] = max(result["balance"],abs(balance(z,received)))
    result["flags"] = [s for s in row["flags"] if s!="channel balance"]
    if result["balance"]>=1.e-7 or result["arrival"]>=1.e-5:
        result["flags"].append("actual balance or handoff")
    return result


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("wrong replay grid")
    checks = {p:account(r) for p,r in rows.items()}
    active = {p:[j for j,z in enumerate(r["split"]["reads"],1) if z["target"]>.16]
              for p,r in rows.items() if p!="tests"}
    expected = {"loop-0":list(range(1,13)),"loop-18":list(range(1,13)),
                "equal-0":[1,2],"equal-1":[1,2],"cut-0":[1]}
    flags = [p for p,r in checks.items() if r["flags"] or active.get(p,[])!=expected.get(p,[])]
    maxima = {k:max(r[k] for r in checks.values()) for k in ("ideal","balance","arrival")}
    return dict(**maxima,launches=active,channels=checks,
                original={p:r["flags"] for p,r in rows.items() if r["flags"]},flags=flags)


def evaluate(part):
    z = issued.evaluate(part)
    z["issued_flags"] = z["flags"]
    z["account"] = account(z)
    z["flags"] = z["account"]["flags"]
    return z


if __name__=="__main__":
    run("observer-reader-replay",PARTS,FILES,evaluate,review)
