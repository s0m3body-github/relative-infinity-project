"""Test the first mechanical rotation before the retarded field has begun to travel."""
import json
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from .. import combined, release
from .comparison import read, TOL

HERE = Path(__file__).parent


def evaluate():
    study = read("local_results.json")
    samples = json.loads((HERE/"first_readings.json").read_bytes())
    expected = {key for key in study["rows"] if key.endswith("-still")}
    seen, flags, rows = set(), [], {}
    for packet in samples:
        key, job = packet["part"], packet["job"]
        if job in seen or packet["sha256"] != study["inputs"][job]:
            raise ValueError(f"unverified receipt {job}")
        seen.add(job)
        expected.remove(key)
        row = study["rows"][key]
        n,_,_,_,normal,step,_ = key.split("-")
        dt = 1/(int(n)*combined.TIMES[step])
        # q=(1,0) in the tilted basis. Invert the two by two matrix analytically.
        (a,b),(c,d) = row["inertia"]
        prediction = dt*release.MASSES[0]*release.OMEGA*c/(a*d-b*c)
        error = abs(prediction-packet["first"])
        if error>TOL:
            flags.append(key)
        rows[key] = dict(prediction=prediction,first=packet["first"],error=error,
                         signed_peak=row["signed_peak"],last=row["last"],normal=normal)
    if expected:
        raise ValueError("missing releases")
    def describe(data):
        active = [r for r in data if abs(r["first"])>TOL]
        return dict(count=len(data),maximum_error=max(r["error"] for r in data),
                    above_tolerance=len(active),maximum_first=max(abs(r["first"]) for r in data),
                    opposite_peak=sum(r["first"]*r["signed_peak"]<0 for r in active))
    return dict(sources={k:sha(HERE/k) for k in ("first.py","first_readings.json","local_results.json",
                                                "comparison.py")},
                tolerance=TOL,flags=flags,all=describe(list(rows.values())),
                by_normal={n:describe([r for r in rows.values() if r["normal"]==n])
                           for n in ("axis","face","body","skew")},rows=rows)


if __name__=="__main__":
    result = evaluate()
    evidence("summary",result)
    verdict("gap" if result["flags"] else "diagnostic")
