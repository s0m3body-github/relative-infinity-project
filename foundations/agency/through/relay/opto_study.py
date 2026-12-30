"""Every matching probe, equal weights within session and within mouse."""
from pathlib import Path

from rip_queue.science import dataset
from .batch import submit, tests
from .opto import PANEL, pooled, probe_result, read_session, summarize

PARTS = list(map(str, range(len(PANEL))))


def evaluate(part):
    if part == "tests":
        return tests(__package__ + ".test_opto")
    entry = PANEL[int(part)]
    session = entry["session"]
    group, = (g for g in ("CT", "TH") if "opto"+g.lower() in session.lower())
    data = read_session(dataset("agency-rebound"), entry)
    probes = {p+"/"+s: probe_result(arms) for (p, s), arms in data.items()}
    return dict(animal=entry["animal"], group=group, session=session, probes=probes,
                scores=pooled(list(probes.values())), flags=[])


def review(rows):
    sessions = [rows[k] for k in PARTS]
    probes = [p for s in sessions for p in s["probes"].values()]
    result = {g: summarize(sessions, g) for g in ("CT", "TH")}
    all_trials = sorted({tuple(t) for p in probes for t in p.get("trials", [])})
    return dict(flags=[], tests=rows["tests"]["tests"], sessions=len(sessions),
                probes=len(probes), trial_coverage=all_trials,
                missing=[(s["session"], p) for s in sessions for p, r in s["probes"].items()
                         if None in r.get("scores", {}).get("primary", [None])],
                mixed=[s["session"] for s in sessions
                       if len({p["settings"][0] for p in s["probes"].values() if "settings" in p}) > 1],
                groups={g: [sum(r.get("groups", {}).get(g, 0) > 0 for r in probes),
                            sum(r.get("groups", {}).get(g, 0) for r in probes)]
                        for g in ("all", "MO", "TH")},
                comparison=result)


if __name__ == "__main__":
    submit("opto", PARTS, ["opto-plan.md", "prepare.py", "sessions.json",
                           "opto.py", "test_opto.py",
                           Path("rip_queue/datasets/agency-rebound.sha256").resolve()],
           evaluate, review)
