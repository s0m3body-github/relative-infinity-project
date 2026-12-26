"""Refine only the affected bandwidths and account for the field energy of each source."""
from math import pi
import json
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import smooth as s
from .smooth_study import FILES as EARLIER, HERE

FILES = [*EARLIER, *(HERE/f for f in ("smooth_study.py", "smooth.json", "tail.md",
                                      "tail-push.json", "test_tail.py"))]
PARTS = ["tests", "control"]+[f"{kind}-{held}-{tau}-{cut}" for kind in ("local", "internal")
        for held in (0, 1) for tau in s.a.RISES for cut in ((64, 128, 256) if tau == 2 else (64,))]


def allowance(mode, tau, cutoff):
    z = (pi/(tau*cutoff))**2
    if mode == "cosine":
        return pi/(s.A*tau**2*s.T*cutoff**4*(1-z))
    return 512*pi**3/(7*s.A*tau**5*s.T*cutoff**7*(1-4*z)*(1-16*z))


def evaluate(part):
    if part in ("control", "tests"):
        return tests(__package__+(".test_tail" if part == "tests" else ".test_smooth"))
    kind, held, tau, cutoff = part.split("-")
    held, tau, cutoff = int(held), int(tau), int(cutoff)
    row = s.trial(kind, held, tau, cutoff)
    source = json.loads((HERE/"arrivals.json").read_bytes())["results"][row["source"]]
    _, m, q, mu, u = s.a.odd.model(kind, 3, "base", "fine")
    weights = s.a.GAIN*7*(q[held]@u)**2
    for name, arm in row["arms"].items():
        work = weights*np.array(arm["excess"])
        massless, massive = sum(work[mu == 0]), sum(work[mu > 0])
        amplitude = np.sum(abs(np.array(source["coefficients"])[:, mu > 0]), axis=1)
        arm.update(massless=massless, massive=massive, total=massless+massive,
                   weights=amplitude.tolist(), tail=max(amplitude)*allowance(name, tau, cutoff))
        if abs(massless-s.a.GAIN*m[held]**2*arm["excess"][int(np.argmin(mu))]) > 1e-11:
            row["flags"].append("common-residue")
    err = abs(row["arms"]["cosine"]["total"]-source["support"]["excess"])
    row["energy_error"] = err
    if err > 1e-10:
        row["flags"].append("work")
    return row


def review(rows):
    old = json.loads((HERE/"smooth.json").read_bytes())["results"]
    flags, comparison, energy = [], {}, []
    for tau in s.a.RISES:
        high, low = (256, 128) if tau == 2 else (64, 32)
        keys = [k for k in PARTS if k.endswith(f"-{tau}-{high}")]
        output = {}
        for tag in s.MODES:
            arms = [rows[k]["arms"][tag] for k in keys]
            pairs = [p for a in arms for p in a["pairs"]]
            samples = [x for p in pairs for x in p["series"]]
            residual, changed, max_ratio = 0., 0, 0.
            for k, arm in zip(keys, arms):
                label = k.rsplit("-", 1)[0]+"-"
                previous = (rows if tau == 2 else old)[label+str(low)]["arms"][tag]
                for j, p in enumerate(arm["pairs"]):
                    current = np.array(p["series"])
                    residual = max(residual, max(abs(current-previous["pairs"][j]["series"])))
                    for cut in (16, 32):
                        earlier = old[label+str(cut)]["arms"][tag]["pairs"][j]
                        max_ratio = max(max_ratio, earlier["check"]/(arm["weights"][j]*allowance(tag, tau, cut)+1e-8))
                        if cut == 32:
                            changed += int(np.sum((abs(current) >= .01) != (abs(np.array(earlier["series"])) >= .01)))
                if tag == "smooth":
                    a = rows[k]["arms"]["cosine"]
                    energy.append(dict(trial=k, massless=arm["massless"]-a["massless"],
                                       massive=arm["massive"]-a["massive"], total=arm["total"]-a["total"]))
                    if arm["massless"] <= a["massless"]:
                        flags.append("common")
            tail = max(a["tail"] for a in arms)
            if residual >= 1e-6 or tail >= 1e-6 or max_ratio > 1.:
                flags.append(f"{tag}-{tau}")
            worst = max(samples, key=abs)
            output[tag] = dict(signed=worst, samples=len(samples), misses=sum(abs(x) >= .01 for x in samples),
                    changed=changed, residual=residual, tail=tail, old_check_fraction=max_ratio,
                    direct=max(p["check"] for p in pairs), bit=max(p["detector"]["error"] for p in pairs),
                    bound=max(p["envelope"] for p in pairs),
                    total_bound=max(p["envelope"]+abs(p["target"]-1) for p in pairs))
        comparison[tau] = output
    return dict(comparison=comparison, energy=energy,
                work=max(row.get("energy_error", 0.) for row in rows.values()), flags=flags)


if __name__ == "__main__":
    run("scale-tail", PARTS, FILES, evaluate, review)
