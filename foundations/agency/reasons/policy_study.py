"""All price combinations held back until the program and empirical bank freeze."""
from collections import Counter
from statistics import mean
from .batch import submit, tests
from .policy import evaluate as trial

SIZES = (64,1024,8192)
REPEATS = 24
PARTS = [f"k{i}" for i in range(len(SIZES)*REPEATS)]


def evaluate(k):
    if k == "tests":
        return tests(__package__+".test_policy")
    i = int(k[1:])
    return trial(SIZES[i//REPEATS], 80000+i)


def group(samples):
    trials = [c for r in samples for c in r["contracts"]]
    all_policies = [p for r in samples for p in r["policies"]]
    fixed = [p for p in all_policies if p["mode"] == "fixed" and p["h"] == 3]
    counts = dict(cases=len(trials), correct=sum(x["correct"] for x in trials),
                  ties=sum(x["tie"] for x in trials),
                  best=sum(x["regret"] < 1e-12 for x in trials),
                  max_regret=max(x["regret"] for x in trials),
                  mean_regret=mean(x["regret"] for x in trials),
                  learned=Counter(r["code"] for r in samples),
                  inversion=sum(p["flip"] == [1,1] for p in fixed),
                  live=mean(p["paid"] for p in fixed),
                  donor=mean(p["donor"] for p in fixed),
                  forget=mean(p["forget"] for p in fixed),
                  skip=mean(p["never"] for p in fixed))
    for mode in ("fixed","adaptive"):
        cols = [[c for c in r["contracts"] if c["mode"] == mode and c["cost"] == 1]
                for r in samples]
        counts[mode] = [sum(x["buy"] for x in col) for col in zip(*cols)]
        counts[mode+"_schedule"] = sum(all(c["correct"] for c in col) for col in cols)
        counts[mode+"_exact"] = sum(all(p["paid"] == p["optimal_paid"] and p["never"] == p["base"]
                                         for p in r["policies"] if p["mode"] == mode)
                                     for r in samples)
    return counts


def review(rows):
    groups = {str(n):group([rows[k] for k in PARTS if rows[k]["n"] == n]) for n in SIZES}
    flags = [k for k,r in rows.items() if r["flags"]]
    large = groups[str(SIZES[-1])]
    if not (large["fixed"][1] < REPEATS/2 < large["fixed"][2]
            and large["adaptive_schedule"] > REPEATS/2):
        flags.append("forecast")
    return dict(flags=flags, tests=rows["tests"]["tests"], groups=groups)


if __name__ == "__main__":
    submit("agency-contracts", PARTS,
           ["policy.py","test_policy.py","price.py","../deliberation/learner.py"],
           evaluate, review)
