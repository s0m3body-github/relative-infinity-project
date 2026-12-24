"""Remove both sensitive paths and refit the same 950 conditions without offsets."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import finite_sector as sect, finite_paths as paths
from .data import save, sha
from .g_return import jsonable

fr = sect.fr
ROOT = fr.ROOT
tj = fr.tj
fj = fr.tx.fj
pref = paths.pref


def fit():
    data, cat, ranges, docs = fj.inputs([*tj.KEYS, "spin-alt"])
    out = dict(code=sha(__file__), docs=docs, omitted=[3, 11], tests={})
    for family, name in (("all", "williams"), ("all", "merged"), ("finite", "merged")):
        sel = fj.subset(ranges, family)
        sel = sel[~np.isin(sel, out["omitted"])]
        use = fj.extract({k: v for k, v in data.items() if k != "spin-alt"}, sel)
        labels, a, b = tj.system(use)
        pref.replace(labels, a, use, name)
        trial = pref.optimize(labels, a, b)
        if "mix" not in trial:
            raise ArithmeticError("No interior trial")
        trial["mix"] = [(int(sel[i]), w) for i, w in trial["mix"]]
        result = fr.tx.evaluate(data, trial, cat)
        if sum(result["passed"].values()) != 950:
            raise ArithmeticError("Incomplete transfer")
        if name == "williams" and any(
            result["scores"][k]["original"] != 64 for k in [*tj.scan.NAMES, *tj.FOLDS]
        ):
            raise ArithmeticError("Lost Williams original")
        tag = family + "/" + name + "/both"
        out["tests"][tag] = result
        print(tag, result["level"], len(result["mix"]), result["passed"], flush=True)
        del a, use
    return out


def study():
    folder = ROOT / "without"
    folder.mkdir(exist_ok=True)
    for k in ("brain", "brain-d1", "brain-d2", "beam"):
        dest = folder / k
        if not dest.exists():
            dest.symlink_to("../" + k, target_is_directory=True)
        if dest.resolve() != (ROOT / k).resolve():
            raise ValueError("Mismatched off-center inputs")
    t = fit()
    save(folder / "transfer.json", jsonable(t))
    fr.study(folder)
    late = ROOT / "late"
    m = sect.ds.sw.Model(sect.st.h.LIVE)
    cat = fr.catalog()
    idx = sorted({i for c in t["tests"].values() for i, w in c["mix"]})
    extra = json.loads((ROOT / "sector.json").read_bytes())["late"]
    out = dict(input=sha(folder / "transfer.json"), tests={})
    for n, k, e, host in [
        (34, "base", 54.406, "brain-d1"),
        (36, "p2", 54.3943, "brain"),
    ]:
        key = f"{n}-{k}-{e}"
        report = late / host / (key + ".json")
        if sha(report) != extra[key]["source"] or json.loads(report.read_bytes())[
            "inputs"
        ] != [sha(f) for f in fr.cr.q.paths(late / "beam", n, k, e)]:
            raise ValueError("Changed inputs")
        d = sect.detector(m, late / "beam", n, k, e)
        y = {i: d.counts(*fr.scatter(d.packets, cat[i])) for i in idx}
        for name, c in t["tests"].items():
            r = sect.st.h.read(sum(w * y[i] for i, w in c["mix"]))
            out["tests"].setdefault(name, {})[key] = r
            print(name, key, r["original"], r["merged"], flush=True)
    save(folder / "late.json", jsonable(out))


if __name__ == "__main__":
    study()
