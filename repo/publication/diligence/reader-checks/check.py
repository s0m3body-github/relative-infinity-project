"""Reproduce the 20 December dossier directly from the published tables, vectors and simulated errors."""
from collections import Counter
import csv
from decimal import Decimal
import gzip
import io
import json
import math
from pathlib import Path
import sys

import numpy as np



def require(ok, message):
    if not ok:
        raise ValueError(message)


def groups(values):
    bins = {"zero": [], "positive_below_0.0001_pct": [], "at_least_0.0001_pct": [], "unavailable": []}
    for key, raw in values.items():
        if raw in ("", "—", "-", "–", "n/a"):
            bins["unavailable"].append(key)
            continue
        x = Decimal(raw.rstrip("%"))
        require(x.is_finite() and x >= 0, key)
        which = ("zero" if x == 0 else
                 "positive_below_0.0001_pct" if x < Decimal("0.0001") else "at_least_0.0001_pct")
        bins[which].append(key)
    counts = {k: len(v) for k, v in bins.items()}
    return dict(counts=counts, below_including_zero=counts["zero"]+counts["positive_below_0.0001_pct"],
                ids=bins)


def register(read):
    records = list(csv.DictReader(io.StringIO(read("simulator/measurement-results.csv").decode())))
    md = {}
    printed = {}
    for line in read("simulator/measurement-results.md").decode().splitlines():
        if not line.startswith("| " + chr(96)):
            continue
        key = line.split(chr(96))[1]
        _, gap, pair, _, _ = line.rsplit("|", 4)
        require(key not in md, key)
        md[key] = pair.replace("*", "").strip().upper()
        if md[key] == "PASS / PASS":
            printed[key] = gap.strip()
    # Some cells are upper bounds. Resolve them against the exact CSV only
    # after checking the printed inequality. Keep literal-only counts too.
    bounded = {k: v for k, v in printed.items() if v.startswith("<")}
    result = {"markdown_upper_bounds": bounded,
              "literal_numbers_only": groups({k: v for k, v in printed.items() if k not in bounded})}
    for prep in sorted({r["preparation"] for r in records}):
        rows = [r for r in records if r["preparation"] == prep]
        verdicts = {r["case"]: r["hajduch_verdict"]+" / "+r["reference_verdict"] for r in rows}
        require(len(verdicts) == len(rows) and verdicts.keys() == md.keys(), prep)
        if prep == "ideal":
            require(verdicts == md, "CSV and Markdown differ")
        both = {r["case"]: r for r in rows if verdicts[r["case"]] == "PASS / PASS"}
        diff = groups({k: r["model_difference_percent"] for k, r in both.items()})
        maximum_zero = [k for k, r in both.items() if r["maximum_absolute_model_difference"]
                        and Decimal(r["maximum_absolute_model_difference"]) == 0]
        if prep == "ideal":
            for key, bound in bounded.items():
                require(Decimal(both[key]["model_difference_percent"]) < Decimal(bound[1:-1]), key)
            resolved = {k: (both[k]["model_difference_percent"] if k in bounded else v)
                        for k, v in printed.items()}
            result["markdown"] = groups(resolved)
            result["rounded_disagreements"] = {
                category: sorted(set(ids) ^ set(result["markdown"]["ids"][category]))
                for category, ids in diff["ids"].items()}
        candidate = [r for r in rows if verdicts[r["case"]] == "PASS / GAP"]
        standard = [r for r in rows if verdicts[r["case"]] == "GAP / PASS"]
        result[prep] = dict(total=len(rows), verdicts=dict(Counter(verdicts.values())), both=diff,
                            matched_max_zero=maximum_zero,
                            candidate_only=[r["case"] for r in candidate],
                            hydrogen=[r["case"] for r in candidate if r["case"].startswith("hydrogen-")],
                            larger_candidate_rms=[r["case"] for r in candidate
                                if r["hajduch_rmse"] and r["reference_rmse"] and
                                Decimal(r["hajduch_rmse"]) > Decimal(r["reference_rmse"])],
                            reference_only=[r["case"] for r in standard],
                            reference_only_family=dict(Counter(r["reference_family"] for r in standard)),
                            exact_source_strings=len({r["source"] for r in rows}))
    return result


def followups(read):
    """Join original case outcomes, never overwrite a failed law with its successor."""
    public = list(csv.DictReader(io.StringIO(read("simulator/measurement-results.csv").decode())))
    result = {}
    for prep in ("ideal", "stage-survival"):
        history = json.loads(Path(__file__).with_name(prep+".json").read_text())
        require(history["preparation"] == prep and not history["protocols_to_review"], prep)
        rows = {r["case"]: r for r in public if r["preparation"] == prep}
        cases = {t["case"]: t for t in history["targets"] if t["scope"] == "case"}
        require(len(rows) == history["cases"], "case count")
        require({k for k, r in rows.items() if r["reference_verdict"] == "PASS"} == cases.keys(),
                "reference case set")
        links, other = [], {}
        for key, t in cases.items():
            require(t["reference"] is True and t["candidate"] ==
                    (rows[key]["hajduch_verdict"] == "PASS"), key)
            if t["candidate"]:
                require(t["status"] == "pass", key)
            elif t["status"] == "replayed":
                new = t["replay"]
                links.append({"original": key, "successor": new,
                              "candidate": rows[new]["hajduch_verdict"],
                              "reference": rows[new]["reference_verdict"]})
            else:
                other[key] = t["status"]
        statuses = Counter(t["status"] for t in cases.values())
        unresolved = Counter(t["scope"]+" / "+t["status"] for t in history["targets"]
                             if t["status"] in ("open", "unscored", "merged"))
        result[prep] = dict(by_case=dict(statuses), successors=links,
                            unique_successors=len({l["successor"] for l in links}),
                            unmatched=other, unresolved=dict(unresolved),
                            successor_whole_case_gaps=[l for l in links if l["candidate"] != "PASS"])
    return result


def s2(read):
    root = "gravity/orbits/s2_redshift/data/"
    scores = {}
    for case in ("primary", "correlated", "flagged"):
        saved = {}
        for law in ("gr", "exp", "harmonic", "omitted"):
            if case != "primary" and law == "omitted":
                continue
            key = law + "-" + case
            item = json.loads(read(root + key + ".json"))
            blocks = [json.loads(x) for x in gzip.decompress(read(root + key + ".jsonl.gz")).splitlines()]
            blocks.sort(key=lambda b: b["block"])
            for i, b in enumerate(blocks):
                require((b["law"], b["case"], b["block"]) == (law, case, i+4096), key)
            errors = np.concatenate([b["errors"] for b in blocks])
            pred, obs = np.array(item["prediction"]), np.array(item["observed"])
            require(len(errors) == item["draws"], key)
            np.testing.assert_allclose(pred - obs, item["signed"], rtol=0, atol=1e-8)
            # Form the sample covariance root by QR on mean-centred training errors.
            a, b = np.split(errors, 2)
            r = np.linalg.qr((a-a.mean(axis=0))/math.sqrt(len(a)-1), mode="r")
            def norm(v):
                return np.linalg.norm(np.linalg.solve(r.T, v.T), axis=0)
            s = float(norm(pred-obs))
            rank = int(np.count_nonzero(norm(b) >= s))
            tail = (rank+1)/(len(b)+1)
            require(abs(tail-item["precision"]["joint"]["frozen"]["tail"]) < 1e-10, key)
            if law == "gr":
                reference, reference_obs, gr_root = pred, obs, r
            np.testing.assert_array_equal(obs, reference_obs)
            delta = pred - reference
            saved[law] = dict(draws=len(errors), tail=tail, rank=rank, observed_distance=s,
                               spectral_rms_kms=float(np.mean((pred-obs)[-19:]**2)**.5),
                               max_spectrum_vs_gr_kms=float(np.max(abs(delta[-19:]))),
                               max_position_component_vs_gr_mas=float(np.max(abs(delta[:-19]))),
                               separation_gr_cov=float(np.linalg.norm(np.linalg.solve(gr_root.T, delta))))
        scores[case] = saved
    return scores


def ions(read):
    root = "quantum/particle_love/"
    published = json.loads(read(root + "results.json"))
    readings = list(csv.DictReader(io.StringIO(read(root + "tan-figure3.csv").decode())))
    q_grid = np.linspace(0, 1, 401)
    def solve(rows, rho):
        cost = np.zeros(len(q_grid))
        for series in ("plus", "minus", "mixed"):
            n, y, err = np.array([[float(r[k]) for k in ("settings", "observed", "error")]
                                   for r in rows if r["series"] == series]).T
            L = np.linalg.cholesky(np.outer(err,err)*(rho**abs(n[:,None]-n)))
            white = lambda a: np.linalg.solve(L, a)
            obs = white(n-y)
            # Whiten, project each one-dimensional calibration by least squares.
            h = np.column_stack((white(n-1), white(n*np.cos(np.pi/(2*n)))))
            for j, q in enumerate(q_grid):
                col = (h @ np.array([1-q, q]))[:,None]
                v = float(np.linalg.lstsq(col, obs, rcond=None)[0][0])
                cost[j] += np.linalg.norm(obs-col[:,0]*min(1,max(0,v)))**2
        k = cost.argmin()
        return dict(q=float(q_grid[k]), cost=float(cost[k]))
    results = {}
    for split in ("full", "short"):
        rows = [r for r in readings if split == "full" or int(r["settings"]) <= 5]
        for rho in (0, .5, .9):
            key = f"3/2/{split}/{rho}"
            target = published["fits"][key]
            val = solve(rows, rho)
            require(abs(val["q"]-target["q"]) < 1e-8 and
                    abs(val["cost"]-target["best_cost"]) < 1e-6, key)
            results[key] = val
    # Influence diagnostic only. Keep the primary fit unchanged.
    loo = {r["series"]+"-"+r["settings"]: solve(readings[:i]+readings[i+1:], 0)["q"]
           for i, r in enumerate(readings)}
    return dict(fits=results, full_without_one_rho0=loo)


def signs(read):
    ref = json.loads(read("quantum/particle_love/results.json"))["event"]
    # New stream and geometry. Two normalized Cartesian Gaussians per pair.
    rng = np.random.Generator(np.random.Philox(4348091))
    axes = np.array([[1., 0., 0.], [1., 1., 0.]])
    axes[1] /= math.sqrt(2)
    n = 131072
    blocks = []
    for _ in range(32):
        u = rng.normal(size=(n, 2, 3))
        projections = (u/np.linalg.norm(u, axis=2, keepdims=True)) @ axes.T
        choose_first = abs(projections[:,0,:]) >= abs(projections[:,1,:])
        signs = np.sign(projections)
        a = np.where(choose_first[:,0,None], signs[:,0,:], signs[:,1,:])
        b = np.where(choose_first[:,1,None], signs[:,0,:], signs[:,1,:])
        x, y = a.prod(axis=1), b.prod(axis=1)
        changed = (a != b).any(axis=1)
        blocks.append([x.mean(), y.mean(), (x-y).mean(), changed.mean(),
                       (choose_first[:,0] != choose_first[:,1]).mean(), (x != y).mean()])
    results = {}
    names = ("send_a", "send_b", "order_delta", "record_changed", "index_changed", "product_changed")
    for label, series in zip(names, np.array(blocks).T):
        val, se = float(series.mean()), float(series.std(ddof=1)/math.sqrt(len(series)))
        stats = {"mean": val, "block_se": se}
        if label in ref:
            m, e = ref[label]
            stats.update(archive=m, difference_in_combined_se=(val-m)/math.hypot(se,e))
        results[label] = stats
    return dict(pairs=n*len(blocks), block_count=len(blocks), seed=4348091, results=results)


def verify(actual, expected, path):
    if isinstance(expected, dict):
        require(actual.keys() == expected.keys(), path+" fields")
        for key in expected:
            verify(actual[key], expected[key], path+"/"+key)
    elif isinstance(expected, list):
        for i, (a, e) in enumerate(zip(actual, expected, strict=True)):
            verify(a, e, path+"/"+str(i))
    elif isinstance(expected, float):
        require(math.isclose(actual, expected, abs_tol=1e-8, rel_tol=1e-10), path)
    else:
        require(actual == expected, path)


def main():
    panels = {f.__name__:f for f in (register, followups, s2, ions, signs)}
    root = Path.cwd()
    if not (root/"simulator/measurement-results.csv").is_file():
        raise SystemExit("Run from the root of the public edition")
    args = sys.argv[1:] or list(panels)
    for key in args:
        if key not in panels:
            raise SystemExit("Choose from " + ", ".join(panels))
        value = panels[key](lambda filename: (root/filename).read_bytes())
        expected = Path(__file__).with_name("expected")/(key+".json")
        verify(value, json.loads(expected.read_text()), key)
        out = root/"build/review"/(key+".json")
        out.parent.mkdir(exist_ok=True, parents=True)
        out.write_text(json.dumps(value, indent=2, allow_nan=False)+"\n")
        print("Reproduced", key, "in", out.relative_to(root))


if __name__ == "__main__":
    main()
