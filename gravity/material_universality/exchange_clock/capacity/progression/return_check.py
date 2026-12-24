"""Inspect the sole retrospective caesium intersection without a second fit."""
import json
from pathlib import Path
import numpy as np

from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import vibration as v


def locate(packets):
    todo = set(range(len(v.GRID)))
    matches = []
    for params, files in packets:
        data = files["vibration.json"]
        i = int(params["block"])
        if i not in todo or data["block"] != i or tuple(data["setting"]) != v.GRID[i]:
            raise ValueError("Unexpected walk preparation")
        todo.remove(i)
        for k, row in enumerate(data["rows"]):
            if len(row) != 27:
                raise ValueError("Column mismatch")
            # Four diagnostics, 11 RMS and return entries, then long and short triples.
            if row[18:20] == [21, 1]:
                matches.append((i, k, row))
        if len(data["rows"]) != len(v.TRIAL):
            raise ValueError("Incomplete trial list")
    if todo or len(matches) != 1:
        raise ValueError("Expected the archived single intersection")
    i, k, row = matches[0]
    if v.TRIAL[k][1] != "shared" or row[24:26] != [21, 1] or row[20] or row[0] < .03:
        raise ValueError("Changed low resolution or adverse controls")
    return i, k, row


def inspect(i, k, n):
    z = v.details(i, k, n)
    selected = []
    for panel, mask in v.KEEP.items():
        name = "short" if panel == "4B" else panel
        for index in np.flatnonzero(mask):
            signed = z["residuals"][name][index] / v.BAR[panel][index]
            selected.append([panel, int(index)-len(mask)//2, float(signed)])
    kept = sum(abs(x[-1]) <= 2 for x in selected)
    if len(selected) != 21 or kept != z["score"][14]:
        raise ValueError("Control count mismatch")
    bins = {str(j-6): dict(observed=float(v.t.OBS["4B"][j]), se=float(v.BAR["4B"][j]),
                         predicted=p, signed=z["residuals"]["short"][j],
                         pull=float(z["residuals"]["short"][j]/v.BAR["4B"][j]))
            for j,p in enumerate(z["panels"]["short"])}
    return dict(levels=n, excitation=z["excitation"], kept=kept,
                protected=selected, returns=bins, score=z["score"], norm=z["norm_error"])


def main():
    frozen = json.loads(Path(__file__).with_name("return-inputs.json").read_text())
    packets, hashes = parents("progress-vibration")
    if hashes != frozen["inputs"]:
        raise ValueError("Changed input packets")
    i, k, row = locate(packets)
    bias, _, load = v.TRIAL[k]
    repeats = {}
    for label, (a, b) in {
        "retrospective": (i, k), "forward_calibration": frozen["training"],
        "spin_only": (i, v.TRIAL.index((bias,"spin",load))),
        "no_competition": (i, v.TRIAL.index((bias,"off",0.)))
    }.items():
        tests = [inspect(a,b,n) for n in (10,16,24,32,48,64)]
        repeats[label] = dict(setting=[*v.GRID[a],*v.TRIAL[b]], trials=tests)
    best = repeats["retrospective"]["trials"]
    np.testing.assert_allclose(best[1]["score"], row[4:21], atol=1e-10, rtol=0)
    np.testing.assert_allclose(best[0]["score"][-6:], row[21:], atol=1e-10, rtol=0)
    evidence("return-check",dict(parent=frozen["run"], packets=len(hashes), index=[i,k],
                                original=row, checks=repeats))
    verdict("diagnostic")


if __name__ == "__main__":
    main()
