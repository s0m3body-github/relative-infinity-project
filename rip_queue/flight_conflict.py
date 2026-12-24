"""Which instruments are needed to exclude the fitted 25 meV library?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import flight_stability as st
from .data import save, sha
from .g_return import jsonable

ft = st.ft
fs = ft.fs
COHERENT = (0, 5, 6, 7)


def bound(x, labels, ids):
    result = ft.decide(x, labels, ids)
    if "weights" in result:
        return None
    return dict(result, edges=[tuple(z) for z in result["edges"]])


def study(nodes, source, extra, panel, stability, out):
    info, ids, a, c, p = fs.load(nodes, source, extra)
    report = json.loads(stability.read_bytes())
    if (
        report["panel"] != sha(panel)
        or info["digest"] != json.loads(panel.read_bytes())["digest"]
    ):
        raise ValueError("Different inputs")

    def coherent(families):
        mats = []
        for j in families:
            part, meta = ft.panel(a[j], c[j], p[j], ft.km.ALL, 2, small=True)
            mats.append(part)
        choice = ft.decide(np.concatenate(mats), meta, st.ids_for(ids, families))
        if "weights" in choice:
            mix = choice["weights"]
            choice["details"] = fs.report(*(st.fo.pool(mix, ids, v) for v in (a, c, p)))
            choice["fractions"] = np.bincount(
                [k // fs.STRIDE for k, w in mix], [w for k, w in mix], minlength=8
            )
            choice["shared"] = sum(
                w for k, w in mix if not fs.rp.RESOLVED[k % 192] and k % fs.STRIDE != 0
            )
        print(
            families, len(choice.get("weights", [])), choice.get("maximum"), flush=True
        )
        return choice

    fits = {"one": coherent((0, 7)), "all": coherent(COHERENT)}
    witness = report["cases"]["hybrid-medium-all"]
    cols = []
    pairs = []
    for e, n, i, h, w in witness["edges"]:
        if e in fs.W:
            cols.append((e, n, i, ft.km.ROWS[i]))
            pairs.append(a[:, :, fs.W.index(e), fs.BOTH.index(n), i].reshape(-1, 2))
        else:
            k = next(k for k, t in enumerate(fs.labels()) if t[:3] == (e, n, i))
            cols.append(fs.labels()[k])
            v = c[:, :, k].ravel()
            pairs.append(np.column_stack((v, np.ones_like(v))))
    x = np.stack(pairs, axis=1)
    del pairs, a, c, p
    keys = st.ids_for(ids, range(8))

    def run(ix):
        return bound(x[:, ix], [cols[i] for i in ix], keys)

    indices = list(range(len(cols)))
    answer = run(indices)
    if not answer:
        raise ArithmeticError("Could not verify previous exclusion")
    found = dict(
        stability=sha(stability),
        code=sha(__file__),
        original=answer,
        tests={},
        coherent=fits,
    )
    # Positive answers in this reduction cover just the indicated subset of rows.
    for name, pick in [
        ("priority", lambda t: t[3]["priority"]),
        ("without54", lambda t: t[0] != 54),
        ("without100", lambda t: t[0] != 100),
        ("only54", lambda t: t[0] in (*fs.W, 54)),
        ("without140", lambda t: t[0] not in fs.W or t[3]["angle"] != 140),
        ("without70", lambda t: t[0] not in fs.W or t[3]["angle"] != 70),
    ]:
        use = [i for i in indices if pick(cols[i])]
        t = ft.decide(x[:, use], [cols[i] for i in use], keys)
        found["tests"][name] = t
        print(name, len(t.get("weights", [])), t.get("maximum"), flush=True)
        save(out, jsonable(found))
        if "edges" in t and len(t["edges"]) < len(answer["edges"]):
            answer = t

    def support(t):
        return [
            i for i, c in enumerate(cols) if c[:3] in [tuple(z[:3]) for z in t["edges"]]
        ]

    for i in reversed(support(answer)):
        if i not in support(answer):
            continue
        test = run([k for k in support(answer) if i != k])
        if test:
            answer = test
    found["reduced"] = answer
    found["readings"] = [cols[i] for i in support(answer)]
    print("reduced", len(found["readings"]), answer["maximum"], flush=True)
    save(out, jsonable(found))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("nodes", "source", "extra", "panel", "stability", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
