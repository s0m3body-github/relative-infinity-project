"""Check the continuum of path preferences and full scale bounds without an LP."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import ast
import json
from . import packet_exact as pe, two_preference as pref
from .data import save, sha
from .g_return import jsonable

tj = pref.tj


def study(root=tj.ROOT):
    data, _ = tj.inputs(root)
    old, g = tj.joint.original()
    out = dict(code=sha(__file__), files={}, intervals={}, scale={})

    def read(name):
        f = root / (name + ".json")
        out["files"][name] = sha(f)
        return json.loads(f.read_bytes())["tests"]

    for src, name, groups, outer in [
        ("joint", "full", g, None),
        ("joint", "outer", g, tj.pf.envelopes()),
        ("joint", "independent", None, None),
        ("joint", "both", g, None),
        ("geometry", "both", None, None),
        ("geometry", "symmetric", pref.groups(old, 0.5, 0.5), None),
    ]:
        t = read(src)[name]
        proof = pe.verify(data, t.get("minimum", t)["dual"], outer=outer, groups=groups)
        if proof["maximum"] != t["exact"]["maximum"]:
            raise ArithmeticError("Inconsistent scale proof")
        out["scale"][src + "/" + name] = proof
        print(src, name, proof.get("minimum_lower"), flush=True)

    # Reconstruct the applicable endpoint table, including signed spin rows.
    labels, a, b = tj.system(data)
    del labels, a, b
    replay = read("confirm")
    for name, results in read("threshold").items():
        ranges = []
        for key, t in results.items():
            if "proof" not in t:
                continue
            lo, hi = ast.literal_eval(key)
            groups = pref.groups(old, lo, hi)
            proof = pref.verify(data, t["dual"], groups, name)
            ranges.append((lo, hi, proof["maximum"]))
        edge = 0.0
        for lo, hi, _ in sorted(ranges):
            if lo <= edge:
                edge = max(edge, hi)
        r = replay[name]
        if [edge, r["long_probability"]] != results["enclosure"]:
            raise ArithmeticError("Uncovered interval")
        if sum(r["passed"].values()) != 694 or not 0.75 <= r["scale"] <= 1.25:
            raise ArithmeticError("Failed upper witness")
        out["intervals"][name] = sorted(ranges)
        print(name, edge, r["long_probability"], flush=True)
    save(root / "verify.json", jsonable(out))


if __name__ == "__main__":
    study()
