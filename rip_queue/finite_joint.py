"""One fixed set of probabilities across energies, orbital spaces and detectors."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import json
import numpy as np
from . import finite_panel as fp, finite_geometry as fg, two_replay as tr
from .data import save, sha
from .g_return import jsonable

ft = fp.ft
tj = fp.tj
ROOT = ft.ROOT
FOLD = tj.FOLDS
PREFIX = 17257


def inputs(keys=tj.KEYS):
    data, _ = tj.inputs(tj.ROOT, keys)
    cat = tr.catalog(tj.tp.tr.specs())
    if (
        len(cat) != 70989
        or cat[PREFIX][0] != "supply"
        or cat[PREFIX - 1][0] != "packet"
    ):
        raise ValueError("Unexpected old catalog")
    ranges = {"point": (0, len(cat))}
    docs = {"point": sha(tj.ROOT / "controls/manifest.json")}
    parts = [data]
    for kind, width in ft.OPTIONS:
        spec, new = fp.read(kind, width, keys)
        folder = ft.folder(kind, width)
        docs[folder.name] = sha(folder / "controls/manifest.json")
        start = len(cat)
        cat.extend(
            (kind, (float(ft.fs.WIDTHS[width]), int(i), int(j), r))
            for i, j, r, _ in spec
        )
        ranges[folder.name] = (start, len(cat))
        parts.append(new)
    joined = {
        k: tuple(
            np.concatenate([t[k][j] for t in parts]) if v is not None else None
            for j, v in enumerate(data[k])
        )
        for k in data
    }
    return joined, cat, ranges, docs


def subset(ranges, name):
    n = max(t[1] for t in ranges.values())
    x = np.arange(n)
    if name == "all":
        return x
    if name == "point":
        return x[: ranges["point"][1]]
    if name in ("full", "slow", "finite"):
        return np.concatenate(
            [x[:PREFIX]]
            + [
                x[i:j]
                for k, (i, j) in ranges.items()
                if k != "point" and (name == "finite" or k.endswith(name))
            ]
        )
    if name == "new":
        return x[70989:]
    raise ValueError(name)


def groups():
    old, g = tj.joint.original()
    return dict(
        original=g, area=fg.reweight(old, g, 2), envelope=fg.envelope(old), free=None
    )


def extract(data, sel):
    result = {}
    for k, (counts, third, *_) in data.items():
        # No third-shell observable on extensions. Historical packet files
        # prepend old counts only to measured arrays, never to empty placeholders.
        if third is None:
            v = None
        elif third.shape[1:] == (0,):
            v = np.empty((len(sel), 0), dtype=third.dtype)
        elif len(third) != len(counts):
            raise ValueError("Mismatched third-shell columns")
        else:
            v = third[sel]
        result[k] = (counts[sel], v)
    return result


def study(root=ROOT, extra=()):
    data, cat, ranges, docs = inputs()
    gs = groups()
    path = root / "joint.json"
    provenance = dict(
        code=sha(__file__), groups=sha(fg.__file__), docs=docs, ranges=jsonable(ranges)
    )
    out = dict(**provenance, tests={})
    if path.exists():
        out = json.loads(path.read_bytes())
        if any(out[k] != v for k, v in provenance.items()):
            raise ValueError("Changed inputs")
    print("ranges", ranges, flush=True)
    plan = [
        ("point", "envelope", "nominal"),
        ("point", "area", "nominal"),
        ("full", "free", "nominal"),
        ("slow", "free", "nominal"),
        ("finite", "free", "nominal"),
        ("finite", "free", "both"),
        ("all", "original", "nominal"),
        ("all", "original", "both"),
        ("all", "envelope", "both"),
        ("all", "free", "both"),
    ]
    if extra:
        plan = [tuple(x.split("/")) for x in extra]
    for family in dict.fromkeys(k[0] for k in plan):
        todo = [
            (g, t)
            for f, g, t in plan
            if f == family and "/".join([f, g, t]) not in out["tests"]
        ]
        if not todo:
            continue
        sel = subset(ranges, family)
        use = extract(data, sel)
        labels, a, b = tj.system(use)
        space = np.array([k.split("/")[0] for k in labels])
        no_q = np.char.find(labels, "/105:") < 0
        masks = dict(
            nominal=~np.isin(space, FOLD),
            both=np.ones(len(labels), bool),
            width10=~np.isin(space, FOLD[2:]),
            width25=~np.isin(space, FOLD[:2]),
            center=np.isin(space, tj.scan.NAMES),
            angular=np.isin(space, [*tj.scan.NAMES, *FOLD]),
        )
        for group, scope in todo:
            name = "/".join([family, group, scope])
            g = gs[group]
            mask = masks[scope]
            ix = mask & no_q
            t = tj.pl.solve(labels[ix], a[ix], b[ix], use, g)
            proof = t.get("minimum", t)
            level = proof.get("certified_minimum")
            if level is not None and level < 1.25:
                s = max(1.0, (level + 1.25) / 2)
                x = a[mask] + s * b[mask, None]
                y = tj.scan.game(labels[mask], x if g is None else tj.grouped(x, g))
                del x
                t["margin"] = y["lower"]
                if y["lower"] > 0:
                    mix = tj.joint.lift(y["trial"], g) if g is not None else y["trial"]
                    t["example"] = dict(mix=[(sel[i], w) for i, w in mix], level=s)
            t["conditions"] = mask.sum() // 2
            print(
                name, len(sel), level, t.get("margin"), len(proof["dual"]), flush=True
            )
            out["tests"][name] = jsonable(t)
            save(path, out)
        del use, a


if __name__ == "__main__":
    study(extra=sys.argv[1:])
