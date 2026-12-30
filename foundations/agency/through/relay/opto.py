"""Shape only, conditional on firing. No threshold on response strength."""
import json
from hashlib import sha256
from pathlib import Path
import re
from statistics import mean
from zlib import decompress

import numpy as np

PANEL = json.loads(Path(__file__).with_name("sessions.json").read_text())
DELAYS = (75, 125)
# Name, bin spacing, duration, start relative to light, shift light template to E?
WINDOWS = (("primary", 10, 160, 50, False), ("fine", 5, 160, 50, False),
           ("coarse", 20, 160, 50, False), ("short", 10, 100, 50, False),
           ("before", 10, 160, -400, False), ("wrong", 10, 160, 50, True))


def bins(t, ids, start, duration, step):
    edges = np.arange(start, start+duration+1, step) / 1000
    ix = np.searchsorted(edges, t, side="right")-1
    n = len(edges)-1
    take = (ix >= 0) & (ix < n)
    counts = np.bincount(ix[take] + (ids[take] % 2)*n, minlength=2*n).reshape(2, n)
    check = np.histogram(t[t < edges[-1]], bins=edges)[0]
    if not np.array_equal(check, counts.sum(axis=0)):
        raise ArithmeticError("bin edges")
    return counts


def effect(combined, electrical, optical):
    h = np.array([combined, electrical, optical], dtype=float)
    pooled = h.sum(axis=1)
    if not pooled.sum(axis=1).all():
        return None, None
    c, e, o = pooled / pooled.sum(axis=1, keepdims=True)
    score = float((np.abs(c-e).sum() - np.abs(c-o).sum()) / 2)
    if not h.sum(axis=2).all():
        return score, None
    # Extra diagnostic against unequal sampling noise. Compare templates
    # using the cross-product of differences in odd and even trials.
    c, e, o = h / h.sum(axis=2, keepdims=True)
    return score, float((c-e)[0] @ (c-e)[1] - (c-o)[0] @ (c-o)[1])


def commands(names):
    for name in names:
        pair = re.fullmatch(r"estim-opto_biphasic_(\d+)_(\d+)_75", name)
        if pair:
            e, o = pair.groups()
            arms = [f"estim_{e}", f"opto_{o}"] + [
                f"estim-opto_biphasic_{e}_{o}_{d}" for d in DELAYS]
            if sorted(names) == sorted(arms):
                return arms, [e, o]


def region(labels):
    have = labels - {"", "nan"}
    if len(have) == 1:
        name, = have
        if re.fullmatch(r"MO[ps](1|2/3|5|6a|6b)", name):
            return "MO"
        if name in "AV CL MD PO RT VAL VPL VPM VM".split():
            return "TH"


def read_session(folder, session):
    raw = decompress((folder / session["file"]).read_bytes())
    if sha256(raw).hexdigest() != session["sha256"]:
        raise ValueError("uncompressed session digest")
    header, data = raw.split(b"\n", 1)
    offset = 0
    probes = {}
    for probe, sweep, arm, unit, area, trials, size in json.loads(header):
        t = np.frombuffer(data, "<f8", size, offset)
        ids = np.frombuffer(data, "<i8", size, offset + 8*size)
        offset += 16*size
        arm_data = probes.setdefault((probe, sweep), {}).setdefault(arm, {})
        if unit in arm_data or not set(ids) <= set(trials) or any(i < 0 for i in trials):
            raise ValueError("duplicate or misaligned")
        arm_data[unit] = (t, ids, area, set(trials))
    if offset != len(data) or not probes:
        raise ValueError("missing probe or unread bytes")
    return probes


def probe_result(probe):
    parsed = commands(list(probe))
    if parsed is None:
        return dict(missing=sorted(probe))
    names, settings = parsed
    arms = [probe[name] for name in names]
    common = set.intersection(*(set(arm) for arm in arms))
    retained = {u: region({arm[u][2] for arm in arms}) for u in common}
    result = dict(settings=settings, units=[len(arm) for arm in arms],
                  trials=[], groups={}, scores={})
    for arm in arms:
        ids = set().union(*(arm[u][3] for u in common))
        result["trials"].append([len(ids), min(ids, default=None), max(ids, default=None)])
    for group in ("all", "MO", "TH"):
        units = sorted(u for u in common if group == "all" or retained[u] == group)
        result["groups"][group] = len(units)
        if not units:
            continue
        vectors = [tuple(np.concatenate([arm[u][i] for u in units]) for i in (0, 1))
                   for arm in arms]
        for key, step, duration, start, shift in (WINDOWS if group == "all" else WINDOWS[:1]):
            primary = group == "all" and key == "primary"
            scores = result["scores"]
            label = key if group == "all" else group
            scores[label] = []
            if primary:
                scores["split"] = []
                result["events"] = []
            for j, d in enumerate(DELAYS):
                c = bins(*vectors[2+j], d+start, duration, step)
                e = bins(*vectors[0], d+start, duration, step)
                o = bins(*vectors[1], start+(d if shift else 0), duration, step)
                score, cross = effect(c, e, o)
                scores[label].append(score)
                if primary:
                    scores["split"].append(cross)
                    result["events"].append([int(h.sum()) for h in (c, e, o)])
    return result


def pooled(rows):
    out = {}
    for key in sorted({k for row in rows for k in row.get("scores", {})}):
        pairs = [row["scores"][key] for row in rows if key in row.get("scores", {})
                 and None not in row["scores"][key]]
        if pairs:
            out[key] = list(map(mean, zip(*pairs)))
    return out


def summarize(rows, group):
    rows = [r for r in rows if r["group"] == group]
    animals = {name: pooled([r for r in rows if r["animal"] == name])
               for name in sorted({r["animal"] for r in rows})}
    result = {}
    for key in sorted({k for row in rows for k in row["scores"]}):
        panel = {a: [*sc[key], sc[key][1]-sc[key][0]] for a, sc in animals.items() if key in sc}
        columns = list(zip(*panel.values()))
        result[key] = dict(animals=panel, means=list(map(mean, columns)),
                           positive=[sum(x > 0 for x in col) for col in columns],
                           omit_one=[[mean(col[:i]+col[i+1:]) for i in range(len(col))]
                                     for col in columns] if len(panel) > 1 else [])
    return result
