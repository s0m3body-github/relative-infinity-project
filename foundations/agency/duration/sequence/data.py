"""Small reader restricted by hash to four gzip-compressed RDX3 frames."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import isfinite
from pathlib import Path
import struct
from zipfile import ZipFile

HERE = Path(__file__).parent
FILES = {
    "meg": "meg.Rda",
    "old": "Exp_v002_meg_DATA.Rda",
    "exp1": "Exp_v001_DATA.Rda",
    "exp2": "Exp_v002_DATA.Rda",
}


def frame(blob):
    # Version 3, big-endian. Only follow attribute lists to decode factors
    # and frame names. No execution of R expressions, row names or classes.
    f = BytesIO(gzip.decompress(blob))
    symbols = []

    def check(ok):
        if not ok:
            raise ValueError(f"unexpected R representation at {f.tell()}")

    def integer():
        return struct.unpack(">i", f.read(4))[0]

    def char():
        check(integer() & 255 == 9)
        length = integer()
        return None if length == -1 else f.read(length).decode()

    def symbol():
        code = integer()
        if code == 1:
            symbols.append(char())
            return symbols[-1]
        check(code & 255 == 255 and 1 <= code >> 8 <= len(symbols))
        return symbols[(code >> 8) - 1]

    def attributes():
        attrs = {}
        flag = integer()
        while flag != 254:
            check(flag == 1026)
            name = symbol()
            attrs[name] = vector()
            flag = integer()
        return attrs

    def vector():
        info = integer()
        if info == 494:
            # ALTREP integer wrapper in the earlier MEG frame. Its state
            # consists of a stored vector and two sorting/NA metadata flags.
            check(integer() == 2 and symbol() == "wrap_integer")
            check(integer() == 2 and symbol() == "base")
            check(integer() == 2 and vector() == (13,) and integer() == 254)
            check(integer() == 2)
            values = vector()
            check(len(vector()) == 2)
            attrs = attributes()
            check(attrs.get("class") == ["factor"])
            return [attrs["levels"][i - 1] if i > 0 else None for i in values]
        kind, length = info & 255, integer()
        check(0 <= length <= 100000)
        if kind == 16:
            values = [char() for _ in range(length)]
        elif kind in (10, 13, 14):
            code, size = ("d", 8) if kind == 14 else ("i", 4)
            values = struct.unpack(f">{length}{code}", f.read(length * size))
        else:
            raise ValueError(f"unknown vector {info} at {f.tell()-8}")
        attrs = attributes() if info & 512 else {}
        if "factor" in attrs.get("class", []):
            levels = attrs["levels"]
            check(all(i == -2147483648 or 1 <= i <= len(levels) for i in values))
            values = [levels[i - 1] if i > 0 else None for i in values]
        return values

    check(f.read(7) == b"RDX3\nX\n" and integer() == 3)
    f.read(8)
    check(f.read(integer()) == b"UTF-8")
    check(integer() == 1026 and symbol() == "DATA" and integer() == 787)
    count = integer()
    check(count in (10, 12))
    cols = [vector() for _ in range(count)]
    check(integer() == 1026 and symbol() == "names")
    names = vector()
    check(len(set(names)) == len(names) == count and len(set(map(len, cols))) == 1)
    return dict(zip(names, cols))


def number(label):
    x = float(label)
    if not x.is_integer():
        raise ValueError("noninteger label")
    return int(x)


def read(root, cohort):
    name = FILES[cohort]
    if root.is_dir():
        blob = (root / name).read_bytes()
    else:
        with ZipFile(root) as z:
            blob = z.read(name)
    if (
        sha256(blob).hexdigest()
        != json.loads((HERE / "sources.json").read_text())["sha256"][name]
    ):
        raise ValueError(f"sha256 mismatch for {name}")
    cols = frame(blob)
    if "n_items" in cols:
        cols["n_item"] = cols.pop("n_items")
    fields = [
        "subj",
        "trial",
        "n_item",
        "position",
        "seqDur",
        "itemDur",
        "estim",
        "estimNorm",
        "estimNorm_z",
        "position_FL",
    ]
    if cohort != "meg":
        fields.extend(["block", "ratio"])
    if set(cols) != set(fields):
        raise ValueError(str(list(cols)))
    return cols


def inspect(root, cohort):
    c = read(root, cohort)
    fields = {
        k: list(dict.fromkeys(str(x) for x in c[k]))[:14]
        for k in ("block", "n_item", "position", "seqDur")
        if k in c
    }
    counts = Counter(c["subj"])
    trials = defaultdict(list)
    for i, subject in enumerate(c["subj"]):
        block = c["block"][i] if "block" in c else 0
        trials[subject, block, c["trial"][i]].append(i)
    items = Counter(
        tuple(sorted(round(c["itemDur"][i], 5) for i in indices))
        for indices in trials.values()
        if len(indices) == 3
    )

    def span(col):
        v = list(map(float, c[col]))
        return [min(v), max(v)]

    blocks = defaultdict(list)
    if "block" in c:
        for (person, b, t), ids in trials.items():
            if len(ids) == 3:
                blocks[person, b].append(
                    (
                        number(t),
                        tuple(
                            round(c["itemDur"][i], 5)
                            for i in sorted(ids, key=c["position"].__getitem__)
                        ),
                    )
                )
    return dict(
        subjects=len(counts),
        rows=len(c["subj"]),
        fields=fields,
        order_counts=dict(Counter(len(set(x for _, x in v)) for v in blocks.values())),
        repeated_schedules=len(blocks)
        - len(set(tuple(x for _, x in sorted(v)) for v in blocks.values())),
        beyond_block=(
            sum(number(t) > (36 if cohort == "old" else 54) for _, _, t in trials)
            if blocks
            else None
        ),
        trials=len(trials),
        lengths=dict(Counter(map(len, trials.values()))),
        trial=span("trial"),
        report=span("estim"),
        triples=[[k, v] for k, v in items.most_common(9)],
        different_triples=len(items),
        inconsistent_ratio=sum(
            abs(y / x - r) > 1e-6
            for x, y, r in zip(c["itemDur"], c["estim"], c["estimNorm"])
            if isfinite(y) and x
        ),
        flags=[],
    )
