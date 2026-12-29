"""Read the seven deposited tables and reconstruct the analysis-script cuts."""
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import struct
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).parent
SOURCES = json.loads((HERE / "sources.json").read_text())
EXPERIMENTS = ("scale", "1A", "1B", "1C", "2A", "2B", "2C")
CONDITIONS = {
    "scale": ("S1", "S2", "S2Diff"),
    "1A": ("S1", "S2Sign", "S2Level"),
    "1B": ("S1", "S2Sign", "S2Level"),
    "1C": ("S1", "S2sign"),
    "2A": ("S1Sign", "S1Level", "S2"),
    "2B": ("S1Sign", "S1Level", "S2"),
    "2C": ("S1Ans", "S1Level", "S2"),
}


def _frame(blob, name):
    """Only these RDX3 files. Read the numeric columns and names, ignore row labels."""
    stream = io.BytesIO(gzip.decompress(blob))

    def integer():
        return struct.unpack(">i", stream.read(4))[0]

    def expect(value, target):
        if value != target:
            raise ValueError((name, stream.tell(), value, target))

    def string():
        expect(integer() & 255, 9)
        return stream.read(integer()).decode("ascii")

    expect(stream.read(7), b"RDX3\nX\n")
    expect(integer(), 3)
    stream.read(8)  # writer and minimum reader
    stream.read(integer())  # native encoding
    expect((integer(), integer(), string()), (1026, 1, name))
    expect(integer(), 787)
    size = integer()
    vectors = []
    for col in range(size):
        tag, n = integer(), integer()
        if tag not in (10, 13, 14) or not 1 <= n <= 5000:
            raise ValueError((name, col, tag, n))
        dtype = np.dtype(">f8" if tag == 14 else ">i4")
        v = np.frombuffer(stream.read(n*dtype.itemsize), dtype=dtype).astype(float)
        if tag != 14:
            v[v == -2**31] = np.nan
        vectors.append(v)
    expect((integer(), integer(), string()), (1026, 1, "names"))
    expect((integer(), integer()), (16, size))
    names = [string() for _ in vectors]
    expect(len(set(names)), size)
    expect(len(set(map(len, vectors))), 1)
    return dict(zip(names, vectors))


def decode(name, blob):
    if hashlib.sha256(blob).hexdigest() != SOURCES[name]["sha256"]:
        raise ValueError("Unexpected data digest for " + name)
    if name.endswith(".RData"):
        return _frame(blob, name.split(".")[0])
    rows = csv.DictReader(io.StringIO(blob.decode("utf-8")), delimiter=";")
    fields = {k: [] for k in rows.fieldnames}
    for row in rows:
        for k, s in row.items():
            fields[k].append(s if k == "IntroTask" else (
                np.nan if s in ("NA", "") else float(s.replace(",", "."))))
    return {k: np.array(v) for k, v in fields.items()}


def load(root, exp):
    name = "Data.csv" if exp == "scale" else f"Exp{exp}.RData"
    if root.is_dir():
        return decode(name, (root / name).read_bytes())
    with ZipFile(root) as archive:
        return decode(name, archive.read(name))


def groups(*columns):
    cells = {}
    for i, key in enumerate(zip(*columns, strict=True)):
        cells.setdefault(key, []).append(i)
    return [np.array(idx) for idx in cells.values()]


def difficulty(exp, f):
    if exp == "scale":
        return f["S2Diff"]
    if exp == "1C":
        return np.isin(f["S1"], [2, 3])
    if exp == "2C":
        return np.isin(f["S1Level"], [37, 53])
    stim = "S2" if exp.startswith("1") else "S1"
    level = f[stim+"Level"] - 12*(f[stim+"Sign"] == 1)
    return np.digitize(level, [4, 8]) if exp == "2A" else (level > 6)


def keep(exp, f):
    scale = exp == "scale"
    correct = f["TrialCor"] == 1 if scale else (f["Hit1"] == 1) & (f["Hit2"] == 1)
    ok = correct.copy()
    for idx in groups(f["Participant"], f["SOA"], difficulty(exp, f)):
        j = idx[correct[idx]]
        if len(j) < 2:
            raise ValueError("Insufficient correct trials for sample SD")
        for rt in ("RT1", "RT2"):
            t = f[rt][j]
            delta = abs(t - t.mean())
            cut = 3*t.std(ddof=1)
            ok[j] &= delta < cut if scale else delta <= cut
    iri = f["IRI"] if scale else f["timeR2"]-f["timeR1"]
    final = ok & (iri > 100)
    return [len(ok), int(correct.sum()), int(ok.sum()), int(final.sum())], final


def audit(exp, f):
    subjects = np.unique(f["Participant"])
    counts, ok = keep(exp, f)
    flags = []
    numeric = {k: v for k, v in f.items() if k != "IntroTask"}
    missing = {k: int((~np.isfinite(v)).sum()) for k, v in numeric.items()
               if not np.isfinite(v).all()}
    codes = ["SOA", *CONDITIONS[exp]]
    if "practice" in f:
        codes.append("practice")
    details = {}
    if exp == "scale":
        if counts != [4608, 3909, 3783, 3748]:
            flags.append("published cuts")
        for k, task in (("IRT1", "IRT"), ("IRT2", "IRT"), ("ITT", "ITT")):
            if not np.array_equal(np.isfinite(f[k]), f["IntroTask"] == task):
                flags.append(k)
        details["tasks"] = {k: int(sum(ok & (f["IntroTask"] == k))) for k in ("IRT", "ITT")}
    else:
        details["outside_canvas"] = {k: int(sum((v < 340) | (v > 1340)))
                                     for k, v in numeric.items() if k.endswith("X")}
        details["reversed_widths"] = [int(sum(f["R"+k+"X"] < f["S"+k+"X"])) for k in "12"]
        details["max_rt_discrepancy"] = [
            float(max(abs(f["timeR"+k]-f["timeS"+k]-f["RT"+k]))) for k in "12"]
    if len(subjects) != 16 or set(missing) - {"IRT1", "IRT2", "ITT"}:
        flags.append("subjects or missing")
    percentages = [100*(a-b)/a for a, b in zip(counts, counts[1:])]
    return dict(flags=flags, counts=counts, excluded_percent=percentages,
                missing=missing, subjects=len(subjects),
                labels_1_to_16=np.array_equal(subjects, np.arange(1, 17)),
                codes={k: np.unique(f[k]).tolist() for k in codes},
                ranges={k: [float(np.nanmin(v)), float(np.nanmax(v))]
                        for k, v in numeric.items() if k != "Participant"},
                **details)
