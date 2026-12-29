"""Source readers. Design metadata and responses are kept separate."""
from collections import defaultdict
import csv
from io import BytesIO
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).parent
FILES = ("master.csv", "network.csv", "salient.zip", "original.zip")
REGIONS = ("rV1","rLOC","rVO","rBA41","rBA42","rBA22","rBA3","rBA1","rBA2")


def signed(values):
    return np.diff(values, axis=0).sum(axis=1)


def unsigned(values):
    return abs(np.diff(values, axis=0)).sum(axis=1)


def rows(filename, fields):
    with (HERE/"data"/filename).open(encoding="utf-8-sig", newline="") as src:
        for record in csv.DictReader(src):
            yield {k: record[k] for k in fields}


def disjoint(a, b):
    return a[0] != b[0] or a[2] < b[1] or b[2] < a[1]


def pair_indices(keys):
    grouped = defaultdict(list)
    for i, key in enumerate(keys):
        grouped[key].append(i)
    if any(len(group) > 2 for group in grouped.values()):
        raise ValueError("ambiguous triplicate")
    return [tuple(g) for g in grouped.values() if len(g) == 2]


def region_files(release, region):
    with ZipFile(HERE/"data"/(release+".zip")) as z:
        for f in z.namelist():
            match = re.search(r"/subj_(\d+)/"+region+r"\.mat$", f)
            if match and not f.startswith("__"):
                mat = loadmat(BytesIO(z.read(f)), squeeze_me=True, struct_as_record=False)
                yield int(match[1]), {k: v for k,v in mat.items() if not k.startswith("_")}
