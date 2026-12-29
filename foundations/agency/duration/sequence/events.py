"""Audit published OpenNeuro event markers separately from the behavioral export."""

from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import StringIO
from pathlib import Path
from zipfile import ZipFile


def markers(root):
    digest = sha256()
    if root.is_dir():
        items = [(p.name, p.read_bytes()) for p in root.glob("*_events.tsv")]
    else:
        with ZipFile(root) as z:
            items = [(n, z.read(n)) for n in z.namelist()]
    runs = {}
    for filename, blob in sorted(items):
        subject, task, run, ext = filename.split("_")
        if task != "task-tiwm" or ext != "events.tsv":
            raise ValueError(filename)
        key = subject, int(run.split("-")[1])
        if key in runs:
            raise ValueError("repeated run")
        digest.update(filename.encode() + b"\0" + sha256(blob).digest())
        rows = csv.DictReader(StringIO(blob.decode("utf-8-sig")), delimiter="\t")
        trials = []
        for row in rows:
            kind = row["trial_type"]
            if kind == "trial_start":
                trials.append([])
            if trials:
                trials[-1].append((kind, int(row["sample"])))
        runs[key] = trials
    return digest.hexdigest(), runs


def inspect(root):
    digest, runs = markers(root)
    categories = Counter()
    keys = Counter()
    unique, gap, due = Counter(), Counter(), Counter()
    templates = defaultdict(Counter)
    lists = []
    for trials in runs.values():
        orders = []
        prior = {}
        for trial in trials:
            categories.update(k for k, s in trial)
            tones = [s for k, s in trial if k.startswith("stim/")]
            keys[len(tones)] += 1
            labels = [(k, s) for k, s in trial if k.startswith("rp_on/3_item/")]
            if len(labels) != 1:
                continue
            label, retention = labels[0]
            if label in prior:
                due[prior[label]] += 1
            prior[label] = (
                "missing_response"
                if any(k == "missing_response" for k, s in trial)
                else "other"
            )
            orders.append(label)
            if len(tones) == 4:
                templates[label].update(
                    [tuple(y - x for x, y in zip(tones, tones[1:]))]
                )
                gap[retention - tones[-1]] += 1
        unique[len(set(orders))] += 1
        lists.append(tuple(dict.fromkeys(orders)))
    return dict(
        digest=digest,
        runs=len(runs),
        subjects=len(set(s for s, b in runs)),
        distinct=dict(unique),
        repeats_after=dict(due),
        repeated_lists=len(lists) - len(set(lists)),
        retention=gap.most_common(5),
        modes={k: v.most_common(1)[0] for k, v in templates.items()},
        run_counts=dict(Counter(Counter(s for s, b in runs).values())),
        trial_counts=dict(Counter(map(len, runs.values()))),
        tone_counts=dict(keys),
        kinds=dict(categories.most_common(54)),
        flags=[],
    )
