"""Exact downstream use, including deliberate release of the training signal."""
from .batch import plain, submit, tests
from .use import task, SETTINGS, PARTS, crossings, original


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.receipts.test_use",
                     "foundations.agency.preservation.test_custody")
    a = tuple(map(int, k))
    counts, examples, vertices, flags = {}, {}, {}, []
    for settings in SETTINGS:
        h, p, copy, trusted, w = settings
        z = task(a, *settings)
        key = ("copy" if copy else "single")+("_direct" if trusted else "_echo")
        totals = counts.setdefault(key, dict(all=0, possible=0, use=0, changes_check=0,
                                             replay_hurts=0))
        totals["all"] += 1
        totals["possible"] += int(z["known"] > z["prior"][0])
        if z["learn"][0] > z["prior"][0]:
            totals["use"] += 1
            totals["changes_check"] += int(z["prior"][2] != z["learn"][2])
            totals["replay_hurts"] += int(z["redraw"] < z["prior"][0])
            if w in (0, 1):
                flags.append("certain")
            examples[settings] = z
        if k == "54" and h == 3:
            examples[settings] = z
            if w == 0:
                context = a, h, p, copy, trusted
                vertices[settings[:-1]] = [(v, task(*context, v)) for v in crossings(*context)]
    return plain(dict(flags=flags, counts=counts, examples=examples, vertices=vertices))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {key: {col: sum(rows[k]["counts"][key][col] for k in PARTS) for col in fields}
              for key, fields in rows["54"]["counts"].items()}
    if not original() or not any(z["use"] for z in report.values()):
        flags.append("benchmark")
    return dict(flags=flags, tests=rows["tests"]["tests"], report=report)


if __name__ == "__main__":
    submit("receiptuse", PARTS, ["use-plan.md", "use.py", "test_use.py", "receiptcode.json",
           "receiptpath.json", "../preservation/test_custody.py"], evaluate, review)
