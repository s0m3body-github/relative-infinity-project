"""Recover coextensive optical and caesium evaluations from the BIPM 2025 release."""

import argparse
import csv
import hashlib
import re
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from pathlib import Path
from urllib.request import urlopen

TT = "https://webtai.bipm.org/ftp/pub/tai/ttbipm/TT_PSFS.25"
CIRCULAR = "https://webtai.bipm.org/ftp/pub/tai/Circular-T/cirt/cirt."
# Codes in BIPM's February 2026 TT readme. PTB and ions are outside the protocol.
STANDARDS = {
    "1880201": "NIST-Yb1",
    "1881101": "IT-Yb1",
    "1885001": "NMIJ-Yb1",
    "1885601": "KRISS-Yb1",
    "1890801": "SYRTE-SrB",
    "1890802": "SYRTE-Sr2",
    "1892001": "NICT-Sr1",
    "1894801": "NIM-Sr1",
    "1891701": "NPL-Sr1",
    "1920201": "NIST-F1",
    "1920202": "NIST-F2",
    "1920204": "NIST-F4",
    "1920301": "NRC-FCs2",
    "1920802": "SYRTE-FO1",
    "1920803": "SYRTE-FO2",
    "1920804": "SYRTE-FOM",
    "1921101": "IT-CsF1",
    "1921102": "IT-CsF2",
    "1921701": "NPL-CsF1",
    "1921702": "NPL-CsF2",
    "1922001": "NICT-CsF1",
    "1923802": "SU-CsFO2",
    "1924801": "NIM5",
    "1924800": "NIM6",
    "1924902": "NTSC-CsF2",
    "1925001": "NMIJ-F1",
    "1925002": "NMIJ-F2",
    "1925201": "NPLI-CsF1",
    "1925601": "KRISS-1",
    "1925701": "METAS-FOC2",
}


def fetch(url, path):
    if not path.exists():
        content = urlopen(url, timeout=45).read()
        path.write_bytes(content)
    return path


def build(work, output, remaining=None):
    issues = work / "cirt"
    issues.mkdir(parents=True, exist_ok=True)
    master = fetch(TT, work / "TT_PSFS.25")
    if (
        hashlib.sha256(master.read_bytes()).hexdigest()
        != "737f7aa5bbf09ac86b5185764456ffce7e983e57ac006dc9a006f51be150ac12"
    ):
        raise ValueError("The downloaded BIPM release differs from the scored archive.")

    def issue(n):
        return fetch(CIRCULAR + str(n), issues / f"cirt.{n}")

    index = defaultdict(list)
    by_name = {name.lower(): code for code, name in STANDARDS.items()}
    with ThreadPoolExecutor(max_workers=5) as pool:
        for path in pool.map(issue, range(323, 459)):
            modern = False
            for line in path.read_text(encoding="latin-1").splitlines():
                words = line.split()
                if "uA/Lab" in words:
                    modern = True
                if (
                    len(words) < 9
                    or not re.fullmatch(r"[56]\d{4}", words[1])
                    or not re.fullmatch(r"[56]\d{4}", words[2])
                ):
                    continue
                name = words[0].lower().replace("lneop-", "syrte-")
                if name not in by_name:
                    continue
                lo, hi = map(int, words[1:3])
                if lo < 57023 or hi > 61041:
                    continue
                ix = by_name[name], Decimal(lo + hi) / 2
                # Circular T expresses these link uncertainties in 10^-15.
                link_column = 8 if modern else 7
                optical = not by_name[name].startswith("192")
                ref = words[link_column + 3 + int(optical)]
                if not re.fullmatch(r"T\d+|\[\d+\]", ref):
                    raise ValueError(
                        f"Unrecognized systematic evaluation in {path.name}: {line}"
                    )
                index[ix].append(
                    (lo, hi, path.suffix[1:], words[3], words[link_column], ref)
                )
    groups = defaultdict(list)
    skipped = []
    for line in master.read_text().splitlines()[1:]:
        t = line.split()
        if len(t) < 6 or t[1] not in STANDARDS:
            continue
        mid = Decimal(t[0])
        code = t[1]
        if not (57023 <= mid <= 61041):
            continue
        matches = index[code, mid]
        if not matches:
            skipped.append((code, mid))
            continue
        if len({m[:2] for m in matches}) > 1:
            raise ValueError(f"Ambiguous interval for {code} at {mid}")
        lo, hi, issue_no, cirt_d, link, ref = matches[-1]
        values = [Decimal(v) * 1000 for v in t[2:6]]  # units of 10^-17
        optical = not code.startswith("192")
        groups[lo, hi].append(
            {
                "start": lo,
                "end": hi,
                "code": code,
                "clock": STANDARDS[code],
                "optical": int(optical),
                "eal_minus_clock": values[0],
                "clock_minus_tt": values[1],
                "type_a": values[2],
                "type_b": values[3],
                "reference_year": t[6] if optical else "",
                "reference_offset": Decimal(t[7]) * 1000 if optical else 0,
                "link": Decimal(link) * 100,
                "circular_d": Decimal(cirt_d) * 100,
                "issue": issue_no,
                "systematic_ref": ref,
            }
        )
    rows = []
    for window, items in sorted(groups.items()):
        if {v["optical"] for v in items} != {0, 1}:
            continue
        if len({r["clock"] for r in items}) != len(items):
            raise ValueError(f"Duplicate evaluation {window}")
        rows.extend(sorted(items, key=lambda r: r["code"]))
    # These intervals have optical partners but no coextensive primary fountain.
    extra = [
        r
        for _, items in sorted(groups.items())
        if len(items) >= 2 and all(r["optical"] for r in items)
        for r in sorted(items, key=lambda q: q["code"])
    ]
    tables = [
        (output, rows),
        (output.with_name("additional-optical.csv"), extra),
    ]
    if remaining:
        used = {(r["code"], r["start"], r["end"]) for r in rows + extra}
        tables.append(
            (
                remaining,
                [
                    r
                    for _, items in sorted(groups.items())
                    for r in sorted(items, key=lambda a: a["code"])
                    if (r["code"], r["start"], r["end"]) not in used
                ],
            )
        )
    for path, table in tables:
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)
    print(
        len(rows),
        "evaluations;",
        len({(r["start"], r["end"]) for r in rows}),
        "intervals;",
        skipped,
        "unmatched dated entries;",
        hashlib.sha256(master.read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--remaining", type=Path, help="write the other matched dated evaluations"
    )
    a = p.parse_args()
    build(a.work, a.output, a.remaining)
