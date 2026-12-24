"""Enroll or verify the two new reports against the complete recovered baseline."""

import argparse
from collections import Counter
from contextlib import redirect_stdout
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
from simulator import parity
from quantum.electron_current.radiation.plaquette_replay import canonical_hash
from . import CASES, ION, PHASE, measurements

HERE = Path(__file__).parent
WORK = Path("build/hydrogen-distorted-return")
PREVIOUS = HERE.parent / "separated_pair/replay.json"
DESCRIPTIONS = {
    PHASE: "Williams's 21 magnetic populations and coherences with an electrostatically distorted outgoing electron.",
    ION: "Fletcher's five ionization spin asymmetries with the 100 eV excitation calibration frozen.",
}


def load(p):
    return json.loads(p.read_bytes())


def reports():
    old = load(PREVIOUS)["preparations"]
    out = {}
    for prep in parity.PREPARATIONS:
        rows = load(WORK / f"check-{prep}.json")["cases"]
        n = old[prep]["cases"]
        if (
            canonical_hash(rows[:n]) != old[prep]["reports_sha256"]
            or rows[:n] != load(WORK / f"recovery-check-{prep}.json")["cases"]
        ):
            raise ValueError(f"{prep} changed a preceding measured report")
        if [r["case"] for r in rows[n:]] != list(CASES):
            raise ValueError(f"{prep} has unrecognised new reports")
        out[prep] = rows
    return out


def old_lines(path):
    lines = path.read_bytes().decode().splitlines(keepends=True)
    return [lines[0]] + [
        line
        for line, r in zip(lines[1:], csv.DictReader(lines), strict=True)
        if r["case"] not in CASES
    ]


def encode(rows, header):
    stream = io.StringIO()
    csv.writer(
        stream, lineterminator="\r\n" if header.endswith("\r\n") else "\n"
    ).writerows(rows)
    return stream.getvalue()


def atomic(path, content):
    tmp = path.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_bytes(content)
    tmp.replace(path)


def enroll(all_reports):
    new = {prep: rows[-len(CASES) :] for prep, rows in all_reports.items()}
    path = parity.HERE / "priority.csv"
    base = old_lines(path)
    scores = [parity.collect(rows, CASES)[0] for rows in new.values()]
    hashes = {r["case"]: parity.fingerprint(r) for r in new["ideal"]}
    additions = []
    for key in sorted(set.union(*(set(s) for s in scores))):
        flags = []
        for s in scores:
            candidate, ref = s.get(key, (None, False))
            flags.append(
                "-"
                if not ref
                else "PASS" if candidate else "UNSCORED" if candidate is None else "GAP"
            )
        if flags != ["-", "-"]:
            additions.append([*key, *flags, hashes.pop(key[0], "")])
    if hashes:
        raise ValueError("A new report has no frozen first-priority record")
    atomic(path, ("".join(base) + encode(additions, base[0])).encode())
    path = Path("simulator/measurement-results.csv")
    base = old_lines(path)
    if len(base) != 1 + sum(len(v) - len(CASES) for v in all_reports.values()):
        raise ValueError("Previous measured case ledger has extra or missing rows")
    output = [base[0]]
    for prep, rows in new.items():
        output.extend(
            line
            for line, r in zip(base[1:], csv.DictReader(base), strict=True)
            if r["preparation"] == prep
        )
        additions = []
        for r in rows:
            c, s = r["comparison"], r["standard"]
            additions.append(
                [
                    prep,
                    r["case"],
                    DESCRIPTIONS[r["case"]],
                    len(c["points"]),
                    c["unit"],
                    r["status"],
                    s["status"],
                    s["theory"],
                    s["family"],
                    c["hajduch_rmse"],
                    c["standard_rmse"],
                    c["observed_rms"],
                    c["hajduch_error_pct"],
                    c["standard_error_pct"],
                    c["model_distance_pct"],
                    c["max_abs_model_difference"],
                    r["criterion"],
                    r["source"],
                ]
            )
        output.append(encode(additions, base[0]))
    atomic(path, "".join(output).encode())


def verify(all_reports):
    from simulator.__main__ import print_table

    with Path("simulator/measurement-results.csv").open(newline="") as stream:
        ledger = list(csv.DictReader(stream))
    result = {}
    for prep, rows in all_reports.items():
        table = io.StringIO()
        with redirect_stdout(table):
            print_table(rows, prep)
        if table.getvalue() != (WORK / f"check-{prep}.table").read_text():
            raise ValueError(f"{prep} table differs from its measured records")
        enrolled = [
            (r["case"], r["hajduch_verdict"], r["reference_verdict"])
            for r in ledger
            if r["preparation"] == prep
        ]
        if enrolled != [
            (r["case"], r["status"], r["standard"]["status"]) for r in rows
        ]:
            raise ValueError(
                f"Published {prep} ledger differs from its measured records"
            )
        gate = load(WORK / f"parity-{prep}.json")
        if gate != parity.assess(rows, prep) or gate["protocols_to_review"]:
            raise ValueError(f"Unverified parity protocol in {prep}")
        if {t["status"] for t in gate["targets"]} - {
            "pass",
            "replayed",
            "unscored",
            "open",
        }:
            raise ValueError(f"Regression or changed protocol in {prep}")
        old = load(WORK / f"recovery-check-{prep}.json")["cases"]
        result[prep] = dict(
            cases=len(rows),
            preceding_sha256=canonical_hash(old),
            reports_sha256=canonical_hash(rows),
            reference_passing_cases=gate["reference_passing_cases"],
            open_entries=gate["open_targets"],
            table_rows=len(enrolled),
            verdicts=dict(
                Counter(r["status"] + "/" + r["standard"]["status"] for r in rows)
            ),
            by_scope={
                k: dict(
                    Counter(t["status"] for t in gate["targets"] if t["scope"] == k)
                )
                for k in ("case", "component", "calibration")
            },
            phase_successors=[
                t["setting"] for t in gate["targets"] if t["replay"] == PHASE
            ],
        )
    archive = load(WORK / "recovery-inventory.json")
    current = load(WORK / "current-inventory.json")
    if (
        current["validated_sectors"] != current["planned_sectors"]
        or current["complete_groups"] != 17
    ):
        raise ValueError("The scheduled incident columns remain incomplete")
    if any(current["sha256"].get(p) != v for p, v in archive["sha256"].items()):
        raise ValueError("A recovered numerical artifact changed")
    for n, es in current["groups"].items():
        for estr, g in es.items():
            if not 0 <= g["ion_kernel_orthonormality_defect"] < 1e-10:
                raise ValueError(f"Unverified ion detector eigensystem at {n}, {estr}")
            raw = load(measurements.DATA / f"ion-{n}-{float(estr):g}.json")["laws"][
                "incident"
            ]["finite"]
            control = g["incident_columns_before_extra_exchange"]
            if abs(raw["asymmetry"] - control["asymmetry"]) > 1e-12:
                raise ValueError("Independent positive-channel reductions disagree")
    count = {}
    for name in ("unit.log", "hydrogen-tests.log"):
        txt = (WORK / name).read_text()
        if not txt.rstrip().endswith("OK"):
            raise ValueError(f"Incomplete tests in {name}")
        count[name] = int(re.search(r"Ran (\d+) tests", txt)[1])
    target_checks = {}
    for orbitals in (12, 34, 36):
        report = measurements.ionization(orbitals)
        points = report["comparison"]["points"]
        target_checks[orbitals] = dict(
            asymmetry_by_energy={p["setting"]: p["hajduch"] for p in points},
            reversed_one_error=report["metrics"]["within_one"],
            reversed_two_errors=report["metrics"]["within_two"],
            combined_two_errors=sum(
                abs(p["hajduch_combined_bars"]) <= 2 for p in points
            ),
        )
    return dict(
        preparations=result,
        tests=count,
        ionization_target_sizes=target_checks,
        recovered_files_verified=len(archive["sha256"]),
        incident_sectors=current["validated_sectors"],
        energy_groups=current["complete_groups"],
        file_sha256={
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(measurements.DATA.iterdir())
            if p.is_file()
        },
    )


if __name__ == "__main__":
    from simulator.job_budget import enter

    enter()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--enroll", action="store_true")
    args = parser.parse_args()
    rows = reports()
    if args.enroll:
        enroll(rows)
    else:
        atomic(
            HERE / "replay.json",
            (json.dumps(verify(rows), indent=2, ensure_ascii=False) + "\n").encode(),
        )
