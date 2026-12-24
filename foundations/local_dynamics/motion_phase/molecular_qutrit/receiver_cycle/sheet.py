"""Generate or score matched physical Hahn-phase cycles on both molecular routes."""

import argparse
import csv
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

from ..phase_scan import acquisition, receiver
from ..phase_scan.scans import write
from . import calibration as cal


METHODS = ("original", "reference_only", "both")
PHASES = (0, 90, 180, 270)
INNER = [(k, p) for p in PHASES for k in ("thermal", "science")]
INNER.insert(4, ("blank", 0))
FIELDS = (
    "block",
    "slot",
    "route",
    "phase_deg",
    "kind",
    "hahn_deg",
    "i",
    "q",
    "radius",
    "utc_midpoint",
    "trace_id",
)


def template(path, blocks):
    if blocks < 1:
        raise ValueError("A positive block count is required")
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(FIELDS)
        for block in range(1, blocks + 1):
            for slot, (route, phase) in enumerate(acquisition.schedule(), 1):
                order = INNER if slot <= 10 else reversed(INNER)
                for kind, hahn in order:
                    writer.writerow([block, slot, route, phase, kind, hahn] + [""] * 5)


def read(path, adc):
    groups = defaultdict(dict)
    outer = acquisition.schedule()
    with path.open(newline="") as stream:
        for r in csv.DictReader(stream):
            block, slot = int(r["block"]), int(r["slot"])
            identity = (r["route"], int(r["phase_deg"]))
            if block < 1 or not 1 <= slot <= len(outer) or outer[slot - 1] != identity:
                raise ValueError("Unexpected block, route, phase or slot")
            key = r["kind"], int(r["hahn_deg"])
            g = groups[block, slot]
            if key not in INNER or key in g:
                raise ValueError(
                    f"Unexpected or duplicate reading {block}/{slot}/{key}"
                )
            point = tuple(F(r[ch]) if ch in adc else F(0) for ch in ("i", "q"))
            radius = F(r["radius"])
            if radius < 0:
                raise ValueError("Negative reading radius")
            g[key] = point, radius
    if not groups or any(set(g) != set(INNER) for g in groups.values()):
        raise ValueError("A full master cycle is required for every slot")
    for block in {b for b, _ in groups}:
        if sum(b == block for b, _ in groups) != len(outer):
            raise ValueError(f"Incomplete mirror block {block}")
    return groups


def check_cycle(points, radii):
    residual = cal.opposite(points)
    return cal.dot(residual, residual) <= sum(radii.values()) ** 2


def estimates(group):
    def series(kind):
        return (
            {p: group[kind, p][0] for p in PHASES},
            {p: group[kind, p][1] for p in PHASES},
        )

    t, et = series("thermal")
    s, es = series("science")
    blank, eb = group["blank", 0]
    t_ok, s_ok = check_cycle(t, et), check_cycle(s, es)
    bt, u, v = cal.axes(t)
    bs = cal.axes(s)[0]

    def centers_agree(a, b, allowance):
        diff = cal.sub(a, b)
        return cal.dot(diff, diff) <= allowance**2

    et_center, es_center = cal.errors(et)[0], cal.errors(es)[0]
    blank_ok = centers_agree(bt, blank, et_center + eb)
    science_blank_ok = centers_agree(bs, blank, es_center + eb)
    shared = centers_agree(bt, bs, et_center + es_center)
    u_sq = cal.dot(u, u)
    leakage = cal.dot(u, v) / u_sq if u_sq else None
    for method in METHODS:
        info = dict(
            thermal_270=t_ok,
            science_270=s_ok,
            blank_at_thermal_center=blank_ok,
            blank_at_science_center=science_blank_ok,
            science_center_matches=shared,
            shear_coefficient=leakage,
            implied_original_bias="",
            y="",
            fit_residual_sq="",
            common_map_compatible="",
        )
        try:
            if method == "original":
                x, e = receiver.relative(s[0], t[0], blank, (es[0], et[0], eb))
                diagnostics = blank_ok and science_blank_ok
            elif method == "reference_only":
                x, e = cal.reference(t, s[0], et, es[0])
                diagnostics = t_ok and shared
            else:
                x, y, rsq, e = cal.both(t, s, et, es)
                # If any ideal data in the disks fit, the measured LS residual
                # is no larger than the error at the ideal complex ratio.
                limit = cal.modulus(cal.errors(es))[1] + cal.modulus(cal.errors(et))[
                    1
                ] * (cal.modulus((x, y))[1] + 2 * e)
                compatible = rsq <= limit**2
                info.update(
                    y=y,
                    fit_residual_sq=rsq,
                    common_map_compatible=compatible,
                    implied_original_bias=leakage * y if leakage is not None else "",
                )
                diagnostics = t_ok and s_ok and compatible
            yield method, x, e, info, (
                "within bounds" if diagnostics else "check exceeded"
            )
        except ValueError as exc:
            yield method, None, None, info, str(exc)


def convert(path, out, adc="iq"):
    groups = read(path, adc)
    # Use a fresh directory so an unresolved calibration cannot expose a stale result.
    out.mkdir(parents=True, exist_ok=False)
    ratios = defaultdict(list)
    status = []
    summary = []
    for (block, slot), group in sorted(groups.items()):
        route, phase = acquisition.schedule()[slot - 1]
        identity = dict(block=block, slot=slot, route=route, phase_deg=phase)
        for method, x, e, info, flag in estimates(group):
            row = dict(
                identity,
                method=method,
                status=flag,
                x=x,
                radius=e,
            )
            row.update(info)
            status.append(row)
            if x is not None:
                ratios[method].append((identity, x, e))
    for method in METHODS:
        resolved = len(ratios[method])
        failed = sum(
            r["method"] == method and r["status"] == "check exceeded" for r in status
        )
        if resolved == len(groups):
            receiver.export_ratios(ratios[method], out / method)
        summary.append(
            dict(
                method=method,
                slots=len(groups),
                resolved=resolved,
                exceeded=failed,
                adc=adc,
                complete_export=resolved == len(groups),
            )
        )
    write(out / "slots.csv", status)
    write(out / "summary.csv", summary)
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    cmd = p.add_mutually_exclusive_group(required=True)
    cmd.add_argument("--read", type=Path)
    cmd.add_argument("--blank-blocks", type=int)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--adc", choices=("iq", "i", "q"), default="iq")
    arg = p.parse_args()
    if arg.read:
        for row in convert(arg.read, arg.out, arg.adc):
            print(row)
    else:
        template(arg.out, arg.blank_blocks)
