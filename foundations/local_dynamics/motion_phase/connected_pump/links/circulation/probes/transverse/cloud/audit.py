"""Re-score the original detector traces and isolate the long-run camera shifts."""
from pathlib import Path
from statistics import mean

from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from . import review, study
from .... import two
from ...... import pump

ROOT = Path(__file__).parent
ORDER = (*two.BARS, "forward", "sliding")


def packet(spec):
    path = Path("/parents") / (spec["id"] + ".json")
    data = review.read(path)
    run = data["run"]
    if (any(run[k] != spec[k] for k in ("id", "recipe", "revision"))
            or run["status"] != "completed" or not verified_steps(run, data["receipts"])
            or set(run["after"]) != set(spec["after"])):
        raise ValueError(spec["id"])
    payload, = data["files"].values()
    result = payload["data"]
    if set(result["inputs"]) != set(spec["after"]):
        raise ValueError("coverage")
    return result, sha(path)


def score(d, trace, published):
    if trace[0] != 0:
        raise ValueError("displacement origin")
    if d in two.BARS:
        point = two.point(d)
        obs, width = point["mean"], point["sigma"]
        _, _, final = trace
        y = final / 2
    else:
        obs, width = pump.READINGS[d]
        y = sum(i*x for i, x in zip(range(7), trace, strict=True)) / 91
    z = (y-obs)/width
    recomputed = dict(observed=obs, width=width, predicted=y, z=z, signed=y-obs)
    if (any(abs(published[k]-v) > 1e-10 for k, v in recomputed.items())
            or published["within_two"] != (abs(z) <= 2)):
        raise ValueError("score mismatch for " + d)
    return recomputed


def trajectory(d, record, joined):
    data = []
    for phase, (obs, width), raw, fit, row in zip(
            joined["phase"][1:], study.observations(d)[1:], record["moment"][1:],
            record["image"][1:], joined["residuals"][1:], strict=True):
        z = (fit-obs)/width
        if abs(row["z"]-z) > 1e-10:
            raise ValueError("trajectory mismatch")
        data.append(dict(cycle=phase, observed=obs, width=width, raw=raw, image=fit,
                         raw_z=(raw-obs)/width, z=z, camera_shift=fit-raw))
    return dict(last=data[-1], outside=[x["cycle"] for x in data if abs(x["z"]) > 2],
                raw_outside=[x["cycle"] for x in data if abs(x["raw_z"]) > 2],
                maximum_fit_shift=max(abs(x["camera_shift"]) for x in data),
                mean_abs_z=mean(abs(x["z"]) for x in data))


def audit():
    rows, inputs = review.load("all")
    checks = {}
    reports = {}
    for spec in review.read(ROOT/"joins.json"):
        data, checks[spec["id"]] = packet(spec)
        reports[spec["recipe"]] = data
    final = reports.pop("tube2-review-all")
    if set(final["inputs"]) != set(inputs):
        raise ValueError("all studies")
    for report in reports.values():
        for group in ("series", "trajectories"):
            for k, v in report[group].items():
                if v != final[group][k]:
                    raise ValueError("partial comparison " + k)
        for d, variants in report["changes"].items():
            for level, v in variants.items():
                if v != final["changes"][d][level]:
                    raise ValueError("partial control " + d)
    gaps = []
    for spec in review.read(ROOT/"interim.json"):
        if spec["recipe"] != "tube2-exposure":
            continue
        data, checks[spec["id"]] = packet(spec)
        d = data["drive"]
        if d != spec["parameters"]["drive"] or len(data["inputs"]) != 48:
            raise ValueError("exposure")
        for law in review.LAWS:
            for prep in study.PREPS:
                early = data["report"][law]["by"][prep]
                late = final["series"][f"main/{prep}/{law}"]["rows"][d]
                gaps.append(abs(early["measured"]["predicted"] - late["measured"]["predicted"]))
    if len(gaps) != 30 or max(gaps) > 1e-6:
        raise ValueError("early images")
    series, summary, trajectories = {}, {}, {}
    for level in ("main", "projected"):
        for prep in study.PREPS:
            for law in review.LAWS:
                label = f"{level}/{prep}/{law}"
                report = final["series"][label]
                summary[label] = {}
                for trace, field, tag in (("image", "measured", "camera"), ("moment", "raw", "moment")):
                    s = {d: score(d, rows[level][d][law]["cases"][prep][trace],
                                  report["rows"][d][field]) for d in ORDER}
                    misses = [d for d in s if abs(s[d]["z"]) > 2]
                    error = mean(abs(x["z"]) for x in s.values())
                    original = report[tag]
                    if (misses != original["missed"] or len(s)-len(misses) != original["hits"]
                            or abs(error-original["mean_abs_z"]) > 1e-10):
                        raise ValueError(label)
                    summary[label][tag] = dict(missed=misses, mean_abs_z=error)
                    if prep == "equal" and trace == "image":
                        series[level+"/"+law] = s
                if level == "main":
                    key = f"{prep}/{law}"
                    trajectories[key] = {d: trajectory(d, rows[level][d][law]["cases"][prep],
                                         final["trajectories"][key][d]) for d in study.EXTRAS}
    differences = {d: series["main/local"][d]["predicted"]-series["main/wave"][d]["predicted"]
                   for d in ORDER}
    return dict(inputs=inputs, comparisons=checks, max_interim_gap=max(gaps), summary=summary,
                trajectories=trajectories, series=series, local_minus_wave=differences,
                max_gap_in_widths=max(abs(v)/series["main/local"][d]["width"]
                                      for d, v in differences.items()))


def chart(series):
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="760" viewBox="0 0 1060 760">',
           '<title>Optical pump | Fitted displacement minus observation, in reported widths</title>',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="DejaVu Sans, sans-serif" fill="#172f40">']

    def label(x, y, msg, size=14, anchor="start", bold=False, color="#172f40"):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-weight="{700 if bold else 400}" font-size="{size}" fill="{color}">{msg}</text>')

    def axis(z):
        return 343+102*z

    label(32, 40, "Optical pumping  /  The depth calibration changes two verdicts", 25, bold=True)
    label(33, 69, "Fitted displacement minus measurement, in reported uncertainty widths. The shaded region is the acceptance window.", 15)
    svg.append(f'<rect x="{axis(-2)}" y="142" width="408" height="534" fill="#e9f4f1"/>')
    for tick in range(-2, 4):
        x = axis(tick)
        svg.append(f'<path d="M{x} 142V676" stroke="{"#779395" if tick == 0 else "#ccdada"}"/>')
        label(x, 130, f"{tick:+d}" if tick else "0", 13, "middle")
    label(32, 130, "Setting", bold=True)
    colors = ("#056e75", "#463696", "#ae491f", "#935875")
    for j, (name, key, color) in enumerate(zip(("Local", "Wave", "Local", "Wave"),
              ("main/local", "main/wave", "projected/local", "projected/wave"), colors)):
        col = 766+82*j
        if j % 2 == 0:
            label(col+12, 103, "Quoted depth" if j == 0 else "Rescaled depth", 14, "middle", True)
        label(col, 130, name, 14, "end", True, color)
        for i, d in enumerate(ORDER):
            center = 166+47*i+(12 if i >= 9 else 0)
            if j == 0:
                label(32, center+5, d+" ms" if d in two.BARS else d.title(), 15, bold=d in ("5","15"))
            z = series[key][d]["z"]
            y = center+9*(j-1.5)
            x = axis(z)
            svg.append(f'<path d="M{axis(0)} {y}H{x}" stroke="{color}" stroke-width="1.6"/>')
            svg.append(f'<circle cx="{x}" cy="{y}" r="3.6" fill="{color}"/>')
            label(col, center+5, f"{z:+.2f}", 14, "end", abs(z)>2, color)
    svg.append('<path d="M32 571H1020" stroke="#779395"/>')
    label(32, 709, "The last two rows are 50 ms transfers over six cycles. All four series use the same cloud preparation and camera.", 14)
    label(32, 735, "Nakajima et al., Figs. 2 and 4a. Speed data digitized from the figure. The two depth conventions are alternatives.", 13, color="#485d6c")
    return "\n".join(svg+["</g></svg>"])


if __name__ == "__main__":
    result = audit()
    evidence("audit", result)
    evidence("chart", dict(svg=chart(result["series"])))
    verdict("diagnostic")
