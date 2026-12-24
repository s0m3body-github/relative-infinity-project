"""Cross-reference public MeerTime visits by band and date, with a barycentric margin."""

import csv
from datetime import datetime, timedelta
from pathlib import Path
from html import escape
import numpy as np
from . import graphic, overlap, tracks as t

BUILD = t.BUILD.parent / "pulse-transfer"
START = datetime(1858, 11, 17)
MARGIN = 720 / 86400
BANDS = {"meerL": "LBAND", "meerS": "SBAND_1", "laterGBT": "GBT L"}
SOURCE = "https://pulsars.org.au/fold/MeerTIME/J1757-1854/"


def match(data):
    with (t.HERE / "meerkat.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len(set(r["url"] for r in rows)) == 36
    for row in rows:
        day = datetime.strptime(row["utc"], "%Y-%m-%d-%H:%M:%S")
        row["start"] = (day - START).total_seconds() / 86400
        row["end"] = row["start"] + float(row["seconds"]) / 86400
        assert row["url"].startswith(
            "https://pulsars.org.au/MeerTIME/J1757-1854/" + row["utc"] + "/"
        )
        row["visit"] = ""
    visits = []
    for k, band in BANDS.items():
        obs = data[k]
        for j, ids in enumerate(
            overlap.clusters(dict(mjd=obs[:, 0]), graphic.distinct(obs), 3600)
        ):
            a, b = min(obs[ids, 0]), max(obs[ids, 0])
            group = k + f"-{j+1:02d}"
            links = []
            for row in rows:
                if (
                    row["band"] == band
                    and a < row["end"] + MARGIN
                    and b > row["start"] - MARGIN
                ):
                    assert not row["visit"]
                    links.append(row["url"])
                    row["visit"] = group
            assert k == "laterGBT" or links
            visits.append(
                dict(
                    visit=group,
                    band=band,
                    first_mjd=f"{a:.7f}",
                    last_mjd=f"{b:.7f}",
                    distinct=len(ids),
                    earliest_utc=(START + timedelta(days=float(a - MARGIN))).isoformat(
                        timespec="minutes"
                    ),
                    latest_utc=(START + timedelta(days=float(b + MARGIN))).isoformat(
                        timespec="minutes"
                    ),
                    pages=" ".join(links),
                )
            )
    return rows, visits


def write(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def render(rows, visits):
    body = """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>J1757−1854 observation downloads</title>
<style>body{font:17px/1.53 system-ui;color:#172f46;margin:3em auto;max-width:980px;padding:0 4%}
h1,h2{line-height:1.13}h2{margin-top:1.6em}a{color:#006763}td,th{padding:.44em .8em;border-bottom:1px solid #dfe6ee;text-align:left}table{border-collapse:collapse;font-size:.92em;width:100%}th{background:#edf4f9}section{overflow:auto}article{background:#edf7f6;padding:.6em 1.4em;border-left:4px solid #01746d}small{color:#496179}tr:hover{background:#f0faf8}</style>
<small>RELATIVE INFINITY PROJECT &nbsp; / &nbsp; 17 December 2026</small>
<h1>PSR J1757−1854 observation downloads</h1>
<article><p>Sign in at the <a href="https://pulsars.org.au/fold/MeerTIME/J1757-1854/">Pulsar Portal</a>, then open the dated links below. The dates link to observation pages. Download the arrival times (ToAs, usually .tim) first. Keep the matching ephemeris (.par), original frequency channels, uncertainty columns and flags if offered. Save original filenames and keep each observation in a separate folder. No password is needed in the research files.</p>
<p>Start with both S1 recordings from <strong>17 March 2024</strong>. Green Bank observed the same pulsar later that day. Next get both parts from <strong>1–2 June 2023</strong> and both from <strong>4 November 2023</strong>. These three visits have the largest effect on the discrepancy in our worked example. Then get the remaining S1 visits and the L-band files.</p>
<p>Keep time-resolved, multi-channel versions. A single average loses the orbital variation. The full raw survey is unnecessary for this first check. If the site shows only raw data or plots, use the request below.</p></article>
<p>Matches use the band and the extent of each visit in <a href="https://arxiv.org/pdf/2606.23926#page=6">Singha et al., Figure 2</a>, allowing 12 minutes for the observatory to barycentre time difference. Portal UTC dates can differ from the date at the start of the visit. A time match cannot establish that the portal uses the same reduction as the paper. Keep publication files separate if available.</p>"""
    for title, items in [
        ("1. MeerKAT S1", [r for r in rows if r["visit"].startswith("meerS")]),
        ("2. MeerKAT L", [r for r in rows if r["visit"].startswith("meerL")]),
        ("3. Additional observations", [r for r in rows if not r["visit"]]),
    ]:
        body += f"<h2>{title}</h2>"
        if title.startswith("3"):
            body += "<p>These observations have no matching figure visit under this rule. Keep them separate as possible new checks. Their absence from the figure gives no reason for excluding them.</p>"
        body += "<section><table><tr><th>Observation start UTC</th><th>Duration</th><th>Band</th><th>Visit</th><th>Project</th></tr>"
        for r in items[::-1]:
            body += f"""<tr><td><a href="{escape(r['url'])}">{r['utc'][:10]} {r['utc'][11:]}</a></td><td>{float(r['seconds'])/60:.1f} min</td><td>{escape(r['band'])}</td><td>{r['visit'] or '—'}</td><td>{escape(r['project'])}</td></tr>"""
        body += "</table></section>"
    body += """<h2>4. Green Bank L-band</h2>
<p>These observations are from a different telescope. The paper describes data available on reasonable request. The useful files are the eight VEGAS L-band visits with all subbands, template and JUMP/FDJUMPDM information and both DDH timing solutions. The following windows are approximate UTC search intervals around the plotted arrivals, not telescope booking times.</p><section><table><tr><th>Visit</th><th>Earliest UTC</th><th>Latest UTC</th><th>Distinct plotted points</th></tr>"""
    for v in visits:
        if v["band"] == "GBT L":
            body += f"""<tr><td>{v['visit']}</td><td>{v['earliest_utc']}</td><td>{v['latest_utc']}</td><td>{v['distinct']}</td></tr>"""
    body += """</table></section><h2>Request for the published timing files</h2>
<p>The <a href="https://arxiv.org/pdf/2606.23926#page=14">data availability statement</a> offers the remaining data on reasonable request. The corresponding author's contact is on <a href="https://arxiv.org/pdf/2606.23926#page=1">page 1</a>. Suggested text follows.</p>
<article><p>Dear Dr Singha,</p><p>I am studying how the fitted Einstein delay in PSR J1757−1854 changes when orbital deformation is fixed or fitted. Could you share the time- and frequency-resolved MeerKAT and additional Green Bank VEGAS arrival times used in the paper, plus the DDH parameter files for both fits? I already have the six-year Cameron release. The receiver flags, JUMP and FDJUMPDM settings, templates and any masks or clock corrections would help me reproduce the analysis. Could you also confirm which solution was used for Figure 2? A link to an existing release would be very welcome. Thank you.</p></article>
<h2>Sources and caveats</h2><p>The earlier <a href="https://doi.org/10.26185/647e84c9b6a9b">Cameron timing archive</a> is already available in the project. This index uses <a href="https://arxiv.org/abs/2102.05160">MeerTime RelBin</a> and the <a href="https://pulsars.org.au/">Pulsar Portal</a> (Bailes et al., in preparation). The <a href="https://pulsars.org.au/data-disclaimer/">portal disclaimer</a> describes reprocessing, timing templates and clock limitations. For publication use an official release or reprocess high-resolution data. See the <a href="https://pulsars.org.au/data-usage/">data policy</a>.</p></html>"""
    return body


if __name__ == "__main__":
    with np.load(graphic.CACHE) as g:
        rows, visits = match(dict(g))
    print(len(visits), [r["utc"] for r in rows if not r["visit"]])
    BUILD.mkdir(exist_ok=True)
    write(BUILD / "J1757-visits.csv", visits)
    (BUILD / "J1757-downloads.html").write_text(render(rows, visits))
