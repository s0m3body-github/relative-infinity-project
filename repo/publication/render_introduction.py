"""Print the author's Markdown introduction with references available on GitHub."""

import argparse
from datetime import date
from pathlib import Path
import re
import subprocess
from urllib.parse import urlsplit


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "foundations/five_dimensional_model/hajduch_in_plain_words.md"
GITHUB = "https://github.com/s0m3body-github/relative-infinity-project/blob/main/"
NEWS = "repo/publication/2026-12-03-clock-and-gravity.md"
PUBLIC_REFERENCES = {
    "../../gravity/rotating_source/README.md": NEWS + "#saturn-and-cassini",
    "../../gravity/orbits/linear_tide/README.md": NEWS + "#saturn-and-cassini",
    "../local_dynamics/free_clock/README.md": NEWS + "#a-clock-with-mass-added",
    "../local_dynamics/free_clock/field.md": NEWS + "#a-clock-with-mass-added",
    "../local_dynamics/free_clock/exchange_action.md": NEWS + "#a-clock-with-mass-added",
    "../../gravity/spatial_cell_test/refinement/README.md": NEWS + "#what-the-echo-measures",
    "../../gravity/tungsten_phase/clouds.md": NEWS + "#atoms-near-tungsten",
}
LINK = r"\[([^\]\n]+)\]\(([^)\n]+)\)"
REFERENCES = re.compile(r" +(?:" + LINK + r")(?: · " + LINK + r")*$", re.MULTILINE)


def public_references(match):
    links = []
    for label, target in re.findall(LINK, match.group()):
        if target in PUBLIC_REFERENCES:
            target = GITHUB + PUBLIC_REFERENCES[target]
        elif urlsplit(target).scheme not in {"https", "http"}:
            continue
        links.append(f"[{label}]({target})")
    return " " + " · ".join(links) if links else ""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE,
                        help="Markdown introduction or saved publication edition")
    parser.add_argument("--date", type=date.fromisoformat, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--pandoc", default="pandoc")
    args = parser.parse_args()

    markdown = REFERENCES.sub(public_references, args.source.read_text())
    for _, target in re.findall(LINK, markdown):
        if urlsplit(target).scheme not in {"https", "http"}:
            raise ValueError(f"Unresolved public reference: {target}")
    markdown = markdown.rstrip() + f" [Measurement table and experimental sources]({GITHUB}simulator/measurement-results.md)\n"
    body = subprocess.run(
        [args.pandoc, "--from=markdown", "--to=typst", "--wrap=none"],
        input=markdown, text=True, capture_output=True, check=True,
    ).stdout
    header = f"""#set document(title: "Hajduch's five-dimensional universe", author: "Relative Infinity Project", date: datetime(year: {args.date.year}, month: {args.date.month}, day: {args.date.day}))
#set page(paper: "a4", margin: (x: 20mm, top: 17mm, bottom: 17mm), footer: context text(size: 8.5pt, fill: rgb("#48616a"))[Relative Infinity Project #h(1fr) {args.date.isoformat()} #h(12pt) #counter(page).display()])
#set text(font: "Libertinus Serif", size: 12pt, fill: rgb("#1e3036"), lang: "en")
#set par(leading: 0.4em, spacing: 0.54em)
#show heading.where(level: 1): set text(font: "Noto Sans", size: 21pt)
#show heading.where(level: 2): set text(font: "Noto Sans", size: 13pt, fill: rgb("#175e61"))
#show heading: set block(above: 0.85em, below: 0.38em)
#show link: set text(fill: rgb("#175e61"))
"""
    args.out.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["typst", "compile", "-", str(args.out)], input=header + body, text=True, check=True)


if __name__ == "__main__":
    main()
