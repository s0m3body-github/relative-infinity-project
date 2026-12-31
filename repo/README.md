# Project documentation

[Research programme](../research.md) · [Current handoff](continuity/README.md#current-research) · [Catalogue](publication/catalog.md) · [Study controls](study-guide.md) · [Reproduction guide](../simulator/lab/README.md)

Run `python3 -S repo/publication/check_links.py` from the root to check inline links to local files in the main guides and catalogue. To check a specific guide, pass its path. Run the same check in the publication checkout before pushing.

## Rebuild the public documents

For [The Vanishing Signal](publication/vanishing-signal/README.md), follow the [reproduction guide](publication/vanishing-signal/record.md#reproduce-the-article) to verify the readings and rebuild the four diagrams and [seven-page PDF](publication/vanishing-signal/The-Vanishing-Signal.pdf). The [31 December release](https://github.com/s0m3body-github/relative-infinity-project/releases/tag/v2026.12.31) includes the offline experiment and both illustrated archives. The tag preserves the first cover.

The [Extended Clocks article](../cosmology/emergent/extended-clocks/README.md), [paper source](../cosmology/emergent/extended-clocks/paper.typ) and [reproduction record](../cosmology/emergent/extended-clocks/record.md#reproduction) live with the experiments. The original issue is marked by `v2026.12.24`. The current article includes the web layout corrections.

The current introduction and QED brief are printed from Markdown. The simulator report is a two-page Typst brief. Use Pandoc 3.9 and Typst 0.14.2 from the project root.

```sh
mkdir -p build/print
pandoc --to typst --wrap=none --template=repo/print.typ -V body-size=12pt -M edition=2026-12-25 -M "print-title=An earlier five-dimensional model" foundations/five_dimensional_model/hajduch_in_plain_words.md -o build/print/plain.typ
typst compile --root . build/print/plain.typ build/print/earlier-model.pdf
pandoc --to typst --wrap=none --template=repo/print.typ -V body-size=10.7pt -M edition=2026-12-03 -M "print-title=Hajduch and quantum electrodynamics" quantum/electromagnetism/hajduch_qed.md -o build/print/qed.typ
typst compile --root . build/print/qed.typ quantum/electromagnetism/Hajduch_and_QED.pdf
typst compile --root . simulator/brief.typ simulator/Hajduch_Executable_Theory.pdf
```

## Earlier editions

| Edition | Documents |
| --- | --- |
| November | [Plain words, 30 November](../foundations/five_dimensional_model/editions/2026-11-30.pdf) · [QED, 28 November](../quantum/electromagnetism/editions/2026-11-28.pdf) · [Simulator, 29 November](../simulator/editions/2026-11-29.pdf) |
| 2 December, hydrogen | [Plain words](../foundations/five_dimensional_model/editions/2026-12-02-hydrogen.pdf) · [QED](../quantum/electromagnetism/editions/2026-12-02-collision.pdf) · [Simulator](../simulator/editions/2026-12-02-hydrogen.pdf) |
| 2 December, flights, eclipse and rotating source | [Flights and eclipse](../foundations/five_dimensional_model/editions/2026-12-02-clocks-eclipse.pdf) · [Rotating source](../foundations/five_dimensional_model/editions/2026-12-02-rotor.pdf) · [Simulator](../simulator/editions/2026-12-02-rotor.pdf) |
| 3 December, falling clock and fixed rods | [Falling clock](../foundations/five_dimensional_model/editions/2026-12-03-falling-clock.pdf) · [Joint-action test](../foundations/five_dimensional_model/editions/2026-12-03-exchange-action.pdf) · [Signed-angle result](../foundations/five_dimensional_model/editions/2026-12-03-signed-angle.pdf) · [Simulator](../simulator/editions/2026-12-03-clock-comparison.pdf) |
| 3 December, stationary and relaxed contact clock | [Plain words](../foundations/five_dimensional_model/editions/2026-12-03-contact-clock.pdf) · [Simulator](../simulator/editions/2026-12-03-contact-clock.pdf) |

Individual research papers and release archives document their own issue dates and preparations. The catalogue links each to its current study guide. [Papers and companion files](publication/catalog.md#papers) · [Source and measurement audit](../simulator/register-audit.md)
