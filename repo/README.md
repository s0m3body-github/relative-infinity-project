# Project documentation

The working sources live with the experiments. Start with the short account for readers, the physical inputs for researchers or the current task for a follow-up session. [Hajduch in plain words](../foundations/five_dimensional_model/hajduch_in_plain_words.md) · [Study and publication catalogue](publication/catalog.md) · [Session handoff](continuity/README.md) · [Instructions by study](study-guide.md)

## Rebuild the public documents

The current introduction and QED brief are printed from Markdown. The simulator report is a two-page Typst brief. Use Pandoc 3.9 and Typst 0.14.2 from the project root.

```sh
mkdir -p build/print
pandoc --to typst --wrap=none --template=repo/print.typ -V body-size=12pt -M edition=2026-12-03 -M "print-title=Hajduch’s five-dimensional universe" foundations/five_dimensional_model/hajduch_in_plain_words.md -o build/print/plain.typ
typst compile --root . build/print/plain.typ foundations/five_dimensional_model/Hajduch_in_Plain_Words.pdf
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

Individual research papers and release archives document their own issue dates and preparations. The catalogue links each to its current study guide. [Papers and companion files](publication/catalog.md#papers) · [Verified GitHub snapshot](continuity/github.md#published-snapshot)
