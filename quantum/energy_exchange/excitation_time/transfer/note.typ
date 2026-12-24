#set document(title: "An early pulse from forward change | Hajduch’s theory", author: "Relative Infinity Project")
#let ink = rgb("#172f45")
#let teal = rgb("#00675f")
#let rust = rgb("#b4461d")
#let faint = rgb("#eaf5f2")
#let linecolor = rgb("#cedce1")
#let sans = "Noto Sans"
#let serif = "Noto Serif"
#let small(body) = text(font: sans, size: 9.3pt, fill: ink, body)
#set page(paper: "a4", margin: (x: 20mm, top: 21mm, bottom: 20mm),
  header: context [
    #set text(font: sans, size: 8.5pt, fill: teal, weight: "bold", tracking: 0.6pt)
    HAJDUCH’S THEORY #h(1fr) RELATIVE INFINITY PROJECT  /  QUANTUM OPTICS
    #v(3pt)
    #line(length: 100%, stroke: .65pt + teal)
  ],
  footer: context [
    #line(length: 100%, stroke: .5pt + linecolor)
    #v(1pt)
    #small[Research note  /  18 December 2026  #h(1fr)  Working draft    ·    #counter(page).display("1 / 1", both: true)]
  ]
)
#set text(font: serif, size: 11pt, fill: ink, lang: "en")
#set par(leading: .72em, spacing: .9em)
#let title(s) = block(above: 0pt, below: 12pt)[#text(font: sans, size: 24pt, weight: "bold", tracking: -.5pt, s)]
#let head(s) = block(above: 12pt, below: 6pt)[#text(font: sans, size: 13pt, fill: teal, weight: "bold", s)]
#let highlight(s) = block(width: 100%, inset: (x: 13pt, y: 10pt), fill: faint, radius: 3pt)[#s]
#let tag(s) = text(font: sans, size: 9.2pt, weight: "bold", fill: teal, s)

#title[An early pulse from forward change]
#text(size: 13pt, fill: teal)[Can a detector see a pulse arrive early if every change in the reflecting material depends only on the present and the past?]

Yes. The leading part of the pulse starts driving the material before the peak arrives. The reflected field combines a prompt wave with a wave emitted by the material. When they cancel more strongly on the trailing side, the peak moves earlier. A new signal still has to reach the material before it can affect the output.

#grid(columns: (1fr, 1fr), gutter: 12pt,
  block(fill: faint, inset: 11pt, radius: 3pt)[
    #tag[PHYSICAL RECORD] \
    An incoming wave drives two local amplitudes. The model tracks reflection, storage and loss at every step. The stored amount is never negative.
  ],
  block(fill: rgb("#f2f4f8"), inset: 11pt, radius: 3pt)[
    #tag[OBSERVER RECORD] \
    The detector compares the reflected pulse with a reference. A peak, a centre of energy and a phase slope can give different answers for the same pulse.
  ])
#head[Where does the time difference appear?]
For the 7.6057 GHz example, the model assigns 17% of the incoming signal energy to reflection. That part has an early centre. Including the effective loss term gives a positive average delay, equal to the integrated storage per unit of incident energy.

#highlight[
  #set text(font: sans, size: 10pt)
  #grid(columns: (1fr, 1fr, 1fr), gutter: 5pt,
    [Reflection #linebreak() #text(size: 17pt, fill: rust, weight: "bold")[−18.98 ns]],
    [Effective loss #linebreak() #text(size: 17pt, weight: "bold")[+13.46 ns]],
    [Weighted mean #linebreak() #text(size: 17pt, fill: teal, weight: "bold")[+7.94 ns]])
]
#small[All three numbers are model centroids. Effective loss includes dephasing. The experiment measured the reflected pulse. It did not time every possible output.]

#head[Four measurements and the prediction from spectroscopy]
#block[
  #set text(font: sans, size: 10pt)
  #table(columns: (1.45fr, 1fr, 1fr, 1.05fr), align: (left, right, right, right),
    stroke: (x: none, y: .45pt + linecolor), inset: (x: 5pt, y: 4pt),
    fill: (x,y) => if y == 0 {faint} else if y == 1 {rgb("#fff2e9")},
    [Control], [Reported shift], [Model peak], [Data − model],
    [1  /  7.799 GHz], [+18 ± 1 ns], [+22.15 ns], [−4.15 ns],
    [1  /  7.6057 GHz], [−14 ± 4 ns], [−18.60 ns], [+4.60 ns],
    [2  /  −152.1 dBm], [+269 ± 1 ns], [+264.41 ns], [+4.59 ns],
    [2  /  −138.1 dBm], [−72 ± 49 ns], [−129.98 ns], [+57.98 ns])
]
The linear model reproduces all 26 directions in Device 2’s power scan, including the last two rows. Its root mean square error is 83 ns. In Device 1, all 3,734 admissible samples in a broad rate scan miss the first row by more than two printed widths.

#head[What still needs explaining]
Allowing for the probe’s finite strength and calibrating power on reflection magnitude brings the timing error to *60 ns*. It is 213 ns for the two settings with almost no reflection and 12 ns for the other 24. Both difficult cases stay in the overall score. The next check is how the detector reads pulses with two peaks.

#small[*Interpretation.* This version of Hajduch’s theory uses the same coherent response as conventional linear optics. It shows how forward change can produce either sign. The residuals and the physical origin of the response remain open.]

#small[*Measurements*  #link("https://doi.org/10.1103/fkzb-fxv4")[Cheng et al., Physical Review Letters (2025)] · #link("https://arxiv.org/pdf/2409.07731v1")[Figs. 2f, 3e–f and Table S1]]
