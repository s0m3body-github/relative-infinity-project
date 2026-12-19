#set document(title: "Forward change and a negative reading | Hajduch’s theory", author: "Relative Infinity Project")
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
#let data(..cells) = {
  set text(font: sans, size: 10pt)
  table(columns: (1.1fr, .8fr, 1.65fr, 1fr, .95fr, .85fr), align: (left, right, right, right, right, right),
    stroke: (x: none, y: .45pt + linecolor), inset: (x: 5pt, y: 4pt),
    fill: (x,y) => if y == 0 {faint} else if y == 5 {rgb("#fff2e9")}, ..cells)
}

#title[Forward change and a negative reading]
#text(size: 13.8pt, fill: teal)[Can a cloud of atoms give a negative excitation time while every physical process proceeds forward?]

Yes. A pulse excites atoms, the atoms emit light, and a detector records what emerges. The sign appears when we ask how the probe responds on runs where the signal gets through.

#head[What the experiment measured]
Angulo and colleagues sent pulses through cold rubidium and used a second beam as a weak probe. They compared the probe’s phase on shots with and without a later signal click. They integrated that difference and divided by a positive calibration measured per incident photon. For the longest pulse the ratio was *−0.82 ± 0.31*. For a short pulse it was *+0.54 ± 0.28* [1].

#head[Two descriptions of the same experiment]
#grid(columns: (1fr, 1fr), gutter: 15pt,
  block(fill: faint, inset: 12pt, radius: 3pt)[
    #tag[GLOBAL  /  WHAT CHANGES] \
    The incoming wave exchanges excitation with each region. Each stores a nonnegative amount and can return a wave with a definite phase. We retain all the outgoing light, including light scattered to the sides.
  ],
  block(fill: rgb("#f2f4f8"), inset: 12pt, radius: 3pt)[
    #tag[OBSERVER  /  WHAT IS READ] \
    We sort the final records by exit. The transmitted field combines light that passed directly with light returned by atoms. Those contributions can cancel. A small change in the atoms then moves the selected probe reading the other way.
  ]
)

#head[Where the minus sign comes from]
Imagine a direct wave of amplitude 2 and a returning wave of amplitude −1. Their sum is 1. The waves are indistinguishable at the exit, so their amplitudes combine before a detector counts events. A small turn of the returning wave tips the sum the other way.

#image("phasor.svg", width: 100%)
#small[Read the arrows as waves in the complex plane. Turning the leftward return counterclockwise tips the rightward sum clockwise. The angle is exaggerated for clarity.]

#highlight[
  #tag[THE CLOCK AND THE METER ANSWER DIFFERENT QUESTIONS] \
  A clock counts completed changes. A weak meter measures how a selected output responds to a small change. Its scale can be calibrated in seconds. A negative reading requires neither a clock losing ticks nor a signal reaching into the past.
]

#small[This realization of Hajduch’s two descriptions uses standard quantum interference and detector probabilities [2]. The experiment leaves open whether time is a fundamental dimension.]
#pagebreak()
#title[One rule, seven pulse settings]
The table compares the signed response divided by the unselected response in the same time window. Pulse width is the root mean square duration. Optical depth (OD) describes how strongly the cloud attenuates resonant light. We used the experimental windows and the same 26 ns atomic lifetime throughout.

#data(
  [*Width*], [*OD*], [*Measured*], [*Forward*], [*Ref. [1]*], [*Error*],
  [10 ns], [2.2], [−0.114 ± 0.308], [+0.139], [+0.139], [−0.82],
  [10 ns], [4.0], [+0.539 ± 0.279], [+0.453], [+0.449], [+0.31],
  [18 ns], [2.1], [−0.112 ± 0.307], [−0.168], [−0.165], [+0.18],
  [18 ns], [3.9], [+0.293 ± 0.147], [+0.236], [+0.220], [+0.39],
  [27 ns], [1.8], [−1.141 ± 0.222], [−0.687], [−0.680], [−2.05],
  [27 ns], [4.1], [−0.419 ± 0.278], [−0.100], [−0.112], [−1.15],
  [36 ns], [3.1], [−0.820 ± 0.306], [−0.838], [−0.829], [+0.06],
)
#small[Measurements and finite-window reference values come from the preprint’s Fig. 3 [1]. Digits allow reproduction of the graph reading. Error is measured minus forward, divided by the reported standard error. The highlighted row is the largest miss. The two 27 ns readings are both more negative than either prediction.]

#head[The long pulse, before and after selection]
#image("trace.svg", width: 100%)
#small[Dots show the selected phase with standard errors from Fig. 2g [1]. The #text(fill: rust, weight: "bold")[solid line] is the calculated selected response. The #text(fill: teal, weight: "bold")[dashed line] is the calculated unselected response. Both share the measured unselected peak calibration. Shading marks the integration window. The relative time axis uses the pulse centre as zero.]

#head[The same pulse observed two ways]
At a nominal 10 ns and OD 4, the earlier experiment fitted a peak [3]. Using one simulated pulse, a fit to the unselected shape with a cubic background gives *+0.637* against *+0.77 ± 0.16*. Integrating over the later experiment’s window gives *+0.453* against *+0.54 ± 0.28*. The earlier fit is approximate. The two experiments used different probe settings.

#head[What still needs checking]
Integrating interpolated phase samples reproduces six reported ratios within 0.005. For 36 ns it gives −0.951 versus −0.820. We retain the paper’s value for scoring. We lack the shot records and full covariance needed to resolve this difference.

#small[When the signal bypassed the cloud the authors obtained +0.43 ± 0.23 [1, supplement]. This control flags possible systematic error. Its conditions differ from the main run. We applied no background correction. The 252 trace samples share the data behind the seven ratios.]
#pagebreak()
#title[How the simulation works]
#head[A clock made from a sequence of exchanges]
A reference pulse supplies a succession of input samples. Tick number orders events. The calibration $Delta = 0.25$ ns per tick converts this sequence into laboratory units. A wave visits 256 regions in order, using a local index measured relative to free propagation. Each region has one initially empty excitation amplitude $a$. The incoming signal $x$ is Gaussian with unit total intensity. An independent side input starts empty.

For $N$ regions, set $r = sqrt("OD"/(4N))$, $s = sqrt(1-r^2)$, $d = exp(-Delta / (52 "ns"))$ and $l = sqrt(1-d^2)$. The factor 52 ns converts population lifetime into amplitude lifetime. Form the part of the wave that couples to the atom, $b = r x$. A small rotation $R$ tags stored excitation during the chosen window. One local exchange gives

$ a_"next" = d R a + l b, quad b' = d b - l R a, $
$ x_"next region" = r b' + s^2 x, quad x_"side" = s b' - s r x. $

The rotations conserve total squared amplitude. Every occupied tick contributes $Delta |a|^2 >= 0$ to the unselected excitation integral. The rule assumes linear resonant response, coherent forward emission and distinct side channels. It needs no future detector information.

#head[What a signed meter does]
Each amplitude has two real pointer components $(u,v)$, initially aligned with the first axis. During the gate the pointer rotates by $g$ times the tick’s overlap with the gate. The final analyzer records two probabilities proportional to $(u+v)^2/2$ and $(u-v)^2/2$. Add these over the chosen exit records to obtain $P_+$ and $P_-$. The weak reading is

$ W = (P_+ - P_-)/(2 g (P_+ + P_-)). $

#highlight[
  #tag[36 NS  /  SIMULATED TRANSMISSION] \
  With $g = 10^(-5)$ radians per ns the two joint probabilities are *0.06311758* and *0.06316031*. The transmitted reading is *−16.92 ns*. Side exits give *+25.55 ns*. Pooling all records gives *+20.18 ns*. The ratio is *−0.838*. These are predictions of an equivalent weak pointer, separate from the apparatus’s measured probe phases.
]

#head[Why this models a weak phase probe]
To first order, tagging a stored amplitude puts a small copy in the second component. The analyzer difference measures its interference with the original field. This gives the real weak value of excitation for an ideal probe [2]. The experiment estimates that quantity from a click-conditioned optical phase. The code assumes this correspondence and omits the detailed detector electronics.

#small[An independent derivative calculation agrees within 0.0000002 in the ratios. Doubling the number of regions and halving the tick changes each ratio by less than 0.004. These checks address numerical sensitivity. The tick size is a simulation choice. The physical approach assumes the phase and detection laws and does not derive them from finite capacity.]

#head[Sources and reproduction]
#small[
  [1] D. Angulo et al., #link("https://doi.org/10.1103/gjfq-k9dv")[Phys. Rev. Lett. 136, 153601 (2026)]. #link("https://arxiv.org/abs/2409.03680")[Figures, methods and controls]. \
  [2] K. Thompson et al., #link("https://arxiv.org/abs/2310.00432")[Atomic excitation time, weak values and group delay]. \
  [3] J. Sinclair et al., #link("https://doi.org/10.1103/PRXQuantum.3.010314")[PRX Quantum 3, 010314 (2022)], Figs. 2–3. \
  Project study #raw("quantum/energy_exchange/excitation_time")  ·  revision #raw("de80945")
]
