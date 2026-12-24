#set document(title:"How fast does one quantum move?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:20mm,top:21mm,bottom:20mm),footer:context text(size:9pt,fill:rgb("#496260"))[Relative Infinity Project #h(1fr) Local energy exchange · #counter(page).display()])
#set text(font:"Libertinus Serif",size:12.3pt,fill:rgb("#213738"))
#set par(leading:.7em)
#show heading.where(level:1): it => block(below:8pt,text(font:"Noto Sans",size:22pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:9pt,below:4pt,text(font:"Noto Sans",size:14pt,fill:rgb("#206767"),weight:"semibold",it.body))
#show link: set text(fill:rgb("#206767"))
= How fast does one quantum move?
#text(size:10pt)[A test using archived experiments · Hajduch’s local process programme]

A matter excitation and a microwave mode can trade one quantum while a local oscillator counts cycles. Two published experiments let us ask how long the transfer takes and how much excitation reaches the mode. Both questions matter if energy transformations are to give Hajduch’s computational term a measurable meaning.

== One photon duration predicts fourteen more
Hofheinz and colleagues measured the pulse duration that maximizes transfer at each photon number. Their supplement records how they swept detuning, found resonance and corrected the pulse edges. We read all fifteen measured points. Calibrating only on the one-photon duration of 24.05 ns, the law $tau_n=tau_1/sqrt(n)$ predicted the other fourteen with a root-mean-square difference of *0.29 ns*. At fifteen photons it gave 6.21 ns, against 6.01 ns observed. The figure gives no individual uncertainties on the optimized durations. These are measurements from the 2009 campaign. The earlier 2008 campaign had a different coupling. #link("https://web.physics.ucsb.edu/~martinisgroup/papers/Hofheinz2009supp.pdf")[Hofheinz et al., supplementary Fig. S2]

== A measured response during the pulse
Valadares and colleagues used the transmon itself to follow the frequency change during an example flux step. They also published individual readouts from an experiment that varied both detuning and pulse duration. We recovered the plotted sweep from 7.30 million threshold classifications, retaining acquisition blocks to check repeatability. From the pulse-response cut we recover an approximately 105 MHz excursion. Its 10–90% rise is about 12 ns on the interpolated cut, with a 16 ns spectroscopy probe. This gives the scale of an edge effect; the pulse waveform at each individual swap setting is still uncertain. #link("https://doi.org/10.1038/s41467-024-50201-7")[Valadares et al.] · #link("https://github.com/Qcrew/Valadares-NC-ODT")[Experimental archive]

#image("results/transfer.svg",width:100%,alt:"Calibrated number-dependent pulse durations, and measured versus predicted rates and contrasts on a detuning sweep.")
#text(size:10pt)[The first panel uses the 2009 one-photon duration. The two panels on the right use a single central calibration in the 2024 sweep. Contrast is a fraction of the qubit readout range.]

#pagebreak()
= Fast oscillations can transfer less energy

The elementary two-state exchange law makes two linked predictions. If the matched systems oscillate at frequency $F_0$ and their frequencies are separated by $delta$, the population oscillates at $F=sqrt(F_0^2+delta^2)$. The maximum transferable fraction is $(F_0/F)^2$. Increasing the mismatch can therefore increase the oscillation rate while reducing the energy delivered per cycle.

We calibrated the frequency and readout contrast on the central trace at nominal resonance. They were 13.26 MHz and 0.651. We predicted both quantities across the other sixty settings between −20 and +20 MHz, assigning detuning by interpolation between the three displayed axis ticks. Readout phase, background and modulation were estimated from the observed traces. The central-frequency estimate agrees with the team’s estimate from the same vacuum oscillations.

#table(columns:(1.0fr,1.3fr,1.3fr,1.1fr,1.2fr),stroke:.5pt+rgb("#c2d3d3"),inset:5pt,
[*Detuning*],[*Observed rate*],[*Predicted rate*],[*Observed contrast*],[*Predicted contrast*],
[−20 MHz],[23.26 MHz],[24.00 MHz],[0.114],[0.199],
[+20 MHz],[26.15 MHz],[24.00 MHz],[0.215],[0.199])

The frequency RMS error is 0.93 MHz, against 5.86 MHz if the frequency is held constant. For contrast the errors are 0.058 and 0.310. A straight-line detuning calibration using only the outer tick labels increases the frequency error to 1.14 MHz. The asymmetry persists as a limitation of the symmetric prediction. Repeatability, detuning calibration and the assumed pulse and readout response contribute different uncertainties.

== Where did the excitation go?
The same team measured the cavity after preparation. It reported overlaps with the one- and two-photon targets of 91.1% and 66.6% using Wigner tomography. A second readout method gave 82.8% and 62.8%. These are the authors’ state estimates. They distinguish the frequency of population oscillation from successful preparation of the destination state. #link("https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41467-024-50201-7/MediaObjects/41467_2024_50201_MOESM1_ESM.pdf")[Supplementary fidelity analysis]

For Hajduch the measured quantities are cycles per transfer and energy delivered. The data support using a common exchange interaction for this regime. They leave the original 2008 pulse mismatch unresolved. Testing an extra gravitational coupling would require an existing measurement in which gravitational conditions vary and a local ratio remains observable after common clock slowing cancels.
