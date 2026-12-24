#set document(title:"Which way does a quantum of energy move?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:20mm,top:18mm,bottom:18mm),footer:context text(size:9pt,fill:rgb("#486564"))[Relative Infinity Project #h(1fr) Local exchange · #counter(page).display()])
#set text(font:"Libertinus Serif",size:11.8pt,fill:rgb("#20363a"))
#set par(leading:.55em)
#show heading.where(level:1): it => block(below:7pt,text(font:"Noto Sans",size:22pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:7pt,below:4pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#206e69"),it.body))
#show link: set text(fill:rgb("#246a67"))
= Which way does a quantum of energy move?
#text(size:10pt)[Testing Hajduch’s proposed computational budget with two published experiments]

Imagine that two systems each hold half an excitation on average. A quarter of an exchange cycle later, all the energy can be on the left or all of it on the right. Both outcomes follow from the same coupling and initial energy shares. The difference is the relative phase that determines the direction of the current.

== A local budget with measurable terms
Let $z=p_A-p_B$ be the population imbalance of two resonant systems sharing one excitation, and $y=2 op("Im") rho_(A B)$ the phase-sensitive component of their joint state in a convention where the coupling is real. Each photon carries $h nu$ joules. A co-moving reference counts $C$ cycles at frequency $nu_"ref"$. If the exchange oscillates at $F$ cycles/s, the current into B per reference cycle and its bound are
$ J = (dif E_B)/(dif C) = pi h nu (F/nu_"ref") y, quad
 z^2 + (J/(pi h nu F/nu_"ref"))^2 <= 1. $
This follows from ordinary coherent coupling and positivity of the state. It gives the maximum possible flow for a given energy imbalance. The sign still requires phase information. A common clock multiplier cancels in the frequency ratio.

== Does sharing consume extra capacity?
We compared uniform phase advance with a rule that charges twice as many reference cycles for the same small advance when the energy is equally shared. Both laws were allowed the same five calibration parameters, including oscillation frequency and readout contrast. The new rule makes a distinct prediction for the shape of the swap. Calibration used half the acquisition blocks at half the measured durations. The table scores the remaining blocks at omitted durations from the published Valadares transmon record.

#table(columns:(1.4fr,1fr,1.3fr,1.35fr),align:center,inset:6pt,stroke:.5pt+rgb("#bfd0cf"),
[Held-out durations],[Uniform phase],[Double cost at equal sharing],[Best monotone fit to test data],
[Interleaved],[0.0239],[0.0326],[0.1975],
[All later durations],[0.0276],[0.0353],[0.1596])

Entries are RMS errors in excited-state readout fraction. The extra cost increased error in every held-out acquisition block in each split. Allowing a weaker cost to be chosen on the calibration data gave no predictive improvement. A monotone population model misses repeated reversals even when it can choose its best curve on the test points. Finite pulse edges, background drift and detector response still limit how precisely the intrinsic law can be inferred.

#pagebreak()
= What survives transfer to a second qubit?
Sillanpää, Park and Simmonds prepared a superposition on qubit A, passed it through a microwave cavity to qubit B, then waited before applying a final half pulse. Varying the delay changes the receiver signal if the transferred phase survives. A channel that erases coherence between zero and one excitation still preserves a single-excitation swap, but predicts a flat Ramsey signal under ideal analysis.

#align(center,image("results/phase_current.svg",width:100%))
#text(size:9.2pt)[Top: held-out Valadares shots and residuals for the two sharing laws. Bottom left: one Sillanpää receiver trace with the calibration ending at the vertical line. Its vertical offset comes from the publication. Bottom right: measured frequency minus applied detuning for every experimental marker.]

The fourteen measured fringe rates span 24.6 to 246.6 MHz. The direct prediction that fringe frequency equals the magnitude of the applied detuning has an RMS error of 2.84 MHz. All fourteen fall below the nominal prediction. Forecasting the full late-time waveform is harder. The phase model beats a constant on two of four traces, with pooled errors of 0.0306 and 0.0323 respectively. The paper gives no individual marker uncertainties.

Hajduch’s model can use a signed, phase-sensitive energy current as a local matter law. The tested extra cost for equal sharing adds complexity without improving the forecasts. A universal link to movement or gravitational concentration would require an independently specified change in a measurable ratio of local processes. These experiments test the matter dynamics at fixed laboratory conditions.

#text(size:9pt)[Primary measurements: Valadares et al., #link("https://doi.org/10.1038/s41467-024-50201-7")[Nature Communications 15, 5816 (2024)], Fig. 3a. Sillanpää, Park and Simmonds, #link("https://doi.org/10.1038/nature06124")[Nature 449, 438–442 (2007)], Fig. 4. The companion study includes counts, digitized traces, model definitions and code.]
