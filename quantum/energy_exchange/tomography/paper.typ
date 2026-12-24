#set document(title: "How much energy reaches the cavity?", author:"Relative Infinity Project")
#set page(paper:"a4", margin:(x:20mm, top:18mm, bottom:19mm), footer:context text(size:9pt, fill:rgb("#385d62"))[Relative Infinity Project #h(1fr) Cavity energy · #counter(page).display()])
#set text(font:"Libertinus Serif",size:11.4pt,fill:rgb("#1e343d"))
#set par(leading:.55em)
#show heading.where(level:1): it => block(below:7pt,text(font:"Noto Sans",size:22pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:8pt,below:3pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#17736b"),it.body))
#show link: set text(fill:rgb("#17676a"))
#let overlaps=csv("results/overlaps.csv",row-type:dictionary)
#let pops=csv("results/populations.csv",row-type:dictionary)
#let forecasts=csv("results/pulse_predictions.csv",row-type:dictionary)
#let sens=csv("results/sensitivity.csv",row-type:dictionary)
#let pick(rows,method,n)=rows.find(r=> r.method==method and r.target==str(n))
#let fmt(x)=str(calc.round(float(x),digits:3))
#let measure(rows,method,n,key)=fmt(pick(rows,method,n).at(key))
#let row(n)=([#n], [#fmt(forecasts.at(n - 1).p_target)], [#measure(overlaps,"Wigner",n,"finite_map_overlap")], [#measure(overlaps,"characteristic",n,"finite_map_overlap")])
= How much energy reaches the cavity?
#text(size:10pt, fill:rgb("#385d62"))[Hajduch’s local energy-transformation proposal · Comparison with published measurements]

A microwave excitation can move back and forth between a transmon and a cavity. Counting the oscillations measures the rate of exchange. Reading the cavity after the coupling pulse measures what arrived. Valadares and colleagues released both records. We used their transmon sweep to fix the coupling, then used two separate cavity readouts to test the predicted photon populations.

#table(columns:(1fr,1.25fr,1.2fr,1.35fr),align:center,stroke:.45pt+rgb("#bfd0cf"),inset:5pt,
[Target photons],[Pulse prediction $p_j$],[Wigner overlap],[Characteristic overlap],..row(1),..row(2))

The first column of probabilities assumes ideal excitation and square pulses using the paper’s approximate durations. Each measured column integrates a calibrated phase-space map against the target. Both estimates fall below the two-photon prediction, by 10.3 and 14.1 percentage points. No pulse times or efficiency parameters were fitted to these maps.

#align(center,image("results/cavity_profiles.svg",width:93%))
#text(size:9.2pt)[Dots show radial averages of the archived map pixels. Lines give the independent square-pulse forecast and a fit restricted to the allowed levels in an ideal preparation. Each panel uses its own vacuum displacement calibration. The plotted radius uses the instrument grid before this conversion.]

The difference between an overlap and a population fit matters here. For two photons the Wigner overlap is 0.665. Forcing the entire distribution to occupy levels zero through two raises the fitted target probability to 0.790, close to the pulse prediction. That agreement depends on the constraint imposed in the fit.

#pagebreak()
= What the records establish
== One frequency, two preparations
The resonant transmon oscillation gives $F_0 = 13.2595$ MHz, with a block standard error of 0.0210 MHz. On resonance the probability of moving the $j$th excitation is $q_j = sin^2(pi F_0 sqrt(j) t_j)$. Taking the reported 30 ns and 50 ns total literally gives swap intervals of 30 and 20 ns. With a full qubit flip before each swap and an initially empty cavity, the one-photon probability is $q_1$. The two-photon sequence gives probabilities $(1-q_1, q_1(1-q_2), q_1q_2)$ in levels zero, one and two. Their energy-weighted sum is $q_1(1+q_2)$ photons.

The measured phase of the resonant transmon trace shifts its fitted first oscillatory minimum from 37.71 to 31.49 ns. Interpreting that phase as 6.21 ns of extra resonant evolution in *each* preparation pulse changes the predicted two-photon probability from #fmt(forecasts.at(1).p_target) to #fmt(forecasts.at(3).p_target). Transferring an edge phase between doublets is an added assumption. The archive does not establish the effective pulse area for each tomography sequence.

== Mean energy requires a population model
Each stored photon carries $h nu_c$ at 5.740 GHz, or $3.803 times 10^(-24)$ J. We fitted all quarter-turn-averaged grid points with nonnegative populations summing to one. The main fit assumes the prepared cavity can contain at most the target photon number. The table gives mean energy above vacuum in units of one photon.

#let erow(n)=([#n], [#fmt(forecasts.at(n - 1).mean_n)], [#measure(pops,"Wigner",n,"mean_n") ± #measure(pops,"Wigner",n,"mean_block_se")], [#measure(pops,"characteristic",n,"mean_n") ± #measure(pops,"characteristic",n,"mean_block_se")])
#table(columns:(1fr,1fr,1.4fr,1.4fr),align:center,stroke:.45pt+rgb("#bfd0cf"),inset:5pt,[Target photons],[Prediction],[Wigner fit],[Characteristic fit],..erow(1),..erow(2))

Errors describe acquisition-block variability. Gain calibration, pulse shape, preparation errors and photon-number support carry separate uncertainties. For the two-photon target, allowing a diagonal distribution through level five changes the reconstructed Wigner mean to #fmt(sens.find(r=>r.method=="Wigner" and r.target=="2" and r.variant=="diagonal_to_five").mean_n) and the characteristic mean to #fmt(sens.find(r=>r.method=="characteristic" and r.target=="2" and r.variant=="diagonal_to_five").mean_n). At zero displacement the two-photon characteristic map gives 0.863 ± 0.015, where every normalized state gives 1. Readout calibration therefore matters even before assigning a photon cutoff.

== Consequence for the computational term
The data support a local distinction between the rate of an exchange and the energy retained at its destination. Pulse phase, initial state and readout response matter for the second quantity. Any small population ε at a very high level $N$ changes each bounded tomography signal by at most $2epsilon$, while its mean energy contribution grows as $epsilon N h nu_c$. This comparison supplies no upper energy certificate without a tail law and provides no measurement of a gravitational or velocity dependence. The standard quantum coupling already gives the benchmark used here.

#text(size:9pt)[Valadares et al., #link("https://doi.org/10.1038/s41467-024-50201-7")[Nature Communications 15, 5816 (2024)], Fig. 3 and Supplementary Note 4. #link("https://github.com/Qcrew/Valadares-NC-ODT/tree/1e20cfe7f090b13a0b8571629b83691987da8171/fig3")[Public Fig. 3 shots and calibration programs]. The companion README records the reduction, assumptions, sensitivity tests and reproduction commands.]
