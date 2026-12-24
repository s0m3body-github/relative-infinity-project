#set document(title: "Can two local clocks reveal a shared process budget?", author: "Relative Infinity Project")
#set page(paper: "a4", margin: (x: 21mm, top: 18mm, bottom: 19mm), numbering: "1")
#set text(font: "Libertinus Serif", size: 11.5pt, fill: rgb("#192c36"))
#set par(leading: 0.56em, spacing: 0.89em)
#let teal = rgb("#165670")
#let kicker(body) = text(font: "DejaVu Sans", size: 9pt, weight: "bold", fill: teal, body)
#let title(body) = block(above: 5pt, below: 12pt, text(size: 25pt, weight: "bold", body))
#let section(body) = block(above: 10pt, below: 3pt, text(size: 15pt, weight: "bold", body))
#let small(body) = text(size: 9.3pt, body)
#kicker[RELATIVE INFINITY PROJECT]
#title[Can two local clocks reveal a shared process budget?]
The Hajduch hypothesis assigns each locality a finite ability to sustain physical changes. If motion uses some of that ability, which recorded quantity would change? A clock comparison in Paris supplies a direct answer for one class of models. Electron-trap experiments address a separate question about redistributing energy between local processes.

#section[What the Paris clocks measured]
From 2002 to 2008, researchers compared a sapphire oscillator with a hydrogen maser. They searched the frequency difference for daily and annual variations as Earth changed speed relative to the cosmic microwave background. The oscillators shared a laboratory. Their comparison required no synchronization with a distant clock.

The measured coefficient $P_("KT")$ multiplies the change in $u = abs(bold(v))^2/c^2$, where $bold(v)$ is the laboratory's velocity in the microwave-background frame. The published sidereal estimate was $(−1.7 ± 4.0) times 10^(-8)$. The annual estimate was $(−23 ± 10) times 10^(-8)$. Their combined value was *$(−4.8 ± 3.7) times 10^(-8)$*. The annual component alone is displaced from zero by 2.3 standard errors. The combined estimate is consistent with zero within two.

#section[A finite rule that can face that measurement]
Compare two local measurement intervals. Write $R_i$ for oscillator $i$’s frequency in the second interval divided by its frequency in the first. As a candidate law, take $R_i = s(1 + k_i Delta u)$ with both factors positive. The multiplier $s$ is common to the processes. Each $k_i$ describes an additional response specific to that oscillator. Taking their ratio gives an exact finite difference,

$ D = R_"sapphire" / R_"maser" - 1
    = ((k_"sapphire" - k_"maser") Delta u) / (1 + k_"maser" Delta u). $

Equal coefficients give exactly zero for any common slowdown. For $abs(k_"maser" Delta u) ≪ 1$, the Paris coefficient measures the difference of the two sensitivities, assuming ordinary shifts have been accounted for. The reported combined result gives an approximate Gaussian 95% interval of $[−12.1, +2.5] times 10^(-8)$ for this difference. A finite theory would need to derive the sensitivities from the construction of the clocks to predict an independent number.

#section[What “process speed” means locally]
Suppose two processes accumulate positive cycle counts $A_0, B_0$ between the same pair of local events. In a second interval they accumulate $A_1, B_1$. The ratio change satisfies $1 + D = (A_1 B_0)/(A_0 B_1)$ using only integers. Multiplying both counts in either interval by the same factor cancels exactly. The Paris team estimated relative phase and frequency electronically. This counting identity explains which part of the proposed physics can survive their comparison.

#small[#link("https://doi.org/10.1103/PhysRevD.81.022003")[M. E. Tobar et al., Physical Review D 81, 022003 (2010)], Eq. 8 and the published frequency fits. The coefficients above are the authors’ measurements. The rational finite-difference rule is a proposed interpretation.]

#pagebreak()
#kicker[SINGLE-ELECTRON SPECTROSCOPY]
#title[What changes when one process is driven?]
In a Penning trap, an electron oscillates along the magnetic field and circulates across it. Researchers can change the microwave drive and compare the measured frequencies. Fan’s power scans record a known coupling of the drive to axial motion. They also record the effect on the cyclotron frequency.

#image("drive_response.svg", width: 100%)
#small[Recovered points and vertical error bars from Fan’s Figs. 4.29 and 4.30. Each horizontal axis is normalized to the maximum anomaly-drive power used in spectroscopy. The lines are weighted fits. The panels use different axis ranges.]

The axial frequency shifted *$+1.004 ± 0.059$ parts per billion* per nominal-power increment. The cyclotron frequency shifted $+0.0089 ± 0.0094$ in the same units. Fan used the ordinary axial coupling to calibrate the drive. It would be circular to claim the same shift as independent evidence for a new energy cost.

#section[Two excitation probabilities, fifteen measurements]
Two further plots give the same fifteen magnetic-moment estimates against different peak transition probabilities. Matching the ordinate and uncertainty pairs lets us fit both dependences without duplicating observations. For a ten-percentage-point rise in cyclotron excitation probability at fixed anomaly probability, the estimated change in $g/2$ is *$+0.017 ± 0.058$ parts per trillion*. Varying anomaly probability by the same amount gives $+0.0007 ± 0.0201$ parts per trillion. These standard errors treat the plotted vertical errors as independent and the probabilities as known. Cross-run covariance was unavailable.

An earlier campaign doubled the anomaly drive. Its published anomaly and cyclotron line shifts give a ratio change of $+0.29$ parts per billion, with a conservative interval $[−0.791, +1.371]$ assuming Gaussian marginal errors. Detuning differed between protocols. A microscopic budget law must specify how an applied drive changes each process relative to its reference. These measurements alone leave the common capacity undetermined.

#small[#link("https://cfp.physics.northwestern.edu/documents/2022_Fan_Thesis.pdf")[X. Fan, Harvard dissertation (2022)], §§4.4.1–4.4.2. #link("https://cfp.physics.northwestern.edu/documents/ElectronMagneticMomentMeasurements.pdf")[D. Hanneke et al., Physical Review A 83, 052122 (2011)], Table IV. The accompanying data files contain the extracted coordinates, uncertainties, analysis code and numerical results.]
