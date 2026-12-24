#set document(title:"Counting a local energy exchange",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:21mm,top:20mm,bottom:21mm),footer:context text(size:9pt,fill:rgb("#516466"))[Relative Infinity Project #h(1fr) Local energy exchange · #counter(page).display()])
#set text(font:"Libertinus Serif",size:12.4pt,fill:rgb("#213738"))
#set par(leading:0.65em,spacing:0.8em)
#show heading.where(level:1): it => block(below:8pt,text(font:"Noto Sans",weight:"bold",size:21pt,it.body))
#show heading.where(level:2): it => block(above:8pt,below:4pt,text(font:"Noto Sans",weight:"semibold",size:14pt,fill:rgb("#206767"),it.body))
#show link: set text(fill:rgb("#206767"))
#let muted(body)=text(size:10.4pt,fill:rgb("#425b5d"),body)
= Counting a local energy exchange
#muted[Hajduch’s five-dimensional programme · Research note · 29 November 2026]

How many cycles of a nearby oscillator elapse while one quantum of energy moves from a field to matter? A microwave resonator and a two-level system give this question an experimental meaning. At resonance, switching from one photon to four doubles the ideal transfer rate. Each completed swap still transfers a single excitation of energy $h nu_r$.

The simplest local interaction couples the qubit transition linearly to the field amplitude. A vacuum and unit bosonic commutator on the occupied interior levels give successive squared matrix elements differing by one. Starting from zero gives $|b_n|=sqrt(n)$. In the two configurations accessible to a ground-state qubit with $n$ photons, the resulting exchange frequency obeys
$ f_n^2=delta^2+n f_star^2. $
Here $delta$ is detuning and $f_star$ is the resonant splitting at one photon. Both are measured in hertz. On resonance the first complete transfer requires $nu_"ref"/(2 f_star sqrt(n))$ cycles of the co-moving reference. This is a finite two-state evolution for each occupied sector. The bosonic matrix element remains a physical assumption for Hajduch.

== Two preparations, one calibration
Hofheinz and colleagues prepared known photon numbers, then used a separate microwave pulse to drive the resonator directly. In the second preparation several photon numbers contribute to one measured qubit population. We fixed the splitting at the spectroscopic value of 36.0 ± 0.6 MHz and inferred the detuning from the first preparation’s one-photon peak. All eleven peak centers in the second preparation lie below these predictions, with a root-mean-square difference of 3.84 MHz. At four photons the first preparation gave 79.28 MHz, the second 72.58 MHz, and the prediction was 75.37 MHz. #link("https://doi.org/10.1038/nature07136")[Hofheinz et al.]

#image("results/exchange.svg",width:100%,alt:"The coherent-state spectral peaks fall below the fixed prediction. On the second-lowest drive, the predicted population slips out of phase with the measured trace.")
#muted[The traces share a measured frequency scale. Predicting the oscillation phase many oscillations later also requires transferring the preparation and pulse calibration.]

#pagebreak()
= What the recorded populations decide

For a coherent drive the number probabilities are Poisson with mean $mu$. Each number sector evolves with a different exchange frequency and a shared coupling. Their weighted sum predicts the qubit excitation probability. We included the published qubit and resonator loss times and the 80% detection contrast. The readout at zero duration sets the offset for each trace. The first 15 ns constrain its mean occupation, keeping the exchange and loss parameters fixed. Later points test the waveform. The six means are conditional estimates from those early data.

#table(columns:(2.0fr,1.3fr,1.6fr,1.6fr),inset:6pt,stroke:.45pt+rgb("#c4d4d4"),
[Drive order],[Mean photons],[Exchange RMSE],[Constant RMSE],
[1 · lowest],[0.381],[0.052],[0.050],
[2],[1.191],[0.075],[0.071],
[3],[1.972],[0.067],[0.042],
[4],[3.457],[0.048],[0.057],
[5],[5.730],[0.062],[0.066],
[6 · highest],[8.353],[0.060],[0.090])
#muted[Root-mean-square errors are in units of qubit readout probability on 21–299 ns. The constant forecast uses the mean of the early calibration segment.]

Pooling the six records gives an error of 0.0612 for the dynamical calculation and 0.0644 for the constant forecast. Each forecasts three records better. The published apparatus parameters therefore give only modest transfer to complete population histories. Directly mixing the measured one- through six-photon waveforms also misses the observations at weak drives where omitted photon numbers have negligible weight.

== Can the observation window explain the peak shift?
At a common 100 ns window, the measured one-photon trace peaks at 42.10 MHz and the lowest coherent-drive trace at 37.48 MHz. Extending that coherent trace alone to 300 ns moves the peak to 38.33 MHz. Equalizing the windows leaves a 4.62 MHz difference. Shortening the coherent record moves its peak farther from the one-photon value. These are maxima from the measured traces after subtracting their means.

Recalibrating detuning on the coherent one-photon line reduces the error on the other ten peaks to 2.17 MHz. It still misses their centers. The published half-power widths, finite windows, pulse conditions and unknown peak covariance preclude a significance claim. Adding a correction for every occupation would sacrifice the cross-preparation prediction.

#pagebreak()
= What an independent atom tells us

Brune and colleagues passed excited rubidium atoms through a microwave cavity. The relevant event now emits one photon. The same interaction therefore gives a factor $sqrt(n+1)$ for an initial occupation $n$. Here each atom samples the spatial profile of the mode. Its effective interaction duration integrates the coupling along its trajectory. This measurement uses different hardware, different calibration and the reverse direction of energy exchange. #link("https://doi.org/10.1103/PhysRevLett.76.1800")[Brune et al.]

We extracted the peaks of the published Fourier curves without imposing the predicted frequency ratios. The dominant vacuum-panel peak was 46.18 kHz. It predicts peaks near 46, 65, 80 and 92 kHz. The strongest-drive panel gives peaks near 48, 66, 78 and 98 kHz, plus a peak near 35 kHz. The broader peaks and roughly 90 µs record limit the precision. This is independent evidence for the approximate occupation dependence in emission.

== What follows for the computational term?
A phase cycle, an energy quantum and a completed transfer are different physical quantities. The experiments measure a real population change. The two-level calculation specifies both the exchanged energy and the reference cycles to a given transfer probability. Under a common relativistic clock multiplier the exchange and the reference accumulate cycles in the same proportion. These laboratory data compare internal dynamics under different preparations and give no measurement of a gravity-dependent change in that local ratio.

One mathematically distinct obstruction also survives a successful fit. The population readout depends only on the photon-number probabilities. A coherent state and a phase-randomized mixture with the same probabilities give identical histories for this measurement. A claim about phase coherence itself needs a phase-sensitive observable.

== Precision and research decision
For mean occupation up to 18, retaining 64 photons gives a proven omitted-probability bound below $6.53 times 10^(-10)$. Loss only lowers the total excitation. The bound concerns numerical truncation. Measured waveform errors are much larger and include preparation, readout and physical-model uncertainty. The computation checks probability conservation, the lossless analytic solution and the open one-photon solution using an independent density-matrix exponential.

Keep the common exchange interaction as a local baseline. The most informative further datum would be an independently recorded pulsed-detuning and initialization calibration for the same sequence. That would let a measured discrepancy identify which physical assumption failed. The underlying law relating movement, concentration and internal change remains open.
