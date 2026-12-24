#set document(title:"What happens to the pulse that drives a qubit?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:20mm,top:16mm,bottom:18mm),footer:context [#text(size:9pt)[Relative Infinity Project #h(1fr) #counter(page).display()]])
#set text(font:"Libertinus Serif",size:11.3pt,fill:rgb("#20363a"))
#set par(leading:.52em)
#show heading.where(level:1): it=>block(above:0pt,below:6pt,text(font:"Noto Sans",size:21pt,weight:"bold",it.body))
#show heading.where(level:2): it=>block(above:7pt,below:3pt,text(font:"Noto Sans",size:13pt,weight:"bold",fill:rgb("#146860"),it.body))
= What happens to the pulse that drives a qubit?
Stevens and colleagues sent a microwave pulse to a superconducting qubit. They measured the reflected pulse energy, then sorted the records by the final qubit readout. The same finite exchange rule that moves the qubit excitation predicts the change in the pulse. An independent driven circuit-QED calculation gives nearly identical results.

#align(center,image("pulse_energy.svg",height:128mm))
#text(size:9.2pt)[Each open circle is a measured center from Fig. 3b. The two independent calculations nearly coincide. Every series subtracts the mean incident photon number at that drive setting. The dashed curve is the authors’ drawn solution. #link("https://arxiv.org/pdf/2109.09648")[Stevens et al., experiment and supplement.]]

== The excited-state readout exposes a shared gap
Across 32 pulse settings the finite model’s RMS errors are *0.176 photons* for all runs, *0.644* for the ground readout and *2.469* for the excited readout. The independent standard values are 0.176, 0.644 and 2.468. Two curves meet the one-photon RMS target chosen before scoring. The paper provides no pointwise measurement errors. At a rotation of $5.716 pi$, the excited-selected pulse contains 13.35 fewer photons than the incident mean. The finite calculation predicts 6.12 fewer. Selecting a qubit outcome changes which incident fluctuations enter the average.

#pagebreak()
= One rule for the qubit and its controller
The pulse lasts 400 ns at 4.81 GHz. Split it into short intervals, each carrying a coherent incoming wave. In each interval an excitation can move between the qubit and a field state containing $n$ photons. Adding the amplitudes for identical quanta gives an exchange angle proportional to $sqrt(n)$. Each upward qubit transition takes one photon. The outgoing wave retains a record correlated with the qubit. Projecting the joint state onto the final qubit outcome gives the selected pulse energy without an additional energy-transfer coefficient.

The finite calculation uses the independently measured line coupling, relaxation, dephasing, readout fidelities and the calibrated rotation of the Gaussian-edged pulse. The qubit can also exchange energy with an unobserved bath. Counting that exchange balances the qubit and measured-line energies. The circuit-QED reference separately integrates the driven master equation and outgoing flux. No selected pulse energy sets either model’s parameters.

== Why observing the controller matters
Even if a model could freely choose a pulse energy at every drive angle, giving both selected outcomes that same value would leave a minimum paired RMS error of *3.924 photons*. Allowing the finite exchange to correlate the pulse with the measured qubit reduces that error to *1.804 photons*. The earlier lab protocols could prescribe a drive and predict qubit transitions without predicting this observable.

#table(columns:(1.55fr,1fr,1fr,1fr),stroke:.5pt+rgb("#b7cdca"),inset:6pt,
[Prediction],[All runs],[Ground],[Excited],
[Finite exchange],[0.176],[0.644],[2.469],
[Standard circuit QED],[0.176],[0.644],[2.468],
[Authors’ plotted curves],[0.176],[0.526],[1.197],
[Alternative readout interpretation],[0.176],[0.522],[1.115])
#text(size:9.5pt)[RMS errors in photons. The first two rows use the effects in the main text. The last row uses the supplement’s conditional acceptance probabilities and the 20 ns wait. This exploratory interpretation was evaluated after scoring.]

== What remains uncertain
Changing the finite grid from 256 to 512 intervals moves any of the 96 predictions by at most 0.0041 photons. The measured-readout interpretation changes the excited result much more. The authors’ plotted curve also misses some of the largest excursions. Shared calibration and unknown measurement uncertainties prevent assigning a statistical significance to the gap.

The result supports treating the control pulse as a physical part of the energy exchange. The independent circuit-QED calculation accounts for the same connection. Generating the pulse, switching a separate material coupling, and the gravitational weight of this energy require further physical input. The data, implementation, comparison protocol and reproduction instructions are under #raw("quantum/energy_exchange/drive_energy") in the project. #link("https://doi.org/10.1103/PhysRevLett.129.110601")[Published experiment.]

#pagebreak()
= When does the pulse prediction miss?
Stevens and colleagues also published the reflected photon rate throughout the pulse. One unconditioned π trace fixes the timing alignment at −0.75 ns. We then predict the output for nine other drive strengths. The record contains 321 all-run values and 318 comparisons between runs ending in the excited and ground states. Duplicate panels are counted once. Both exchange laws and all apparatus parameters apart from that one timing calibration are fixed.

#align(center,image("traces/heldout.svg",width:100%))
#text(size:9.4pt)[The largest drive exposes an absolute power discrepancy. At 1.8π an alternative readout treatment better reproduces the difference between the two selected groups. The grey band covers the first 50 ns. Finite and standard predictions nearly coincide.]

#table(columns:(1.45fr,1fr,1fr,1.15fr),stroke:.5pt+rgb("#b7cdca"),inset:5pt,
[Held-out record],[Main-text detector],[Acceptance detector],[Settings passing],
[All runs],[0.01520],[0.01520],[3/9 under either rule],
[Excited minus ground],[0.00488],[0.00237],[4/9 and 5/9])
#text(size:9.4pt)[RMS errors in photons/ns with each rotation given equal weight. The engineering target is 0.0025 photons/ns for each observable at each rotation. Both theories give the displayed values.]

== What the readout can explain
In the 50–350 ns interior, the alternative detector rule reduces the selected-difference RMS from 0.00514 to 0.00246 photons/ns. A discrepancy persists well after the pulse begins. An early distortion can affect this later evolution. Changing which shots enter the selected averages leaves the all-run prediction exactly unchanged.

At the strongest setting, labeled 2.6π, the interior all-run RMS error is 0.04338 photons/ns. Raising the angle by half a displayed decimal step gives 0.00641 in a sensitivity check. The labeled value stays in the scored result. The actual incident envelope and precise drive settings remain important missing inputs. This record reaches only 2.6π, while the earlier largest integrated discrepancy occurs at 5.716π. #link("https://arxiv.org/pdf/2109.09648")[Stevens et al., Figs. 2 and S1.]

#pagebreak()
= A second campaign tests preparation mixing
Cottet and colleagues measured the energy flow into a microwave pulse for different initial qubit preparations. With the memory cavity empty, they prepared a 7.09 GHz qubit at effective temperatures by varying the fraction of runs receiving a preparation pulse. This gives a test that requires no model of the Stevens detector.

Each common exchange channel is linear in the initial density matrix. If a middle preparation is a mixture of a cold and a hot ensemble, its unconditioned output should therefore be the same mixture of their outputs at every time. We used the 0.17 K and above-8 K records as inputs and held back the complete 0.40 K record. The two-level populations give a hot fraction of 0.473 when the hot state is taken as equally populated. Setting the hot endpoint to 8 K changes the weight to 0.487.

#align(center,image("traces/cottet.svg",width:92%))
#text(size:9.4pt)[Normalized outgoing minus incident photon rate in the no-memory condition of Fig. 2b. Bars are those drawn by the authors. The green line is calculated from the cold and hot markers. #link("https://arxiv.org/pdf/1702.05161")[Cottet et al., experiment and thermal preparation.]]

The 14 intermediate values are reproduced with *0.01845 photons/µs RMS*. All 14 predicted and measured intervals overlap when the plotted endpoint bars are propagated. The thermal preparation protocol itself mixes ensembles. This measures how consistently that composition transfers through the apparatus. It supplies no absolute pulse prediction and no calibration for final-state selection in the later experiment.

== Decision on the exchange rule
Retain the finite exchange law and the standard benchmark. Independent detector acceptance improves the time profile and integrated energy of selected runs, but four held-out contrast curves and the excited integrated result still exceed their respective targets. The evidence supports keeping that detector interpretation as a candidate. A new coupling would add a parameter before the pulse calibration is resolved.

The data and all signed residuals are in #raw("quantum/energy_exchange/drive_energy/traces"). The primary measured fixture is #raw("drive-power-traces").
