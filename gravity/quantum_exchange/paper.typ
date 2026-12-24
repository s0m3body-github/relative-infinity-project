#set document(title: "What does an energy exchange weigh?", author: "Relative Infinity Project")
#set page(paper: "a4", margin: (x: 20mm, top: 17mm, bottom: 18mm), footer: context [#text(size:9pt)[Relative Infinity Project #h(1fr) #counter(page).display()]])
#set text(font: "Libertinus Serif", size: 12pt, fill: rgb("#183838"))
#set par(leading: .55em)
#show heading.where(level: 1): it => block(above: 0pt, below: 6pt, text(font:"Noto Sans",size:23pt,weight:"bold",it.body))
#show heading.where(level: 2): it => block(above: 9pt, below: 3pt,text(font:"Noto Sans",size:14pt,weight:"bold",fill:rgb("#176864"),it.body))
= What does an energy exchange weigh?
A cavity can transfer one excitation completely to an emitter. Does the gravitational field of the closed apparatus change as the excitation moves? The simplest coupling gives a definite answer. The total mass stays constant during an isolated resonant swap. Preparing two states with different total internal energies, however, changes the predicted mass by their energy difference divided by $c^2$.

== One local coupling
Let $H_0$ be the complete rest-energy operator of a compact body and $Phi$ its external Newtonian potential, increasing upward. Assume every internal state accumulates phase through the same local proper interval. The material part of the phase action then contains $-integral chevron.l H_0 chevron.r dif tau$. At low speed in a weak static field its Lagrangian, apart from the quantum state derivative, is
$ L = -chevron.l H_0 chevron.r (1 + Phi/c^2 - v^2/(2c^2)). $
The coefficient of velocity squared fixes inertia. The potential derivative fixes the matter source for the existing gravitational field equation. The same coefficient fixes the work required to lift the body.

#table(columns:(1.15fr,2fr),stroke:.45pt+rgb("#b7cdca"),inset:6pt,
[Physical record],[Consequence of the coupling],
[Inertial mass],[Twice the coefficient of $v^2$ gives $chevron.l H_0 chevron.r/c^2$.],
[Lifting work],[Changing the external potential by $Delta Phi$ costs $Delta Phi chevron.l H_0 chevron.r/c^2$.],
[Exterior gravity],[At distance $r$, the Newtonian potential changes by $-G Delta E/(r c^2)$ for a compact source whose rest energy changes by $Delta E$.])

== A result specific to the coherent exchange
The finite cavity rule gives an energy splitting $h F_1 sqrt(n)$ between the two stationary superpositions of the same bare configurations. Preparing opposite superpositions therefore gives a gravitational mass difference $h F_1 sqrt(n)/c^2$. At the project’s one-photon frequency of 13.259519 MHz the conditional prediction is $9.78 times 10^(-44)$ kg. The isolated swap conserves the expectation of the exchange energy even while the two populations oscillate.

== Where the derivation ends
A weak metric, quantum evolution and universal coupling to the complete rest energy are independent inputs. One may assign a different gravitational coefficient to the off-diagonal interaction while retaining the calibrated laboratory exchange and ordinary neutron bound states. The measurements that follow leave that possibility open. Pages 4–5 derive a restriction on this freedom when two closed exchange systems are joined.

#pagebreak()
= Gravity sets a measurable exchange frequency
A vibrating mirror transfers ultracold neutrons between vertical states bound by Earth’s gravity. The local acceleration, neutron mass and Planck constant fix their frequency gaps. We used gravimeter data for the field, a finite nearest-neighbour Hamiltonian for the neutron, and an independent continuum calculation using Airy zeros. Neither calculation fitted a neutron line.

#align(center, image("frequency_residuals.svg",width: 96%))
#text(size:10pt)[Each row is a fitted line center. Shading shows the two-uncertainty regression criterion. Lines from a joint fit are correlated. The 2021 row uses the statistical uncertainty quoted for that fit.]

The 2012 and 2018 lines pass in both calculations. The 2021 Ramsey fit gives *972.81 ± 0.12 Hz*. Finite and continuum predictions are *972.328* and *972.340 Hz*. The numerical difference is 0.011 Hz. The 0.47 Hz continuum discrepancy remains. The authors discuss mirror phase and other systematic effects. The verdict applies to the ideal apparatus model.

For the 2012 ground-to-third-state transition the same finite eigenvectors fix the mirror coupling. Across the documented beam-speed acceptance, an individual neutron should first transfer fully at a mirror velocity between 1.64 and 2.79 mm/s. The reported value is 2.1 mm/s. This check does not resolve the ensemble line shape.

== A separate measurement of changing internal energy
Penning-trap masses and gamma-ray spectroscopy of silicon and sulfur give $Delta m c^2/E = 1.00000014 plus.minus 0.00000044$. The common action and special relativity predict unity. This constrains the inertial coefficient for nuclear binding energy. Measuring the gravitational field produced by a coherent exchange remains a separate question.

#text(size:10pt)[Primary records and conventions are in #link("https://arxiv.org/pdf/1512.09134")[Cronenberg et al.], #link("https://doi.org/10.34726/hss.2024.105683")[Bosina], #link("https://arxiv.org/pdf/2301.08583")[Micko et al.], #link("https://doi.org/10.1038/4381096a")[Rainville et al.] and #link("https://dlmf.nist.gov/9.9.T1")[NIST’s Airy-zero table]. The companion README includes the equations, assumptions, numerical bounds, and reproduction commands.]

#pagebreak()
= Move the source, read the atoms
Rosi and colleagues moved about 516 kg of tungsten cylinders between two positions around two clouds of rubidium-87. Laser pulses 160 ms apart split, deflected and recombined each atomic wave. The measured change of the differential phase between the clouds, after combining the two laser recoil directions with the published sign convention, had magnitude *0.547870 ± 0.000063 rad*. This record tests a field calculated from the moving source.

#align(center,image("../tungsten_phase/tungsten_phase.svg",width:100%))
#text(size:9.5pt)[Left, each bar spans one cylinder layer and the dashed lines mark the two cloud apices. Right, the shaded band is the statistical uncertainty of the measured phase. The published-model error bar includes apparatus uncertainty and the external calibration of $G$.]

== A prediction from the apparatus dimensions
We used the local matter coupling from page 1 for the source and the atoms. We summed the source potential along the two atomic paths, using the dimensions of 24 cylinders, seven support rings per platform and a point approximation for the auxiliary hardware. The independent 2010 torsion-balance value of $G$ sets the strength. Cylinder, support and hardware contributions are 0.529928, 0.015959 and 0.000742 rad.

The result is *0.546630 rad*, 0.23% below the measurement. A second calculation integrates gravitational acceleration across the two arms and recovers the same answer. The refined action quadrature has a truncation bound of 0.065 µrad for the nominal geometry. The observed deficit is 1,240 µrad. The public summary geometry and a central atom trajectory leave the prediction outside the experimental precision.

== How much does the full apparatus matter?
The collaboration also published a simulation including measured trajectories, cloud distributions and detection. Transferring that response to the same external $G$ gives *0.548000 rad*, 130 µrad above the measured center, or *1.58 combined standard uncertainties*. This uses their apparatus calculation. The two comparisons share one measured phase.

Moving ordinary matter and reading a quantum phase thus extends the first connection to an external source. A separate gravitational coefficient for the energy of a coherent exchange remains possible. #link("https://doi.org/10.1038/nature13433")[Rosi et al.] · #link("https://doi.org/10.1098/rsta.2014.0030")[Prevedelli et al., apparatus model] · #link("https://doi.org/10.1103/PhysRevD.82.022001")[Tu et al., independent gravity calibration]

#pagebreak()
= Must two exchanges gravitate alike?
Preparing two opposite superpositions in an isolated cavity changes its exchange energy. The measured oscillation frequency fixes the energy difference through Planck’s constant. The gravitational weight per joule of that difference remains free. Joining the cavity model to a second exchange puts a condition on that freedom.

#let site(n) = circle(radius: 8pt, stroke: .8pt + rgb("#176864"), fill: rgb("#eef5f2"))[#align(center)[#text(size: 9pt, str(n))]]
#align(center, grid(columns: (auto, 55pt, auto, 70pt, auto, 55pt, auto), align: center + horizon,
  [], [#text(size:9pt)[target]], [], [#text(size:9pt)[joining bond]], [], [#text(size:9pt)[reference]], [],
  site(1), line(length:100%, stroke:1.4pt+rgb("#176864")), site(2),
  line(length:100%, stroke:(paint:rgb("#a05229"), thickness:1pt, dash:"dashed")),
  site(3), line(length:100%, stroke:1.4pt+rgb("#176864")), site(4),
))
== A finite path fixes the relative weights
Give each configuration one amplitude and each adjacent pair an exchange energy $J_j ≠ 0$. The rest-energy operator $H$ has diagonal energies $epsilon_j$ and entries $J_j$ between neighbors. Let $Q/c^2$ be the integrated weak source mass. Assume $Q$ is Hermitian, acts on the same sites and bonds, and is conserved for every preparation of the closed system. Autonomous evolution then gives $[H,Q]=0$.

In a phase convention with real $J_j$, the endpoint equation makes the first source bond real. The distance-two equation reads $J_j Q_(j+1,j+2) = Q_(j,j+1) J_(j+1)$. Thus each source bond carries the same fraction $b$ of its exchange energy. The neighboring diagonal entries then obey the same relation for their differences. All such sources have the form
$ Q = a I + b H. $

#table(columns:(1.9fr, 1fr, 1.6fr),stroke:.45pt+rgb("#b7cdca"),inset:5pt,
[Four configurations],[Free source parameters],[Meaning],
[Two isolated pairs],[4],[An offset and a slope for each pair.],
[Join them by one nonzero bond],[2],[One offset and one slope for the path.])
#text(size:9.5pt)[Exact rational example. Site energies are (5, 5, 13, 19) in one energy unit. Internal bonds have strengths 2 and 4. The count includes complex Hermitian source bonds. The example is a calculation.]

== What the reference supplies
If the source varies continuously as the joining bond weakens and each separated pair recovers its own response, the two isolated gaps inherit the same source difference per joule. $ (Delta Q_"target") / (Delta E_"target") = (Delta Q_"reference") / (Delta E_"reference"). $
Giving the reference the ordinary normalization $b=1$ yields the cavity mass difference on page 1. The common offset cancels from transitions. With reciprocal passive coupling, the common fractional shift also cancels when comparing both local frequencies at different potentials.

Standard weak-field physics already gives that common slope. This derivation removes a separate slope for every joined bond under explicit assumptions. A physical cavity and a massive reference still need an account of their shared local degrees of freedom. A source containing $H^2$ conserves energy charge with unequal gap slopes, at the cost of entries reaching across two bonds.

#pagebreak()
= What crosses the boundary?
Two controlled exchanges and one closed three-site system give different energy records. This matters when interpreting a simulator pulse as a law for matter.

#table(columns:(1.45fr,1.6fr,1.6fr),stroke:.45pt+rgb("#b7cdca"),inset:5pt,
[Exact example],[Total energy change],[Local record],
[Pulse on 1–2, then on 2–3],[$-48 E_"★" /125$ for the fixed two-bond energy],[Both pulses preserve probability. An external schedule switches the bonds.],
[Closed midpoint step],[$0$],[Site 1 loses $4 E_"★" /25$. Sites 2 and 3 gain the same amount.])
#text(size:9.5pt)[Here $E_"★"$ is an arbitrary energy unit. Both records start with amplitudes (3/5, 4/5, 0). Each scheduled pulse has cosine 3/5 and sine 4/5. The closed step spans a proper interval $ℏ/E_"★"$ with both bonds present.]

Assign half of each crossing bond to each side. The implicit midpoint equation then yields the energy delivered across a cut directly from the two endpoint states. Shared boundaries cancel. A strictly nearest-neighbor tick faces a sharper limit. On a three-site open path with one amplitude per site, every nearest-neighbor unitary that exactly preserves the fixed two-bond energy for all states is a common phase. The closed midpoint solve avoids that restriction by reaching two bonds in one step.

For an end-site occupation at fixed duration, $m$ midpoint substeps bound the absolute probability error by $9/(16m^2)$ on this example. At 32 steps the predicted probability is 0.178012 with a numerical bound of 0.000550. This controls a mathematical approximation. It does not select a fundamental tick or a spatial cell size.

== What existing measurements constrain
A rubidium experiment tested atoms in two hyperfine states and their coherent superposition. The measured phase noise gave an upper limit of $5 times 10^(-8)$ on an off-diagonal element of the passive-to-inertial mass ratio *in the energy basis*. This is consistent with a conserved, reciprocal source and diagonal inertia. The cavity interaction itself is diagonal in its dressed energy basis, even if its gravitational slope is anomalous. The atomic limit therefore leaves the cavity slope open. #link("https://arxiv.org/pdf/1704.02296")[Rosi et al., 2017]

The remaining theoretical task is to include the controller and the physical fields mediating the exchange. Their energy, momentum and gravitational source must follow from the same local rule. The source proof, finite-step obstruction, uncertainty bound and runnable fixtures accompany this paper in #raw("gravity/quantum_exchange/source_constraints.md").

#pagebreak()
= What the coupling capacitor contributes
A transmon and a resonator can exchange a single excitation. The capacitor connecting two model nodes gives this exchange a physical boundary. Let $u_1,u_2$ be terminal voltages and $I=K frac(dif (u_1-u_2), dif tau)$ the signed current in amperes. The interval $tau$ is read by a clock at rest with the circuit. Power can enter one terminal and leave the other at a different rate while the capacitor charges.
#align(center,image("coupler/storage.svg",width:98%))

The node energies change at $-u_1 I$ and $u_2 I$ watts. Their sum plus the change of capacitor energy is zero. Assign half the capacitor to each side of a cut. The power crossing the cut is $(u_1+u_2)I/2$, with opposite outward signs for the two regions. This follows from the node equations even with a nonlinear qubit potential and fixed controls.

== Two answers from an isolated linear pair
For identical ground capacitances $C$ and inductive stiffnesses $k$, let $d$ be the node flux difference, so $dot(d)=u_1-u_2$. The relative mode satisfies $frac(dif^2 d, dif tau^2)=-omega_a^2 d$ with $omega_a^2=k/(C+2K)$. The quantity
$ B = K/2 (dot(d)^2+omega_a^2 d^2) $
is conserved, has energy units, and vanishes when the coupling capacitor is removed. Both $H$ and $H+B$ can serve as local weak gravitational source energies for this isolated harmonic pair, while giving the same field-free electrical records. They make different predictions for two stationary dressed states.

#table(columns:(2.3fr,1fr,1fr),stroke:.45pt+rgb("#b7cdca"),inset:5pt,
[Signed source gap],[Source $H$],[Source $H+B$],
[Full linear normal modes],[$+1/20$],[$-341/8000$],
[Bare one-excitation projection],[$+39/800$],[$-14079/320000$])
#text(size:9.5pt)[Symmetric minus antisymmetric state, in units of $ℏ omega_s$, for an illustrative mode-frequency ratio $omega_a/omega_s=19/20$. Both projected states put half the bare excitation probability on each side. Exact harmonic modes include squeezing. The component values here are mathematical inputs.]

A complete swap, seeded on one side, also gives an internal energy record. In the projected pair the energy delivered to the other side at the first transfer is $ℏ omega_s (1+(omega_a/omega_s)^2)/2$. Both candidate sources remain constant during that closed swap. A measurement of its frequency alone leaves the gravitational sign open.

#pagebreak()
= What removes the extra coefficient?
The linear approximation discards the variation of the qubit’s restoring force. Keeping that variation constrains gravity more tightly within a simple class of laws. Let $phi$ and $u$ be the two fluxes and voltages, $M$ the capacitance matrix and $V$ the sum of the qubit and resonator potentials. The closed equations are $M dot(u)=-nabla V$. Let the weak source have a constant symmetric capacitance response $A$ and an arbitrary stored potential $W$,
$ Q = (u^T A u)/2 + W(phi). $

Conservation for every circuit state gives $nabla W=R nabla V$ with $R=A M^(-1)$. Equality of mixed derivatives requires $R_(12) k_2 = R_(21) V_1''(phi_1)$. The resonator stiffness $k_2$ is positive. The qubit curvature takes different values as the flux changes. Thus both off-diagonal entries of $R$ vanish. The nonzero physical capacitance between nodes then forces the two diagonal entries to coincide because $R M$ is symmetric. Integrating gives
$ Q = a + b H. $
The same condition follows from the quantum commutator in this response class before truncating the circuit to one excitation. A calibrated reference and consistent coupling to it are still required to set $b=1$.

== A check by joining regions
Even for linear matter, three or more nodes in an open line give the same result if each site and capacitor contributes only through its own terminals. Conservation forces every quadratic source to be proportional to the total energy, up to an offset. Two isolated linear pairs have four independent quadratic charges. Connecting them with any nonzero capacitance leaves one. The result concerns the integrated mass. The spatial distribution of gravitational stresses remains open.

== What the measurements settle
Valadares and colleagues measured populations after resonant exchange. The archived fit gives $13.259519 plus.minus 0.020960$ MHz. With $b=1$ and the measured frequency interpreted as the dressed gap divided by $h$, the predicted mass difference is $(9.776 plus.minus 0.015) times 10^(-44)$ kg. The uncertainty propagates the frequency fit alone. The gravitational field of those states was outside the measurement protocol. #link("https://doi.org/10.1038/s41467-024-50201-7")[Valadares et al., 2024]

The finite-step beat phase has a separate numerical bound of 0.005 rad for the documented 512-step harmonic fixture. Replaying the 12 published measurement cases gives seven passes and the same five gaps for each model. All signed residuals accompany the derivation in #raw("gravity/quantum_exchange/coupler/"). Higher-order field responses, controller work and the relativistic stress of the apparatus remain independent research questions.

#pagebreak()
= Can one rule predict where energy goes?
Roushan and colleagues placed three superconducting qubits in a loop and excited the first. Changing the relative phase of the couplers sent the excitation to a different neighbor. Hajduch needs enough information in the local physical state to predict which neighbor receives it. #link("https://doi.org/10.1038/nphys3930")[Roushan et al., Fig. 2]

== Give each supply a finite energy ledger
Sites 1 and 2 have equal transition energies. Site 3 needs an additional $epsilon = h times 35 "MHz"$. Give each link to site 3 a register containing energy in units of $epsilon$. Whenever the site gains one unit, its adjacent register gives up one. Let the move and its reverse have the same real amplitude $J$ in joules. On the direct 1–2 link the registers stay fixed. From a start on site 1, the mean energy lost by the two registers is exactly $epsilon P_3$ under these resonant moves.

Prepare the two registers with a sharp total energy. Each division of those quanta between them is possible, with an amplitude whose phase advances by $Phi$ for each quantum reassigned from the second register to the first. Reversing $Phi$ preserves both individual energy distributions and the probabilities for every energy of the complete system. It changes the relative phase of two paths to the same final site. A rule that reads only the local amounts misses this difference.

== How the weak source is constrained
Let $H_0$ count the energy stored in the registers and sites, and $V_r$ generate the resonant moves. These operators commute. Even after the stored-energy scale is fixed, any proposed source $H_0+b V_r$ is conserved during resonant exchange. The measured circulation cannot determine $b$.

A real interaction coupling a site transition to a register displacement also permits both to gain energy or both to lose it. Denote these terms by $V_c$. The full closed generator is $H_0+V_r+V_c$. Demand that a weak source $a H_0+b V_r+d V_c$ be conserved for every preparation. One direct transition changes the stored energy by $2epsilon$, forcing $d=a$. A separate two-step path forces $d=b$. Both equalities follow from the same local moves.

This fixes one common gravitational coefficient within the stated family. A measured normalization, the quantum phase law and a physical model of the couplers are still inputs. The projected circulation record probes only the transport part. A prediction for the gravity of the apparatus requires its complete autonomous energy.

#pagebreak()
= Where the excitation actually went
Each point below is the measured probability of finding the excitation on qubit 3 minus that on qubit 2. The six readings come from the same published figure. The two observation times sample the first two expected transfers. The only rate used is the paper’s nominal drive setting. #link("https://arxiv.org/pdf/1606.00077")[Authors’ measurement and supplement]

#align(center,image("triangle/contrast.svg",width:96%))
#text(size:9.5pt)[Rows give the applied phase and elapsed time in ns. The horizontal bars show graphical reading ranges. The standard three-mode calculation lies within 0.00040 of the finite prediction at every point. The publication gives no individual shot uncertainty for these extracted contrasts.]

Both models predict the measured direction at both times for both nonzero phase settings. At 100 ns, for example, reversing the phase changes the measured contrast from $+0.865$ to $-0.818$. The finite calculation gives $+0.993$ and $-0.993$. It systematically overestimates the preference for one destination.

#table(columns:(2.8fr,1fr),stroke:.45pt+rgb("#b7cdca"),inset:5pt,
[Calculation on the six readings],[RMS contrast error],
[Finite energy registers, one real hopping amplitude],[0.136],
[Standard circuit theory, three Fourier modes],[0.136],
[Best possible prediction given only the time and identical scalar budgets],[0.680])

The finite calculation uses 770 joint configurations. The error from evaluating its time evolution is below $7 times 10^(-13)$ for this record. The register state, the resonant approximation and the experimental readout limit the physical comparison. A wider register packet approaches the standard phase-controlled solution.

Scalar energy amounts alone do not determine the direction of a local transformation. A finite theory can encode the missing relative phase and use the same law for both directions. This adds a measured requirement on the physical state. An advantage in simplicity over standard theory remains open.
