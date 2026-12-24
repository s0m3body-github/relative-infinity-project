#set document(title: "Coherent contraction and the electron magnetic moment", author: "Relative Infinity Project",
  keywords: ("Hajduch", "finite mathematics", "electron magnetic moment", "QED", "linewidth"))
#let ink=rgb("#172e3b")
#let teal=rgb("#125b59")
#let muted=rgb("#506575")
#let wash=rgb("#edf4f2")
#let sans="Noto Sans"
#set page(paper:"a4",margin:(x:21mm,top:20mm,bottom:21mm),
  header:context if counter(page).get().first()>1 {
    set text(font:sans,size:8pt,fill:muted)
    [Relative Infinity Project #h(1fr) Coherent contraction and the electron magnetic moment]
  },
  footer:context {
    line(length:100%,stroke:0.5pt+rgb("#b7cac7"))
    v(2pt)
    text(font:sans,size:8pt,fill:muted)[Hajduch research note · 28 November 2026 #h(1fr) #counter(page).display()]
  })
#set text(font:("Libertinus Serif","DejaVu Serif"),size:11.55pt,lang:"en",fill:ink)
#set par(leading:.59em,spacing:.79em)
#set heading(numbering:none)
#show heading.where(level:1): it => block(above:2pt,below:9pt,sticky:true,text(size:22pt,weight:"semibold",fill:ink,it.body))
#show heading.where(level:2): it => block(above:7pt,below:4pt,sticky:true,text(font:sans,size:12pt,weight:"bold",fill:teal,it.body))
#show link: set text(fill:teal)
#let panel(body)=block(width:100%,fill:wash,inset:8pt,radius:3pt,body)
#let small(body)=text(font:sans,size:8.8pt,fill:muted,body)
#let src(url,body)=link(url,body)
#set table(stroke:none,inset:(x:5pt,y:4.5pt),align:left+horizon,fill:(x,y)=>if y==0 {teal} else if calc.odd(y) {wash} else {white})
#let th(body)=text(font:sans,size:8.6pt,weight:"bold",fill:white,body)
#let td(body)=text(font:("Noto Sans","DejaVu Serif"),size:9pt,body)
#let fan="https://cfp.physics.northwestern.edu/documents/2023MeasurementElectronMangeticMoment.pdf"
#let brodsky="https://arxiv.org/pdf/hep-th/0003082"
#let morel="https://doi.org/10.1038/s41586-020-2964-7"
#let schwinger="https://doi.org/10.1103/PhysRev.73.416"

#text(font:sans,size:10pt,weight:"bold",fill:teal)[Hajduch · Finite mathematics]
#v(2mm)
#text(size:30pt,weight:"semibold")[Coherent contraction and the electron magnetic moment]
#v(1.5mm)
#text(font:sans,size:12pt,fill:teal)[A finite model, a linewidth constraint and a QED benchmark]
#v(2mm)
#small[Relative Infinity Project / Exploratory research paper / 28 November 2026]

== Abstract
Hajduch proposes that energy can concentrate around a centre defined by the system itself. Can this process account for an electron’s magnetic response while its spin remains coherent? A model with two spatial configurations gives an exact answer conditional on its dynamics. Coherent mixing reduces the mean squared radius and yields a magnetic anomaly equal to a compact-state probability times a magnetic coupling contrast. The same contraction admits positive, zero or negative anomalies. A separate mechanism that loses coherence once per cyclotron cycle can account for at most about *0.022%* of the measured excess phase under the assumptions tested here. Finally, a finite rational sum recovers a published one-loop quantum-electrodynamics (QED) form factor with an absolute error bound uniform over spacelike momentum transfer. Together these results justify studying coherent concentration with finite mathematics. An independent prediction of the electron moment still requires a current law.

== What is being tested?
A Penning trap supplies a local frequency ratio. In the ideal free-electron relation the excess of spin-precession frequency over cyclotron frequency, divided by cyclotron frequency, equals $a_e=g/2-1$. Trap corrections connect the observed lines to that free ratio. Any common multiplier of local rates cancels. The experiment also measures the width of the anomaly line, so a mechanism that shifts its centre and broadens it faces two constraints. #src(fan)[Fan et al., Fig. 3 and Eqs. 1–2.]

#table(columns:(1.02fr,1.72fr),
table.header(th[Question],th[Result in this paper]),
td[Can a finite model concentrate energy?],td[Yes. A reversible preparation gives an exact decrease in spatial second moment with preserved spin coherence.],
td[Does inward motion fix the moment?],td[A finite spectral calculation identifies the independent spin coupling that fixes its magnitude and sign.],
td[What do measured numbers decide?],td[The measured linewidth strongly limits one dissipative exchange rule. A finite QED benchmark sets a target for a coherent theory.])

The four-state model below is an effective construction within the Hajduch programme. It adds internal configurations and a field coupling as physical hypotheses. The five proposed components and the finite gravitational edge equation do not yet supply these quantities.

#pagebreak()
= 1. A finite model of concentration
For positive energy weights $E_i$ and positions $x_i$ in an observer’s local spatial frame, define the centre $a=(sum_i E_i x_i)/(sum_i E_i)$. The squared radius is the energy-weighted mean of $norm(x_i-a)^2$. A common change of spatial origin leaves it invariant. We use this second moment as the size observable. Its application to an electron requires a physical specification of which energy density a probe would measure.

Represent two energy profiles with the same centre and total probe-weighted energy by $|W〉$ (wide) and $|C〉$ (compact). Take the size operator diagonal in these configurations, with squared radii $R_W^2>R_C^2$. The two spin orientations double the state count to four. Write $b=mu_B B$, with $mu_B=abs(e)ℏ/(2m_e)$, and $sigma=±1$ for the spin label. The proposed Hermitian block for each orientation is
$ H_sigma (b) = sigma b I + mat(0,v;v,Delta+sigma eta b), quad Delta>0. $
The gap $Delta$ and real mixing energy $v$ govern the spatial configuration. The dimensionless $eta$ is an additional magnetic response assigned to the compact configuration. Fixing the wide response to one supplies the Dirac baseline. Neither assumption derives the electron current from Hajduch’s gravity law.

== An exact identity
At zero field, put $D=sqrt(Delta^2+4v^2)$. The lower eigenvalue is $(Delta-D)/2$. Its spectral projector gives the compact occupation $p=(1-Delta/D)/2$. Write $M$ for the lower branch’s spin splitting divided by $2b$ in weak field. Diagonalizing the two blocks gives
#panel[$ chevron.l R^2 chevron.r =R_W^2-p(R_W^2-R_C^2), quad M=1+eta p. $]
With the stated normalization and diagonal size observable, the mean squared radius tracks energy concentration relative to the common centre.

== Measuring a slope with a finite field
Put $D_±=sqrt((Delta±eta b)^2+4v^2)$. The lower-branch spin difference divided by $2b$ at any nonzero field is exactly
$ M(b)=1+eta/2-(Delta eta)/(D_+ + D_-). $
This stable formula avoids subtracting nearly equal energies. Regarding $D_±$ as the lengths of the vectors $(Delta±eta b,2v)$ gives $2D <= D_+ + D_- <= 2sqrt(D^2+(eta b)^2)$ by the triangle and quadratic-mean inequalities. Rationalizing the difference of the inverse lengths gives the finite error guarantee
$ abs(M(b)-M) <= (abs(eta)Delta (eta b)^2)/(4D^3). $
Given rational energies and a positive tolerance, integer square-root enclosures can be tightened until the two bounds on $M(b)$ have the requested separation. The denominator is bounded away from zero. Thus a finite measurement baseline and finite arithmetic both have explicit controls.

There is also a sign test. If the lower branch accounts for the observed positive anomaly, then $eta>0$. The sum $D_+ + D_-$ is even and convex in $eta b$, so it increases with $abs(b)$ for nonzero mixing. The model predicts the effective spin splitting per unit field can only rise from its weak-field value. The size and detectability of that rise depend on the gap and coupling.

#pagebreak()
= 2. What coherence buys the model
Take the exact arithmetic example $Delta=7$, $v=12$, $R_W^2=4$ and $R_C^2=1$ in arbitrary consistent units. The lower eigenvector in the wide/compact basis is $(4,-3)/5$. Its eigenvalue is −9. A single rational orthogonal preparation with first column $(4,-3)/5$ and second column $(3,4)/5$ takes a wide state into this eigenstate. Applying the same preparation to both spin branches at zero field preserves any spin superposition. Preparation can exchange energy with the apparatus. The example supplies no physical electron radius.

#table(columns:(1.1fr,1.05fr,1.05fr,1.05fr),
table.header(th[Compact occupation],th[Prepared squared radius],th[Magnetic contrast],th[Weak-field response]),
td[9/25],td[73/25],td[−1],td[16/25],
td[9/25],td[73/25],td[0],td[1],
td[9/25],td[73/25],td[+1],td[34/25])

Identical concentration gives three different magnetic responses. In fact, for *any* finite internal Hamiltonian with a common magnetic term $sigma b I$, switching spin shifts every eigenvalue by exactly $2b$, regardless of internal mixing. Thus a spin-blind binding law added to that common term cannot generate the anomaly. A coupling that depends on field-induced currents or spin orientation must enter somewhere.

== How a finite phase stays sharp
Prepare a superposition of the two lower, dressed energy eigenstates at a fixed field. Its relative phase evolves at their splitting. The spatial overlap can affect interrogation contrast, while the ideal isolated transition has zero intrinsic linewidth. A finite representation makes this distinction explicit. For target relative phase $z=Delta E T/ℏ$ between two readings of a local reference oscillator ($T=N/nu_"ref"$ for $N$ cycles at frequency $nu_"ref"$), take $K$ numerical subdivisions and use
$ P_K(z) = ((1-i z/(2K))/(1+i z/(2K)))^K . $
Each rational step has unit modulus for rational $z$. Its accumulated unwrapped phase approximates $-z$ to within $abs(z)^3/(12K^2)$, since $abs(t-arctan t)<=abs(t)^3/3$. Algebraic input phases can be enclosed separately. $K$ controls arithmetic precision. The physical exchange tested on the next page is a once-per-turn assumption.

== A check independent of the fitted moment
At zero field the dimensionless magnetic operator in one spin sector is $hat(M)=I+eta |C〉〈C|$, where the operator is expressed in units of the wide-state response. In the eigenbasis of the unperturbed Hamiltonian, lower and upper responses are $M_L=1+eta p$ and $M_U=1+eta(1-p)$. The off-diagonal strength obeys
$ abs(M_(L U))^2=(M_L-1)(M_U-1). $
This identity eliminates both $eta$ and $p$. It is specific to the rank-one magnetic contrast postulated here. Applying it to an electron would require identifying a physical additional configuration and independently measuring its diagonal and transition responses. Such a level has not been established by this construction.

#pagebreak()
= 3. What the observed line excludes
Fan and colleagues report $g/2=1.00115965218059(13)$, a trap cyclotron frequency of approximately 149 GHz, and an anomaly linewidth of 0.06 Hz. They attribute about half the width to cyclotron decay and half to the 30-second drive. We use the measured anomaly to set a phase, then use the width as a different measured observable. #src(fan)[Fan et al., Fig. 3(b).]

Consider one specific exchange mechanism. In the subspace with one excitation shared between the measured system and an outgoing mode, the symmetric state retains phase one and the antisymmetric state receives phase $exp(2i delta)$. The survival amplitude is their half-sum $A=exp(i delta)cos delta$. Suppose a fresh mode departs with each cyclotron turn. If this mechanism contributes a same-sign fraction $f$ of the excess phase, $delta=2pi a_e f$, $0<=f<=1$, and the coherence retained per turn is $q=cos delta$. Weak-probe correlations after $k$ turns decay as $q^k$. Their line is proportional to $(1-q^2)/(1+q^2-2q cos x)$ with $x=2pi Delta nu/nu_c$. The full width at half maximum is
$ W = (2nu_c)/pi arcsin((1-q)/(2sqrt(q))) >= nu_c (1-q)/pi . $

Assigning the full observed width to this mechanism is conservative under independent broadening. It gives $1-q <= pi W/nu_c$. For $f<=1$, the rational lower bound $1-cos delta >= delta^2 (1/2-(2pi a_e)^2/24)$ then gives *f < 0.000219*, or about *0.022%*. Allowing the anomaly to vary by one quoted standard uncertainty is included in the arithmetic. The figure uses the rounded frequency. This is a model-dependent scale bound, with no independently reported uncertainty for the linewidth folded in.

#figure(image("hajduch_coherent_linewidth.svg",width:96%),caption:[Predicted linewidth as the phase share varies. The horizontal line is the reported width and the green curve follows the exchange model. The full-phase width exceeds the observation by over twenty millionfold.])

The bound applies to independent loss of the *measured anomaly coherence* each turn. Energy redistribution inside a stationary dressed state can preserve that coherence. The experiment excludes the full-phase loss model and leaves many coherent explanations, including ordinary QED, compatible with the linewidth.

#pagebreak()
= 4. A finite target supplied by QED
Standard QED supplies a positive benchmark for finite mathematics. The dimensionless Pauli form factor $F_2$ measures a spin-flip part of the electromagnetic current. At zero transfer, $F_2(0)=a_e$. Brodsky, Hwang, Ma and Schmidt calculate the one-loop result using a coherent electron–photon component of the electron state. Their current matrix element and spin weights supply the physics here. For equal internal and external electron masses, zero photon mass, and spacelike momentum transfer, put $t=Q^2/m_e^2$ in units $ℏ=c=1$. In their Eq. (31) the remaining longitudinal fraction contributes $integral_0^1 x dif x=1/2$, exactly the one-panel midpoint sum. The second parameter integral gives the following expression. #src(brodsky)[Brodsky et al., Eqs. (30–32).]
$ F_2^((1)) (-Q^2)=alpha/(2pi) S(t), quad S(t)=integral_0^1 (dif y)/(1+t y(1-y)). $

== From the kernel to rational sums
Set $u=abs(2y-1)$ and $r=t/(4+t)$. By symmetry $S=(1-r)integral_0^1 (dif u)/(1-r u^2)$. The finite geometric identity through degree $J$ leaves the residual integrand $(1-r)(r u^2)^(J+1)/(1-r u^2)$. For $0<=r<1$ the prefactor $(1-r)/(1-r u^2)$ lies between zero and one, so
#panel[$ L_J=(1-r)sum_(j=0)^J r^j/(2j+1), quad 0<= S-L_J <= r^(J+1)/(2J+3). $]
Every displayed term and bound is rational when $t$ is rational. Choosing $J$ so the right-hand side is below the requested tolerance always terminates for finite $t$. More strongly, the error never exceeds $1/(2J+3)$ for any finite spacelike $t$. A *single* finite order therefore covers the entire spacelike domain at any fixed absolute tolerance. For example, 500 terms suffice for a shape error below 0.001 everywhere. Relative accuracy at very large transfer is a different requirement. At zero transfer, one term is exact for the shape. The remaining normalization $alpha/(2pi)$ can be enclosed with rational bounds on $pi$. No infinite set of points is needed to evaluate the benchmark to a prescribed tolerance.

#table(columns:(.9fr,.7fr,1.9fr), table.header(th[Squared transfer t],th[Terms],th[Certified shape interval]),
td[0],td[1],td[[1, 1]],
td[1],td[10],td[[0.860817877, 0.860817883]],
td[4],td[22],td[[0.623225235, 0.623225241]])
#small[Arithmetic benchmarks at fixed inputs. The endpoints shown are rounded outward. The two nonzero transfer values are mathematical checks.]

Using the rubidium-recoil measurement $alpha^(-1)=137.035999206(11)$ gives the leading term 0.00116140973185 at its central input, compared with measured $a_e=0.00115965218059(13)$. Their difference of about 0.00000175755 includes contributions omitted at one loop. A precision comparison requires higher orders, smaller Standard Model contributions, and the input uncertainty. #src(schwinger)[Schwinger] · #src(morel)[Morel et al.] · #src(fan)[Fan et al.]

This calculation transfers a published QED kernel into finite arithmetic. Deriving a kernel from Hajduch’s own current would let the entire normalized shape serve as a benchmark, beyond fitting a single magnetic moment.

#pagebreak()
= 5. What would change the conclusion?
#panel[*What the work establishes.* The finite model permits coherent concentration, and the observed linewidth gives it a reason to be studied in preference to the particular dissipative exchange tested here. The measured anomaly does not select this model over QED. Its magnitude and sign remain free until the magnetic current is fixed independently.]

Three requirements would turn this into a quantitative physical theory.

*Specify the physical compact state.* Identify the electron and field degrees of freedom, how a spatial energy measurement defines their relative centre, and how preparation produces a stationary dressed state. A closed finite unitary cannot strictly shrink a size observable for every initial state. Indeed $op("tr")(U^dagger R^2 U-R^2)=0$ by cyclicity of the finite trace. If the difference were negative semidefinite and strictly negative for even one state, its trace would be negative. Preparation, selection of a family of states, or environmental exchange therefore matters.

*Fix the current before predicting the moment.* Derive the field dependence and the mixing from a charge-conserving electron–photon law with the charge and mass taken from independent measurements. At present there are infinitely many choices of $eta$ and $p$ with the same product. A value of $eta$ chosen from $g/2$ uses up the very observation at issue. A falsifiable next calculation is the leading coefficient of $alpha/pi$ in $F_2(0)$, followed by the normalized shape at nonzero transfer, with finite-volume and discretization errors controlled.

*Connect internal structure to a local record.* Calculate a transition amplitude, a clock-count ratio or a scattering observable, including preparation and readout. Compare it with a published measurement or state a quantitative sensitivity requirement. The rank-one identity on page 3 and the linewidth on page 4 give two examples. The linewidth comparison uses measured values.

A fit to the measured moment would fix only $eta p=a_e$. Since $p<1/2$ for positive gap, explaining the entire anomaly in this two-configuration model requires $eta>2a_e$, about 0.00232. This is a necessary coupling contrast under the model assumptions. An independent microscopic calculation could rule out the construction by giving a smaller or oppositely signed contrast.

== Reproduction
The accompanying Python calculation uses the standard library, integer square roots and exact fractions. Run #raw("python3 -m quantum.energy_concentration.hajduch_coherent_response") from the project directory. It checks the finite-field formula against its bound for both signs of the field, the independently constrained phase fraction, and the three QED arithmetic intervals. Run #raw("python3 -m quantum.energy_concentration.hajduch_contraction") for the underlying linewidth enclosure. The PDF’s attached source archive includes these scripts, their project dependencies, the figure and the typesetting source.

== Primary sources
#src(fan)[X. Fan, T. G. Myers, B. A. D. Sukra and G. Gabrielse. “Measurement of the Electron Magnetic Moment.” Physical Review Letters 130, 071801 (2023).] Single-electron frequency ratio and linewidth.

#src(brodsky)[S. J. Brodsky, D. S. Hwang, B.-Q. Ma and I. Schmidt. “Light-cone representation of the spin and orbital angular momentum of relativistic composite systems.” Nuclear Physics B 593, 311–335 (2001).] One-loop spin-flip kernel.

#src(schwinger)[J. Schwinger. “On Quantum-Electrodynamics and the Magnetic Moment of the Electron.” Physical Review 73, 416–417 (1948).] Leading radiative correction.

#src(morel)[L. Morel, Z. Yao, P. Cladé and S. Guellati-Khélifa. “Determination of the fine-structure constant with an accuracy of 81 parts per trillion.” Nature 588, 61–65 (2020).] Independent rubidium-recoil input.
