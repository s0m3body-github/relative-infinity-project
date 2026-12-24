#set document(title: "Which phase does a local clock count?", author: "Relative Infinity Project")
#set page(paper: "a4", margin: (x: 22mm, top: 20mm, bottom: 19mm), numbering: "1")
#set text(font: "Libertinus Serif", size: 12pt, fill: rgb("#192f38"))
#set par(leading: 0.60em, spacing: 0.85em)
#let blue=rgb("#155b71")
#let title(body)=block(above: 5pt,below: 12pt,text(size: 25pt,weight:"bold",body))
#let head(body)=block(above: 10pt,below: 3pt,text(size: 15.4pt,weight:"bold",body))
#let label(body)=text(font:"DejaVu Sans",size:9pt,weight:"bold",fill:blue,body)
#let aside(body)=block(inset:10pt,fill:rgb("#eef4f4"),body)
#let cite(body)=text(size:9.7pt,body)
#let water=link("https://pmc.ncbi.nlm.nih.gov/articles/PMC7136255/")[Tóbiás et al., Nature Communications 11, 1708 (2020)]
#let paris=link("https://arxiv.org/pdf/0912.2803")[Tobar et al., Physical Review D 81, 022003 (2010)]
#let optical=link("https://doi.org/10.1103/PhysRevLett.88.010401")[Braxmaier et al., Physical Review Letters 88, 010401 (2002)]
#label[RELATIVE INFINITY PROJECT]
#title[Which phase does a local clock count?]
A cavity can be described by light making repeated trips between mirrors or by a field oscillating in a mode. A molecular frequency can be measured directly or reconstructed from transitions through other levels. A physical update law has to give the same reading by either route. This requirement resolves a choice left open in the earlier Hajduch clock paper.

#head[One state update, many possible readings]
Take two local gate events delimiting a readout window. Let $U$ be one reversible update of the finite matter and field degrees of freedom at a fixed setting. Write its eigenvalues as $exp(-i phi_a)$. A readout operator $D$ couples two states when $D_(b a)$ is nonzero. For a system prepared in eigenstate $a$, its dipole correlation after $n$ local events has the spectral form

$ C_a(n)=sum_b abs(D_(b a))^2 exp(-i n(phi_b-phi_a)). $

Thus the observable phase is a difference of state eigenphases with a physical coupling to the detector. Preparation, line strength, linewidth and the lock select which resonance is followed. Multiplying every eigenvalue by the same phase cancels. Changing basis leaves the correlation invariant when the state and detector are transformed together. Adding an independent spectator also cancels if the joint update factors. For strong light–matter coupling one diagonalizes the joined system. The separate field and atom formulas on page 3 are its weak-probe descriptions.

#head[A finite common-count completion]
Let each clock have its own physical update, and let both receive the same count. During a block of $d$ opportunities let each execute $p$ updates, so its finite propagation is $U^p$. Relative to $U^d$, every unwrapped gap phase in that block is multiplied by $p/d$. For two working clocks with a positive number of updates the ratio is unchanged. A sequence of blocks works by counting all delivered updates. The prediction for the extra differential boost coefficient is *zero*. This construction allows completely local elapsed counts and needs no synchronization between laboratories.

#aside[This fixes how the observable is extracted in a consistent model. Whether motion also changes an internal interaction is a further physical hypothesis. The clock readings can constrain that hypothesis once the interaction is named.]

#pagebreak()
#label[CONSISTENCY OF THE UPDATE]
#title[A three-level test of the earlier rule]
Let the positive baseline phase advances of two adjacent transitions be $x$ and $y$, unwrapped on a common branch. A universal function $F_q$ that acts independently on each transition must obey

$ F_q(x+y)=F_q(x)+F_q(y). $

At any finite resolution with elementary unwrapped increment $epsilon$, induction gives $F_q(k epsilon)=k F_q(epsilon)$ wherever the intermediate increments are in the domain. For rationally commensurable phases this is a common proportional factor. A continuous extension gives the same result for real phases. A finite set of unrelated measured gaps alone does not establish those assumptions for all conceivable systems.

#head[An exact failure of positivity]
The earlier carrier law used $C(a)=(1+i a)/(1-i a)$ with half-angle tangent $a$. It sends $C(a)$ to $C(q a)$. Give each adjacent gap in a three-level system $a=1/3$. Their combined half-angle tangent at baseline is $3/4$. Set $q=1/2$ as an algebra test. The two-step coherence multiplier is $C(1/6)^2$, while the direct multiplier is $C(3/8)$. They differ.

Prepare the equal superposition of the three states and keep populations and coherence magnitudes fixed, as required by this pure phase prescription. Its diagonal populations are $1/3$. If the adjacent multipliers are $p,p$ and the direct one is $r$, the resulting density-matrix determinant is
$ det rho = -abs(p^2-r)^2/27 = -12/99937. $
The negative determinant is impossible for a density matrix. This example uses exact rational complex arithmetic. It rules out independently applying the prescription to *all* transition gaps of a coherent multilevel system. It leaves open physically specified state or interaction updates.

#head[Why putting a scalar gate on every energy needs care]
Applying the same nonlinear Cayley gate to each absolute energy would give a gap multiplier $C(E_b) / C(E_a)$ in dimensionless units. Shifting the energy origin by an arbitrary constant generally changes this ratio. Likewise a spectator energy added to both arguments would alter the local line if one first formed the total energy and then applied that gate. Level differences, independent subsystem composition and local interaction operators avoid these ambiguities.

#pagebreak()
#label[FIELD AND MATTER]
#title[Deriving what the apparatus follows]
#head[Optical cavity · poles of a local field update]
Fold an ideal one-dimensional reflected ray into a cyclic line of $L$ directed links. Two reflections are included in a round trip, with net mirror phase set to zero. Shifting each field amplitude to the next link is a local unitary permutation. After $L$ updates a pulse returns, giving $z^L=1$ for the mode multiplier $z$. The same equation follows by diagonalizing the shift. A port at which a mode has nonzero amplitude can drive or detect it.

To check the equivalence with a material scatterer present, let the returning field $f$ exchange excitation with a local amplitude $m$. Their update is $(c f-s m, h(s f+c m))$ with $c^2+s^2=1$ and $abs(h)=1$. Eliminating the links gives
$ (z^L-c)(z-h c)+h s^2=0. $
The code applies the expanded polynomial to every basis vector of the full one-excitation update. It vanishes exactly. With coupling set to zero ($c=1$), the result factors into the bare cavity and material poles. The worked line is an ideal cavity model. The frequencies of the actual resonators include dielectric, coating and geometric responses.

#head[Molecule · poles of a local dipole response]
For iodine, take finite radial grids for two electronic manifolds $X$ and $B$. In each rotational sector the effective energy matrix contains nuclear kinetic energy, the potential curve, centrifugal energy and the relevant hyperfine terms. The optical dipole $d(R)$ connects manifolds at the same nuclear separation with the appropriate angular selection factors. If $v_a$ and $v_b$ are the coupled eigenvectors, its line strength is proportional to $abs(v_b^dagger d v_a)^2$, and its weak-probe line is at the corresponding eigenphase difference. The grid and its eigenbasis give the same correlation. An exact two-site calculation in the companion code checks this equivalence including an arbitrary common phase.

In Konstanz one laser followed the cavity and the second harmonic of another followed iodine. Since the generated harmonic has phase $2 phi_L$ plus the conversion phase, ideal locking gives $2 Delta phi_L=Delta phi_(b a)$ for a stable conversion phase. The readout therefore divides the molecular gap phase by two. This follows from the light–matter coupling and the harmonic readout. The iodine potentials and mirror response have not been computed from Hajduch’s five components. #cite[#optical, Fig. 1.]

#pagebreak()
#label[MEASURED PHASE COMPOSITION]
#title[One frequency gap, two measured routes]
Tóbiás and colleagues measured 156 water transitions using cavity-enhanced saturation spectroscopy referenced to a frequency comb. Their source data also list 28 experimental literature lines. We used the measured centers and individual uncertainties to test whether they can be differences of one set of level frequencies. This tests the composition requirement at laboratory conditions. It does not supply a velocity scan.

#image("water_loop.svg",width:100%,alt:"Four measured transitions connect two lower water states to two upper states. The signed sum follows a closed loop.")
#cite[One four-edge loop. Each arrow points from the lower to the upper level. Signed labels are the line IDs in the authors’ measurement table. The parenthesis denotes the vibrational state, followed by rotational quantum numbers.]

The signed frequency sum $-nu_63+nu_69+nu_72-nu_89$ is *$+0.70 ± 6.76$ kHz*. Each contributing line is near 216 THz. The three-line route predicts line 89 at 217,284,234,690.7 kHz. Its directly measured center is 217,284,234,690.0 kHz with 2.4 kHz individual uncertainty. The quoted 6.76 kHz combines all four individual errors under the independence assumption.

#align(center)[#table(columns:(auto,auto,auto,auto,auto),stroke:none,inset:(x:7pt,y:3pt),
  [*Source*],[*Lines*],[*Levels*],[*Independent loops*],[$chi^2$],
  [New measurements],[156],[152],[12],[2.85],
  [With literature],[184],[160],[26],[9.63])]

For each connected group a spanning tree fixes reference paths. Every extra measured edge closes one loop. With $B$ the signed cycle matrix and $V$ the diagonal line-error covariance, the vector of all residuals has covariance $B V B^T$. This counts each measured line once while retaining correlations between overlapping loops. The 26 contrasts are linearly independent. They can be statistically correlated. The relatively low chi-square is consistent with small residuals compared with the supplied errors. The original team also used loops when validating its assignments and centers. Unknown correlations between original line errors limit a statistical interpretation. #cite[#water, Methods and Source Data 1–2.]

#pagebreak()
#label[WHAT THE CLOCKS ALREADY DECIDE]
#title[An interaction-specific rule faces a measurement]
In ground-state hydrogen the leading spin interaction is $H_"hf"=J bold(I) dot bold(S)$ for two dimensionless spins of one half. Total spin diagonalizes this operator. The triplet energy is $J/4$, the singlet energy $-3J/4$, and the magnetic-dipole maser line between their $m_F=0$ states has gap $J$. This identifies an interaction whose effect on the maser can be calculated. Weak bias-field, cavity-pulling and other apparatus corrections are idealized at their controlled values. #cite[#link("https://doi.org/10.1103/PhysRev.138.A972")[Kleppner et al., hydrogen-maser principles and techniques].]

As an explicit hypothesis, give this interaction an extra factor $1+lambda(q-1)$, where $q=sqrt((1-u)/(1-u_0))$, $u=abs(bold(v)_"lab,CMB")^2/c^2$ and $u_0=1.6 times 10^(-6)$. Let the cavity have only the common response. The baseline frequencies calibrate the unperturbed phases. The exact sapphire/hydrogen frequency ratio divided by its baseline value now becomes $1/(1+lambda(q-1))$. Its speed coefficient is
$ P = lambda/(2(1-u_0)). $
A full additional slowdown, $lambda=1$, predicts *$+0.5000008$*. The published Paris result was *$(−4.8±3.7) times 10^(-8)$*. Thus the data rule out that placement and strength of the extra factor. For this isolated coupling, projection of the two-sided Gaussian 95% interval gives approximately $−2.411 times 10^(-7) <= lambda <= 4.91 times 10^(-8)$. The code also provides results with the explicit 11.932/12 GHz readout gain. #cite[#paris, Eq. 8 and §§II–III.]

#head[What the optical result bounds now]
A state-based law can shift the whole excited electronic manifold by an extra energy $h delta nu_B(u)$. It leaves closed state-phase sums intact. With a fixed cavity and all other shifts common, the beat responds to the slope of the added frequency divided by the iodine gap. The published Konstanz coefficient $(1.9±2.1) times 10^(-5)$ gives a conservative magnitude envelope of $6.016 times 10^(-5)$ for that fractional slope per unit $u$, using the same Gaussian convention. It bounds an interaction response without assigning a duration to an update. #cite[#optical.]

#aside[The earlier 8.8-attosecond ceiling follows if each of two selected carriers independently receives the assumed midpoint phase gate. The state-update derivation gives no general bound of that kind. The next missing physical input is a law for how motion changes specific material and field interactions. Identical baseline spectra and correct phase composition leave those changes underdetermined.]
