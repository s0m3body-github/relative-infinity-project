#set document(title: "A finite phase law for two moving clocks", author: "Relative Infinity Project")
#set page(paper: "a4", margin: (x: 21mm, top: 19mm, bottom: 19mm), numbering: "1")
#set text(font: "Libertinus Serif", size: 12.1pt, fill: rgb("#182f36"))
#set par(leading: 0.57em, spacing: 0.78em)
#let blue=rgb("#145c72")
#let head(body)=block(above: 12pt, below: 4pt, text(size: 16pt,weight:"bold",body))
#let title(body)=block(above: 5pt, below: 11pt, text(size: 25pt,weight:"bold",body))
#let label(body)=text(font:"DejaVu Sans",size:8.8pt,weight:"bold",fill:blue,body)
#let note(body)=block(inset: 9pt, fill: rgb("#eef5f5"), body)
#let cite(body)=text(size:9.4pt,body)
#let tobar=link("https://arxiv.org/pdf/0912.2803")[Tobar et al., Physical Review D 81, 022003 (2010)]
#let brax=link("https://www.exphy.hhu.de/fileadmin/redaktion/Fakultaeten/Mathematisch-Naturwissenschaftliche_Fakultaet/Physik/AG_Schiller/older_publications/Braxmaier-2002-PRL10401.pdf")[Braxmaier et al., Physical Review Letters 88, 010401 (2002)]
#label[RELATIVE INFINITY PROJECT]
#title[A finite phase law for two moving clocks]
Hajduch’s proposal treats elapsed time as the change accumulated by a local physical process. Two colocated clocks can therefore ask a precise question. As the laboratory moves, does the ratio of their accumulated phases change? The finite law below predicts the *sign* of such a change for two specified clock modes. An optical measurement limits the size of the effect in a separate microwave measurement.

#head[Two local events define the reading]
At a local start and stop, record the unwrapped phases of two oscillators. Their ratio of increments is the clock observable. Imagine that both modes receive $N$ updates between the events. If each update advances phase $i$ by a fixed angle $theta_i$, then $Delta phi_1/Delta phi_2 = N theta_1/(N theta_2)$. A reduction in the common number of updates cancels exactly, even for finite $N>0$. The same cancellation holds for a varying sequence of scalar weights multiplying both phase angles.

#head[Put the speed budget into each rotation]
The project already uses the unit rotation $C(x)=(1-x^2+2 i x)/(1+x^2)$. For rational $x$, one update needs only rational arithmetic and preserves the norm exactly. Here we *postulate* that a physically elementary clock mode receives $C(q a_i)$ at each shared local update. Equivalently, its phasor obeys $Z'-Z=i q a_i(Z'+Z)$. The parameter $a_i$ fixes its baseline frequency. This midpoint rule treats the initial and final phasors symmetrically and reverses exactly when the sign changes.

Write $u=abs(bold(v)_"lab,CMB")^2/c^2$ and $q=sqrt((1-u)/(1-u_0))$. This uses the project's flat-space speed factor and adds the hypothesis that the cosmic microwave background defines the frame entering each gate. Gravity and other laboratory shifts are held fixed or treated as already corrected for this boost comparison. The model uses a local event index. There is no requirement for distant sites to update simultaneously.

#note[The new physical choice is where the slowdown acts. Reducing the common update count gives zero differential signal. Reducing the strength of each rotation changes its angle nonlinearly. The baseline clock identity permits both choices.]

#image("phase_sensitivity.svg", width: 98%, alt: "Fractional sensitivity of the phase step decreases smoothly from one to zero as the baseline angle increases from zero to pi.")
#cite[Predicted response of a single mode. The vertical axis gives the fractional change in its phase advance per fractional change in the strength of the gate.]

#pagebreak()
#label[DERIVATION]
#title[From one update to a clock ratio]
Let $T$ be the unknown spacing of local updates, expressed in baseline laboratory seconds at $u_0$. Equivalently, $1/(nu_i T)$ is the number of updates per baseline cycle of mode $i$. For nominal carrier $nu_i$, put $z_i=2 pi nu_i T$, with $0<z_i<pi$. The phase on this principal branch fixes $a_i=tan(z_i/2)$. Neither the measured boost coefficient nor the observed beat drift enters that calibration.

For any second setting the actual advance per update is $theta_i(u)=2 arctan(q a_i)$. For a faster carrier $F$ and a slower one $L$, the exact fractional change in their frequency ratio is

$ 1 + D(u) = (theta_F(u) / z_F) / (theta_L(u) / z_L). $

An observation window with varying speed uses the sum of the individual angles on each path. A frequency measurement samples the local slope of those sums. Differentiation here identifies the coefficient of the published linear waveform. The law of a single update and the finite two-setting observable above require no differential equation.

Since $dif theta_i / dif (ln q)=sin theta_i$, the fractional sensitivity per mode is $sin(theta_i)/theta_i$. Set $S(z)=sin(z)/z$. At calibration, the coefficient of $Delta u$ for the fast/slow ratio is

#note[$ P_(F/L) = (S(z_L) - S(z_F))/(2(1-u_0))
  = (pi^2 (nu_F^2-nu_L^2) T^2)/(3 (1-u_0)) + O(z_F^4). $]

On $(0,pi)$, $S$ decreases because $sin z-z cos z$ starts at zero and has positive derivative $z sin z$. Both clock phases per update decrease as speed rises. The higher-frequency mode loses a smaller *fraction* of its phase, so its ratio to the lower one increases. The sign and the leading frequency-squared dependence follow without fitting separate sensitivities.

#head[Which phase receives the gate?]
A divider sends $phi$ to $phi/m$ and a multiplier sends it to $m phi$. Both preserve fractional frequency changes under ideal locking. A nonlinear rule applied afresh at every readout frequency would give conflicting predictions for the same apparatus. Indeed $C(a)C(b)=C((a+b)/(1-a b))$. Applying $q$ before composition gives a denominator $1-q^2 a b$ instead of $1-a b$. The two orders generally disagree. We assign the gate to the physical carrier and propagate its phase through the readout. Extending this construction to multilevel atoms requires a consistent law for the underlying state phases.

#pagebreak()
#label[PUBLISHED MEASUREMENTS]
#title[Two ways of reading the same speed effect]
#head[Paris · sapphire and hydrogen]
The sapphire resonance ran at 11.932 GHz. The hydrogen maser used the ground-state hyperfine transition near 1.420406 GHz. Its 100 MHz output was multiplied to 12 GHz before mixing. Equation 8 gives the signed sapphire-minus-maser coefficient. From 2002–2008 data the authors report *$(−4.8 ± 3.7) times 10^(-8)$* combined, with individual sidereal and annual values $(−1.7 ± 4.0) times 10^(-8)$ and $(−23 ± 10) times 10^(-8)$. The annual component alone lies 2.3 standard errors below zero. Its nominal two-sided 95% interval excludes this branch’s positive sign. The published combined interval includes zero and small positive values. #cite[#tobar, §§II–III. #link("https://tf.nist.gov/general/pdf/2060.pdf")[Hydrogen carrier measurement].]

Inverting the positive endpoint $2.452 times 10^(-8)$ of the combined Gaussian interval gives about *7.3 femtoseconds* as the upper allowed spacing. Using the 11.932/12 readout gain explicitly shifts the endpoint from 7.287 to 7.308 fs.

#head[Konstanz · optical cavity and iodine]
In a separate 190-day experiment, one laser followed a 282 THz cavity mode. Another was locked through its second harmonic to an iodine transition near 564 THz. Both electronic beat inputs were near 282 THz. The underlying phase frequencies differ by a factor of two. #cite[#brax, Fig. 1 and pp. 2–3.]

#align(center)[#table(columns:(auto,auto,auto),stroke:none,inset:(x:8pt,y:3pt),
  [*Carrier*],[*Readout operation*],[*Compared phase*],
  [Cavity · 282 THz],[Locked laser],[$phi_C$],
  [Iodine · 564 THz],[Second-harmonic lock],[$phi_I/2$])]

The published annual speed coefficient was *$(1.9 ± 2.1) times 10^(-5)$*. Projecting its two-sided Gaussian interval onto the magnitude gives $abs(P) <= 6.016 times 10^(-5)$, independent of the beat sign. At the nominal carrier frequencies, inverting the same finite law gives *$T$ below about 8.8 attoseconds*. The clock scale is common across the laboratories by hypothesis. Absolute frequencies, environmental shifts and statistical errors retain the precision of the original measurements.

#note[The optical limit implies a Paris coefficient between zero and about $3.6 times 10^(-14)$. That is about one millionth of the Paris standard error. A universal common slowdown and this constrained phase law would both have escaped detection in the combined microwave result.]

#pagebreak()
#label[MATHEMATICAL AND EMPIRICAL SCOPE]
#title[What the limit means]
The optical number can be stated without positing a universal second. If the model assigns the same baseline interval to these carriers, it requires roughly *80 million or more local updates per hydrogen-maser cycle*. This observation-conditioned bound is specific to the proposed gate and the assignment of its carriers. The experiment measured a beat frequency. It did not count the hypothesized updates.

#head[Finite numerical certificate]
Let $z=2 pi nu_F T$, $r=nu_L/nu_F$. In the expression for $S(r z)-S(z)$ the alternating terms begin with $(1-r^2) z^2/6$, $-(1-r^4) z^4/120$ and $(1-r^6) z^6/5040$. The two-term and three-term sums bracket the result on the branch used here. Their magnitudes decrease because the ratio of consecutive terms is at most $(1+r^2)pi^2/20<1$ for the two measured pairs.

The two-term bound on the full branch excludes any second allowed region with $z>=0.1$. On $0<z<=0.1$ the derivative is positive, as bounded by $(1-r^2) z/3 - (1-r^4)z^3/30$. Integer bisection terminates at a one-zeptosecond bracket. Rational bounds on $pi$ and outward rounding enclose the arithmetic error. Extra printed digits in the CSV files locate a numerical crossing at fixed inputs.

The exact ratio also bounds the use of a linear waveform. Over $0<=u<=2.1 times 10^(-6)$ and at the allowed optical edge ($z<0.04$), any local secant sensitivity differs from its leading quadratic value by less than 0.02%. This is a bound on the model waveform. The observational comparison uses the published fitted coefficients and their errors. The two papers' time series were not refitted here.

#head[What remains to derive]
A genuine universal claim needs to specify why the optical mode and the molecular transition each receive one elementary rotation. The cavity also admits a description by light propagation and mirror phases. The iodine transition admits a description by differences of molecular energy levels. A law for fields, matter, and their coupling must give equivalent readings from these descriptions. The phase-composition test on page 2 identifies exactly where a naive extension would fail.

The interval is a parameter of this physical candidate. If the rotation is used solely to approximate continuous dynamics, its size is a numerical choice. The measured coefficients are also compatible with the common-count rule, which gives zero at every spacing. Nothing in this calculation determines a universal energy capacity or favors Hajduch over special relativity. The model was developed with the Paris result known, and the two campaigns are used separately.
