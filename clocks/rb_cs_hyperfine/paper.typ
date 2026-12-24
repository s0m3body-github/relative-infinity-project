#set document(title:"Can the Sun change the ratio of two local clocks?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:20mm,top:18mm,bottom:18mm),numbering:"1")
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#243642"))
#set par(leading:.60em,spacing:.72em)
#let teal=rgb("#145b6c")
#let title(body)=block(above:6pt,below:13pt,text(size:25pt,weight:"bold",body))
#let sub(body)=block(above:11pt,below:9pt,text(size:16pt,weight:"bold",body))
#let label(body)=text(font:"DejaVu Sans",size:9pt,fill:teal,weight:"bold",body)
#let note(body)=block(inset:10pt,fill:rgb("#edf4f5"),body)
#let src(url,body)=link(url,text(fill:teal,body))
#let guena=src("https://arxiv.org/pdf/1205.4235")[Guéna et al., Fig. 3 and Eq. 4 (2012).]
#label[RELATIVE INFINITY PROJECT · NOVEMBER 2026]
#title[Can the Sun change the ratio of two local clocks?]
Rubidium and cesium clocks can count cycles against the same microwave oscillator. As Earth moves around the Sun, a change shared by every local process cancels in the ratio of the counts. Hajduch's proposal leaves a sharper question. Could the solar gravitational field also change the interaction between an electron and its nucleus in a way that distinguishes the two atoms?

#note[A finite model with the same response on each electron–spin pair gives *exactly zero annual change* in the ratio. Applying an interaction to the total nuclear spin can produce a change. The fountain data exclude one specified version of that interaction. The current 5D rules allow both kinds of coupling.]

#sub[What the fountains measured]
Over 14 years the Paris fountain ensemble compared the ground-state hyperfine frequencies of rubidium-87 and cesium-133. The authors corrected systematic shifts and took ratios over shared 864-second intervals. They measured a fractional annual semiamplitude of $(0.18 plus.minus 1.71) times 10^(-16)$, positive for a rise at perihelion. Our refit to all 24 points in their original vector figure gives $(0.21 plus.minus 1.71) times 10^(-16)$. #guena

#image("fountain.svg",width:100%)
#text(size:9.5pt)[Left, ratio offsets and published error bars recovered from the figure. Subtracting the fitted intercept leaves the comparison unchanged. Right, the published amplitude and fits with different assumptions. Bars show one standard error. These estimates reuse the same campaign.]

Using Earth–Sun distances at the plotted dates gives $(0.18 plus.minus 1.69) times 10^(-16)$. Omitting 2010 increases the uncertainty to $4.07 times 10^(-16)$. The original systematic covariance and individual interrogation windows cannot be recovered from the figure. #src("https://ssd.jpl.nasa.gov/horizons/manual.html")[JPL Horizons.]

#pagebreak()
#label[FINITE DERIVATION]
#title[Two ways for a local field to act on spin]
Let $K=bold(I) dot bold(J)$ in units of $ℏ^2$, where $I$ is nuclear spin and $J=1/2$ is electron angular momentum. The zero-bias clock eigenvalues are $k_- = -(I+1)/2$ and $k_+ = I/2$. Their separation is 2 for rubidium and 4 for cesium. If the local spin energy is $C_i + A_i K$, the frequency ratio is $R=A_("Rb")/(2A_("Cs"))$. Spectroscopy at one setting calibrates both spin energies. #src("https://steck.us/alkalidata/index.html")[Hyperfine structure of the two alkalis.]

#sub[A finite pair model]
Represent nuclear spin by $N=2I$ spin halves in their symmetric subspace. Let $T_a$ be the electron spin dotted with constituent spin $a$. The sum of these pair operators is $K$. A single pair has only two eigenvalues, $-3/4$ and $+1/4$. Any common real function of the pair operator therefore has the exact form $F_x (T_a)=a(x) bold(1)+b(x) T_a$, where $b$ is the difference between the two function values. The local field is $x$.

Summing the pair energies gives
$ H_i (x) = (C_i+N_i A_i a(x)) bold(1)+A_i b(x)K_i. $
Both gaps acquire exactly the factor $b(x)$. Their ratio stays fixed for every pair of settings where the gaps remain positive. This conclusion assumes a common pair law, fixed spin representations and fixed spatial matrix elements. The representations with three and seven spin halves encode angular momentum. They are idealizations of nuclear structure.

#sub[A coupling to the whole spin]
Consider the alternatives $H_i (x)=C_i+A_i[K_i+lambda x P(K_i)]$. At calibration $x=0$ all of them give identical energies. For a specified $P$, the fractional slope of each gap per unit $lambda$ is the divided difference of $P$ on the two clock eigenvalues.
#align(center)[#table(columns:(1fr,1fr,1fr,1.2fr),inset:5pt,stroke:.4pt+rgb("#bbc9ce"),
[*Function*],[*Rubidium*],[*Cesium*],[*Difference*],
[$1$],[0],[0],[0],[$K$],[1],[1],[0],[$K^2$],[−1/2],[−1/2],[0],[$K^3$],[19/16],[67/16],[−3])]
Powers through two cancel from the ratio. The cubic on the sum introduces products involving more than one constituent. The exact fractional change in $R$ from calibration is
$ frac(R(x)-R(0),R(0))=frac(-3 lambda x,1+(67/16)lambda x). $
On the individual pairs the same cubic has slope $7/16$ for both isotopes. Their difference depends on a physical choice of which spins participate in one interaction.

#pagebreak()
#label[PHYSICAL INPUT AND MECHANICAL CHECK]
#title[What can the comparison decide?]
Define $x$ through a sourced finite field on shells around the Sun. For shells with physical radii $rho_j$ and $rho_(j+1)$ the scalar drop is $mu(1/rho_j-1/rho_(j+1))$, with $mu=G M_(sun)/c^2$. Supply an outer boundary value and subtract the field at the calibration radius of 1 au. The shell sum gives $x=mu(1/rho-1/rho_("ref"))$. Relabeling the shells or shifting the field and its reference by the same constant preserves the local prediction. This is a weak, static monopole completion. Coupling this scalar to spin is an added physical assumption.

With unit coefficient, the total-spin cubic predicts an annual semiamplitude of *−4.95 × 10⁻¹⁰* using the authors’ solar potential semiamplitude. The larger absolute endpoint of the published amplitude plus or minus 1.96 standard errors is *3.53 × 10⁻¹⁶*. Their ratio is about 1.4 million. The paper's dimensionless differential slope $(0.11 plus.minus 1.04) times 10^(-6)$ translates to a nominal 95% interval of $[-7.16,+6.43] times 10^(-7)$ on $lambda$ for this specific cubic on the total spin. The comparison is retrospective. #guena

#sub[The cost of moving a clock state]
Let $f$ convert stationary local energy to a common reference. The work supplied to transport an atom in state $F$ between two sites is exactly $W_F=f_2 E_F (x_2)-f_1 E_F (x_1)$. For the total-spin cubic its additional work over the calibration Hamiltonian is
$ Delta W_F=lambda A_i k_F^3 (f_2 x_2 - f_1 x_1). $
For the cubic acting on individual pairs, replace $k_F^3$ by $-3N_i/32+7k_F/16$. For example, the normalized lower-state work coefficient for rubidium is $-125/128$ for the total-spin cubic and $-53/128$ for the pair cubic, in units of the reference gap. Both formulas give exactly the redshifted gap difference on subtracting the lower-state work from the upper-state work. The fountain measures transition phases. The full scalar rest energy would also be needed to predict an absolute acceleration.

#note[The new result identifies where a microscopic theory must make a choice. A universal interaction on individual spin pairs protects the clock ratio. A rule on the assembled nucleus can distinguish isotopes. The finite 5D bookkeeping and a calibration spectrum alone cannot select between these cases.]
