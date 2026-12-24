#set document(title: "Two local clocks in the changing solar potential", author: "Relative Infinity Project")
#set page(paper:"a4",margin:(x:21mm,top:18mm,bottom:17mm),numbering:"1")
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#1c3039"))
#set par(leading:.58em,spacing:.80em)
#let teal=rgb("#165e79")
#let label(body)=text(font:"DejaVu Sans",size:9pt,weight:"bold",fill:teal,body)
#let title(body)=block(above:4pt,below:10pt,text(size:25pt,weight:"bold",body))
#let sub(body)=block(above:8pt,below:3pt,text(size:14pt,weight:"bold",body))
#let note(body)=block(inset:9pt,fill:rgb("#eef4f5"),body)
#let ref(url,body)=link(url,text(fill:teal,body))
#let filz=ref("https://journals.aps.org/prl/supplemental/10.1103/PhysRevLett.130.253001/supp.pdf")[Filzinger et al., Supplement, Fig. 1 and Eq. 2.]
#let lange=ref("https://doi.org/10.1103/PhysRevLett.126.011102")[Lange et al., Phys. Rev. Lett. 126, 011102 (2021).]
#label[RELATIVE INFINITY PROJECT · NOVEMBER 2026]
#title[Two local clocks in the changing solar potential]
As Earth approaches the Sun, does one electronic process in a ytterbium ion speed up relative to another? Hajduch’s universal local process rate gives an exact answer. If every internal process advances by the same fraction, the ratio stays fixed. A different answer requires a physical change inside the ion. Here we derive what such a change would measure and test one proposed law against existing clocks.

#sub[What was measured]
Germany’s national metrology institute, PTB, compared the electric-octupole transition (E3) with the electric-quadrupole transition (E2) of ytterbium-171 ions. The earlier work mainly used two co-located ion clocks. From September 2020 the group alternated the two interrogations on one ion. Both transitions start from the same electronic ground state. Each local ratio can be recorded before the readings from different seasons are brought together. #filz

#note[The annual fractional change fitted to 69 published points is *$(−2.74 ± 3.45) times 10^(-18)$*. Positive means the E3/E2 ratio rises near perihelion. Zero is consistent with the record. A specific added coupling predicts *$+5.66 times 10^(-18)$*, a rise that is mildly disfavored.]

#image("annual_ratio.svg",width:100%)
#text(size:9.5pt)[The left panel folds the measurements by orbital phase. The small gray points are the 69 plotted ratio centers. Dark dots are weighted means in eight phase bins, with one-standard-error bars. Both curves show their annual components. The right panel gives fitted cosine amplitudes with nominal 95% intervals after omitting one calendar year at a time. There were no plotted points in 2019. Dotted and dashed lines denote the two fixed predictions.]

#sub[What this establishes]
A universal process rate and local position invariance in general relativity give the same answer here. The measurement can discriminate between proposed interactions if they change one transition relative to the other. At this precision, the choice of that interaction already has observable consequences.

#pagebreak()
#label[FINITE MATTER AND FIELD RULES]
#title[What gravity fixes in a local cell]
Let $G_3$ and $G_2$ be the positive, unwrapped phase gaps that drive the observed transitions of one matter update $U$. A local block with $p$ delivered updates in $d$ opportunities multiplies each gap rate by $p/d$. At each setting the E2 phase is the reference. Between two settings the finite double ratio is
$ (G_(3,1) G_(2,0))/(G_(2,1) G_(3,0)) = 1. $
This identity assumes all matter shares the change in count and its update per delivered event is fixed. It applies to positive counts without a global synchronizer or a calculation of the absolute spectrum.

#sub[One finite square separates two physical measurements]
In a local cubic grid let $S$ multiply the cell side and $f$ multiply local energies when expressed in reference-event units. With displacement flux and magnetic flux through physical faces as variables, volume divided by face area squared scales as $1/S$. Isotropic Maxwell energy therefore gives both squared fluxes the weight $s=f/S$, normalized to unit vacuum values. Assume fixed elementary charge and quantization.

Let $e$ and $b$ be the electric and magnetic energy weights. On a square, opposite unit charges can route fluxes $j$ and $1-j$ along the two paths. Their energy is $e[j^2+(1-j)^2]$, with minimum $e/2$. The square’s circulation mode has squared frequency $4e b$. A midpoint update of step $ell$ has determinant one and half-trace $(1-ell^2 e b)/(1+ell^2 e b)$. Its phase therefore measures the product of the weights. The pair
$ e = s h, quad b = s/h, quad h>0 $
gives exactly the same wave phase for every $h$ at fixed geometry. The charge energy changes in proportion to $h$. In the long-wavelength, weak-field limit, the Coulomb energy in photon units scales as $e/sqrt(e b)=h$. With the same physical charge convention at both settings and $h(0)=1$, the effective fine-structure constant satisfies $alpha(u)/alpha(0)=h(u)$.

#sub[An explicit additional law]
Define positive solar depth $u=G M_(sun)/(r c^2)$ with zero at infinity. The project’s spherical reference has $S=(1+u/2)^2$ and $f=(1-u/2)/(1+u/2)$ in isotropic coordinates. *Postulate* that their product sets the vacuum impedance. This gives
$ h=f S=1-u^2/4, quad (dif ln alpha)/(dif u) = (-u/2)/(1-u^2/4). $
At 1 au the slope is $−4.94 times 10^(-9)$. The calculated atomic sensitivity $K=(dif ln R)/(dif ln alpha)=-6.95$ makes E3/E2 increase as Earth moves inward. The quadratic dependence sets the small magnitude. All other local interactions are held fixed. The static reference geometry and the atomic sensitivity are inputs. #lange

#pagebreak()
#label[MEASUREMENT AND VERDICT]
#title[Putting both laws against the record]
We recovered the 69 centers and total error bars from the authors’ vector figure. The ordinate is an absolute ratio difference. Dividing by $R_0=0.932829404530965376$ gives a fractional change. The fixed-phase model fits a constant plus a cosine peaking at the January 2018 perihelion. The ephemeris fit uses the Earth–Sun distance at each recorded epoch. Each fixed prediction receives the same free constant offset. #filz

#align(center)[#table(columns:(2.05fr,1.2fr,.95fr),inset:6pt,stroke:0.4pt+rgb("#bdcbd0"),
[*Model or fit*],[*Amplitude*  $(10^(-18))$],[*$chi^2$ / d.o.f.*],
[Annual cosine],[−2.74 ± 3.45],[74.01 / 67],
[Free ephemeris amplitude],[−2.84 ± 3.48],[73.97 / 67],
[Common local rate],[0 fixed],[74.64 / 68],
[Solar $h=f S$],[+5.66 fixed],[79.95 / 68])]
Amplitudes are signed half-changes. The model uses $R(r)/R(1 "au")=[h(r)/h(1 "au")]^K$. The reported model amplitude is half the 2018 perihelion-to-aphelion difference, in units of the ratio at 1 au. Rational integer-power inequalities enclose the linearization error below $10^(-34)$ in fractional ratio on all evaluated dates, conditional on constant $K$. The orbital distances are auxiliary ephemeris inputs. #ref("https://ssd-api.jpl.nasa.gov/doc/horizons.html")[JPL Horizons.] #ref("https://ssd.jpl.nasa.gov/astro_par.html")[JPL astrodynamic parameters.]

#sub[How much weight can the difference bear?]
The common rate is 0.82 standard errors from the free ephemeris fit. The added law is 2.44 standard errors away. The annual cosine’s nominal 95% interval is $[−9.50,+4.02] times 10^(-18)$. Including linear drift gives $−2.94 ± 3.46$ in the same units. Omitting 2022 gives $−6.32 ± 7.83$, an interval wide enough to contain both predictions at 95%. The fit assumes independent errors with the experiment’s plotted reproducibility allowance. Digitization supplies representative dates and error bars. The full covariance and individual interrogation windows are unavailable in the figure. The nonzero rule was selected with the published result already known.

An independent dysprosium clock comparison has a reported uncertainty of $5.2 times 10^(-7)$ in the solar-potential coupling to $alpha$, about 105 times this law’s predicted slope at Earth. It cannot distinguish the two laws at the required precision. #ref("https://arxiv.org/abs/1304.6940")[Leefer et al., Phys. Rev. Lett. 111, 060801 (2013).]

The estimate uses the isolated solar potential with a boundary at infinity. Coupling to a sum of potentials would add cross terms to $u^2$. A differential dependence on heliocentric speed squared would also track inverse radius along a Kepler orbit. Using $f S$ as a physical coupling further requires an operational definition of the spatial ruler.

#note[The unresolved quantity is the electrostatic energy of a fixed unit charge divided by a photon energy in the same local cell. A derivation of how that dimensionless ratio changes with external gravity would select $h$ independently of clock measurements. The present data support the zero prediction and put pressure on one proposed nonzero law.]
