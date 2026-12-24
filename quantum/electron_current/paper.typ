#set document(title:"Can a finite local current explain the electron magnetic moment?",author:"Relative Infinity Project",keywords:("Hajduch","finite mathematics","electron","charge conservation","magnetic moment"))
#let ink=rgb("#183749")
#let teal=rgb("#006e64")
#let muted=rgb("#495e68")
#let wash=rgb("#edf4f1")
#set page(paper:"a4",margin:(x:21mm,top:20mm,bottom:20mm),header:context if counter(page).get().first()>1 {text(font:"Noto Sans",size:8pt,fill:muted)[Relative Infinity Project #h(1fr) Finite local currents and electron magnetism]},footer:context {line(length:100%,stroke:.45pt+rgb("#b9cdc8"));v(2pt);text(font:"Noto Sans",size:8pt,fill:muted)[Hajduch research paper · November 2026 #h(1fr) #counter(page).display()]})
#set text(font:"Libertinus Serif",size:11.7pt,fill:ink,lang:"en")
#set par(leading:.61em,spacing:.80em)
#show heading.where(level:1): it => block(above:0pt,below:9pt,sticky:true,text(size:23pt,weight:"semibold",it.body))
#show heading.where(level:2): it => block(above:7pt,below:4pt,sticky:true,text(font:"Noto Sans",size:11.4pt,weight:"bold",fill:teal,it.body))
#show link: set text(fill:teal)
#let boxeq(body)=block(width:100%,inset:8pt,fill:wash,radius:3pt,body)
#let sm(body)=text(font:"Noto Sans",size:9pt,fill:muted,body)
#let fig(file,cap,w:98%)=figure(image("figures/"+file+".svg",width:w),caption:cap)
#set table(stroke:none,inset:(x:5pt,y:4pt),align:left+horizon,fill:(x,y)=>if y==0 {teal} else if calc.odd(y) {wash} else {white})
#let th(body)=text(font:"Noto Sans",size:9pt,weight:"bold",fill:white,body)
#let thesis=link.with("https://cfp.physics.northwestern.edu/documents/2022_Fan_Thesis.pdf")
#let fan=link.with("https://doi.org/10.1103/PhysRevLett.130.071801")
#let han=link.with("https://doi.org/10.1103/PhysRevA.83.052122")
#let sw=link.with("https://doi.org/10.1103/PhysRev.73.416")
#let rb=link.with("https://doi.org/10.1038/s41586-020-2964-7")
#let cs=link.with("https://doi.org/10.1126/science.aap7706")
#text(font:"Noto Sans",size:10pt,weight:"bold",fill:teal)[HAJDUCH / FINITE MATHEMATICS]
#v(4pt)
#text(size:32pt,weight:"semibold")[Can a finite local current explain the electron magnetic moment?]
#v(3pt)
#sm[Relative Infinity Project · Research paper and data release · 28 November 2026]

== Abstract
Hajduch proposes that energy can concentrate around a centre defined by the system itself. To turn this idea into an electromagnetic calculation, we give charge two concentric paths, specify the allowed transfers, and derive the magnetic response from their currents. With a common kinetic mass, the increase in circulation exactly cancels the loss of area in weak field. In the one-winding orbital sector, the moment stays below one Bohr magneton even at finite field. A finite spinor construction supplies the ordinary spin coupling. Allowing a coherent flux to fluctuate between two opposite values then reduces its strength, giving the opposite sign to the electron anomaly. A reconstruction of eleven published field measurements gives a quadratic field coefficient of $(0.0259 ± 0.0144) times 10^(-12) "T"^(-2)$. The measurements accommodate a constant moment. These results narrow the interaction laws worth pursuing.

#fig("two_rings",[Each vertex can carry charge. Its two neighbours provide circulation, and its radial neighbour allows the charge distribution to contract. The two paths share a centre.],w:86%)

== The observation to explain
A single trapped electron supplies the anomaly-to-cyclotron frequency ratio. After apparatus corrections the magnetic moment magnitude in Bohr magnetons is $g/2=1.00115965218059(13)$. The positive excess is $a_e=g/2-1$. Our model choices use neither this value nor a fit to it. We use the field measurements to test the magnetic response and to quantify sensitivity to a field trend. #fan[Fan et al., Eq. 6.]

#pagebreak()
= 1. A local rule for charge
Take two concentric, similarly oriented regular polygons in a local plane, with $N>=3$ vertices each. Label rings $W$ (wide) and $C$ (compact), let $A_s$ denote the enclosed area, and let $ell_s$ denote the side length. Each site carries a complex amplitude. A particle of charge $q$ has total charge $q sum_j abs(psi_j)^2=q$. We take its radius observable diagonal in position. Using the same normalized weights for spatial energy concentration is a further assumption about what an energy probe sees.

A tangential transfer from $i$ to $j$ has Hamiltonian entry $H_(j i)=-t_s U_(j i)$, with positive hopping energy $t_s$ and a phase of unit magnitude. The reverse entry is its conjugate. Corresponding vertices mix with real matrix element $v$ in a radial gauge. Site energies are uniform around each ring. For a uniform axial field $B$ use $U=exp(i phi_s)$ along each positive tangential link, with $phi_s=q B A_s/(N ℏ)$. The loop product gives the usual electromagnetic flux phase. A local relabelling $psi_j arrow.r g_j psi_j$, $U_(j i) arrow.r g_j U_(j i) g_i^*$ preserves every charge probability and loop product.

== What passes over one edge?
In the apparatus frame, using the local oscillator reading as the reference time, the probability current into $j$ from $i$ is $J_(i j)=(2/ℏ)op("Im")(psi_j^* H_(j i) psi_i)$. The reverse current has exactly the opposite sign. For a normalized angular wave $psi_n=e^(i k n)/sqrt(N)$ on one ring with $k=2pi/N$, the charge crossing each edge per unit local reference time is
$ I_s=(2q t_s)/(N ℏ) sin(k-phi_s). $
The magnetic moment of this loop is $I_s A_s$. The same result follows by taking the negative field slope of its energy $-2 t_s cos(k-phi_s)$.

== An exact event without synchronized clocks
A single local transfer can be represented by rational real and imaginary parts. For a rational step $s$, put $c=(1-s^2)/(1+s^2)$ and $d=2s/(1+s^2)$. The following matrix acts only on the two sites of the edge:
$ mat(c,i d U^*;i d U,c). $
Its columns are orthonormal since $c^2+d^2=1$. The increase in one site’s charge exactly equals the decrease in the other’s, including under a change of local phase. The dataset records 24 successive transfers on eight sites in two different phase conventions and checks the equality at each event. The small-step generator has the tangential coupling above. The order of the updates generally affects the eigenphases of a finite sequence. The stationary spectroscopy below uses the stated Hamiltonian. The field and the event interval refer to one apparatus. No distant clock enters.

#pagebreak()
= 2. Contraction and the magnetic slope
Put $chi=A_C/A_W$, $h=t_C/t_W$ and fix the opposed travelling modes $k=±2pi/N$. At zero field choose the effective compact minus wide energy gap $Delta>0$ in this angular sector, including the kinetic diagonal energies. The two-state block after a common shift is $mat(0,v;v,Delta)$. The compact probability of the lower radial level is $p=(1-Delta/sqrt(Delta^2+4v^2))/2$. This specifies the state within the winding sector. The ground state of the entire graph may occupy a different sector.

For either circulation direction, the ring currents are weighted by the occupancies $1-p,p$. Corresponding regular polygons have squared radius ratio $chi$. With $mu_W$ the magnitude of the bare wide-path moment, this gives
#boxeq[$ (chevron.l R^2 chevron.r)/(R_W^2)=1-p(1-chi), quad abs(mu)/mu_W = 1+p(h chi-1). $]
The previous Hajduch model left the magnetic contrast $eta$ free. Here the current gives $eta=h chi-1$. Contraction enhances the response only if the hopping energy increases faster than the inverse area. Choosing such an energy to fit the moment would move the unknown into $h$.

For a conventional nearest-neighbour kinetic law with the same mass on both paths, $t_s=ℏ^2/(2m ell_s^2)$. With similar polygons $ell_C^2/ell_W^2=chi$, hence $h chi=1$ exactly. This cancellation holds for any radial mixing and any resulting occupation. A concrete example takes $N=4$, $Delta=7$, $v=12$, and $chi=1/4$. The eigenvector $(4,-3)/5$ gives $p=9/25$. The squared radius falls to $73/100$ of its wide value. The magnetic slope stays at its wide value when $h=4$. Holding the hopping fixed gives $73/100$ of that slope, while $h=8$ gives $34/25$.

#fig("current_response",[Left, changing the number of vertices changes the absolute orbital moment. Right, the same compact occupation gives different slopes under three hopping laws. These are theoretical curves.])

The absolute scale matters. With $m=m_e$, $abs(q)=e$, and $mu_B=e ℏ/(2m_e)$, polygon geometry gives $abs(mu_W)/mu_B=cos^2(pi/N)$. In particular the square supplies only half a Bohr magneton. Dividing by the calculated wide-path moment would hide that discrepancy.

#pagebreak()
= 3. A bound for finite fields
The cancellation above concerns a weak-field slope. Could a finite laboratory field raise the prediction enough? Let $H_+$ and $H_-$ denote the radial matrices at the same $B$ for the two opposite, one-winding modes. With a tangential phase $phi_s$, the diagonal entries differ by $-4t_s sin(k)sin(phi_s)$, with $k=2pi/N$. Their off-diagonal entries are identical. For corresponding ordered eigenvalues the variational bound gives
$ abs(E_+(B)-E_-(B)) <= max_s 4t_s abs(sin k sin phi_s). $
Using $abs(sin x)<=abs(x)$, the equal-mass hopping law and $A_s=N ell_s^2 cot(pi/N)/4$ gives
#boxeq[$ abs(E_+(B)-E_-(B))/(2mu_B abs(B)) <= cos^2(pi/N)<1. $]
This holds for every nonzero field, every common finite $N>=3$ and any number of concentric similar rings joined by angular-momentum-preserving, field-independent radial couplings identical in the two sectors. It extends to a connected cluster of radial levels when levels are paired by energy order. Arbitrary orbital winding, unrelated graph geometries and intrinsic electron spin fall outside the theorem.

The refinement data use $u_4=1/2$ and $u_(2N)=(1+sqrt(u_N))/2$ for $u_N=cos^2(pi/N)$. Each square root is bounded by consecutive rational multiples of $10^(-28)$ using integer square roots. Also $1-u_N=sin^2(pi/N)<=pi^2/N^2$, which gives a finite mesh size for any prescribed absolute orbital discretization tolerance. Even after arbitrarily fine refinement the experimental target exceeds the orbital ceiling by at least $a_e$.

== Finite-field cross-check
On the square choose $A_C/A_W=1/4$, $t_W=1$, inner phase $phi=2arctan s$ and outer phase $4phi$. The unit complex link has rational components for rational $s$, and four complex multiplications suffice to form the outer link. In each sector diagonalize the two-by-two block with entries $w=±2sin(4phi)$, $c=7±2h sin phi$ and mixing 12. Its lower level is $(w+c-sqrt((c-w)^2+576))/2$. The 39 finite-field records span 13 fields and three hopping laws. Each field secant is enclosed by rational root and arctangent bounds.

For the equal-mass square the normalized small-field secant is $1-[(1-p)+p chi^2]phi_W^2/6+O(phi_W^4)$. The bare moments agree to first order, so the different radial populations induced by a field cannot affect this quadratic coefficient. Its dimensional size requires the area. The global bound above gives the failure of the absolute prediction without choosing an electron radius.

#pagebreak()
= 4. Give the charge an intrinsic spin
Opposite currents on a polygon have orbital angular momentum. To investigate intrinsic spin we now postulate a two-component spinor with the Pauli matrices. This introduces a physical transformation law under rotations. It is an extra input to Hajduch’s five-component proposal. On a finite square patch define covariant shifts $T_x,T_y$ and central covariant momenta $P_j=ℏ(T_j-T_j^dagger)/(2i ell)$. One finite kinetic choice is
$ H_P=(sigma_x P_x+sigma_y P_y)^2/(2m)=(P_x^2+P_y^2+i sigma_z [P_x,P_y])/(2m). $
The spin coupling is fixed by this factorization. No separate magnetic coefficient is adjusted.

#fig("spin_plaquette",[The covariant shifts along two routes differ by the magnetic flux phase through one square. The central-difference commutator combines such paths.],w:82%)

In lattice units take $T_x psi(x,y)=psi(x+1,y)$ and $T_y psi(x,y)=e^(-i x phi)psi(x,y+1)$ with $phi=q B ell^2/ℏ$. Set the test spinor spatially constant on the central stencil in this gauge and transform it along with the links in another gauge. A patch with an interior stencil suffices. On that vector, $P_y psi(x,y)=-(ℏ/ell)sin(x phi)psi$ and $P_x psi=0$. Hence at the centre
$ [P_x,P_y]psi=i(ℏ^2/ell^2)sin phi thin psi. $
The local spin term is $-sigma_z(q ℏ B/(2m))(sin phi)/phi$. Its weak-field coefficient in Bohr magnetons is one for the electron mass and charge magnitude. For $abs(phi)<=1$, $0<=1-sin(phi)/phi<=phi^2/6$. A finite flux thus has a controlled error. The accompanying 13 flux records evaluate both orders of transport with rational links in two gauges. This is a local matrix action on a specified test vector. A trapped-electron resonance requires the global dressed energy levels and transition probabilities.

== Which part of the observation remains?
A spin law with the ordinary moment still leaves a positive $a_e=0.00115965218059(13)$. The leading QED term is $alpha/(2pi)$. Independent rubidium and caesium recoil inputs give about $0.001161409732$ at one loop. An accurate comparison also needs higher orders. The two recoil inputs and their quoted uncertainties are kept separate in the data release. #sw[Schwinger] · #rb[Morel et al.] · #cs[Parker et al.] · #fan[Fan et al.]

#pagebreak()
= 5. A quantum flux and the sign test
Give the flux itself two quantum states. They add opposite phases $±theta$ to the applied phase $phi$ of the previous local spin term. Let the states mix coherently with gap parameter $D>0$. With $E_ell=ℏ^2/(2m ell^2)$, applying the local coupling to this doublet defines an effective Hamiltonian for spin $sigma=±1$,
$ K_sigma=(D/2)tau_x-sigma E_ell op("diag")(sin(phi+theta),sin(phi-theta)). $
Here $tau_x$ exchanges the two flux states. The zero-field Hamiltonians for the two spin labels have the same spectrum by flux reversal. The flux carries no electric charge. This ansatz models a fluctuating local magnetic phase. A propagating photon and its energy and momentum distribution would require further degrees of freedom.

== Exact splitting
In each spin sector the lower level is
$ E_sigma=-sigma E_ell sin(phi)cos(theta)-sqrt((D/2)^2+E_ell^2 cos^2(phi)sin^2(theta)). $
The square root cancels from the spin difference. Dividing the splitting magnitude by $2mu_B abs(B)$ gives the response
#boxeq[$ abs((sin phi)/phi cos theta), quad abs(mu(0))/mu_B=abs(cos theta)<=1. $]
Any gap gives the same bound. On the branch near zero fluctuation, the anomalous part starts at $-theta^2/2$. For a half-angle tangent of $1/10$, the weak response is exactly $99/101$. Coherent mixing with this particular neutral mode lowers the moment. The measured sign excludes this model as a sole explanation of the excess. Thirty rational flux, field and gap combinations check the exact splitting by separate diagonalizations.

== How far does the sign obstruction extend?
Let the environment have any finite dimension, a self-adjoint phase operator $Theta$, and a field-independent Hamiltonian $K_0$. Suppose the applied field enters only as $-sigma E_ell sin(phi I+Theta)$. In a basis that diagonalizes $Theta$, each diagonal change between zero and $phi$ has magnitude at most $E_ell abs(phi)$. The operator norm obeys the same bound, whether or not $K_0$ commutes with $Theta$. Each ordered energy level therefore moves by at most $E_ell abs(phi)$. For spin partners degenerate at zero field, their finite-field separation is bounded by $2E_ell abs(phi)=2mu_B abs(B)$.

This rules out a whole class of phase-fluctuation explanations under these assumptions. An interaction whose charged current changes when the external field is applied can escape the bound. So can a field-dependent environment term that acts differently on the spin partners. Either alternative must be specified independently and tested on its own current response.

#pagebreak()
= 6. What the field measurements say
Fan’s dissertation tabulates eleven cyclotron settings from 3.108 to 5.373 T, the field-specific cavity correction and its uncertainty, and the cavity correlations. We reconstructed the corrected ratios from those tables. Let $y_i=10^12 ((g/2)_i-1.00115965218059)$. With a free intercept we fit $y_i=a+b(B_i^2-25 "T"^2)$ and a constant using generalized least squares. Field dependence is an exploratory measurement test. Our models supply no physical electron area at which to evaluate a numerical field trend. #thesis[Fan, Tables 4.7–4.8 and Fig. 4.37.]

#fig("measured_fields",[Both panels show offsets from the published central value. Upper bars show statistical uncertainty. Lower bars include shared errors, so they are correlated. The shaded band is the fitted mean’s pointwise standard error.],w:91%)

The full fit gives $b=0.02586±0.01442$ parts per trillion per tesla squared. A Gaussian 95% interval extends from $-0.0024$ to $+0.0541$. The constant fit has $chi^2=12.805$ for 10 degrees of freedom. The quadratic fit gives 9.587 for 9. Zero curvature is compatible at this precision. Dropping the cavity correlations would shrink the standard error to 0.01105. Omitting one setting at a time moves the central slope from 0.0208 to 0.0390.

The constant reconstruction has offset $-0.0035±0.1346$ parts per trillion. The dissertation reports $chi^2=13.04$ for 10 degrees of freedom. We use rounded printed values and a common-mode reconstruction of the shared budget. For the earlier four-field measurement, the published corrected offsets likewise reproduce its final central value to within 0.001 parts per trillion. The two experiments are analyzed separately. Each published aggregate reuses its own field settings. #han[Hanneke et al., Table V and Eq. 65.] · #thesis[Fan, §4.5.]

#pagebreak()
= 7. An interaction worth calculating
A finite orbital current makes the previous free contrast calculable. The equal-mass orbital law fails the magnitude test. The finite spinor supplies the ordinary response, and fluctuating only its local enclosed flux fails the sign test. The experiments leave a positive anomaly for the interaction between a charged spinor and the electromagnetic field to explain.

One way to make the remaining calculation precise is to give the charge and a finite set of photon states a common Hamiltonian. Write $H(B)=H_0(B)+sqrt(alpha) V(B)$. Assume a nondegenerate level within each spin sector at the fields considered, no first-order diagonal coupling, and a finite gap to the intermediate states. To order $alpha$ the energy correction is then
$ delta E_sigma (B)=alpha sum_n abs(V_(n sigma)(B))^2/(E_sigma^0(B)-E_n^0(B)). $
Take the difference between spin sectors at two weak fields, divide by the field separation and by $2mu_B$, and bound both field and truncation errors. Intermediate energies, spin matrices and current matrix elements all enter the coefficient. Giving $V$ an adjustable normalization chosen from $a_e$ would spend the measurement that is supposed to test the model. Independent charge calibration, gauge-consistent propagation and a bound on omitted photon states would make the coefficient of $alpha/pi$ a falsifiable output. The QED benchmark for that coefficient is $1/2$. #sw[Schwinger (1948).]

The flat patch fixes the gravitational potential during each readout. A local oscillator can count the two interrogation events. The radial model uses three-space geometry, with its paths confined to one plane. Deriving the spinor, the photon and their coupling from Hajduch’s computational and gravitational components remains an open physical problem. These calculations impose no condition on cosmological collapse or a bounce.

== Data and reproduction
The PDF attachment contains the CSV tables and data dictionary. The companion archive contains the field values and covariance, fit residuals, finite-current and spin tables, four vector figures, the editable paper, the executable and its local dependencies. From the extracted directory run #raw("python3 -m quantum.electron_current.hajduch_electron_current"). The numeric study uses standard Python only. The data dictionary in #raw("quantum/electron_current/README.md") specifies units, interval conventions, sources, and how to reproduce the figures and PDF. Experimental rows are published field-level estimates. Access to individual detection timestamps or spin-jump records would be needed to refit the original spectral lines.

== Primary references
#thesis[X. Fan, An Improved Measurement of the Electron Magnetic Moment, Harvard dissertation (2022).] Field tables, uncertainties and correlations. #fan[X. Fan et al., Physical Review Letters 130, 071801 (2023).] Final measurement.

#han[D. Hanneke, S. Fogwell Hoogerheide and G. Gabrielse, Physical Review A 83, 052122 (2011).] Four-field experimental breakdown.

#sw[J. Schwinger, Physical Review 73, 416–417 (1948).] Leading correction. #rb[L. Morel et al., Nature 588, 61–65 (2020)] and #cs[R. H. Parker et al., Science 360, 191–195 (2018).] Atom-recoil determinations of the fine-structure constant.
