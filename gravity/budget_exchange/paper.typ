#set document(title:"How does moving energy gravitate?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:19mm,top:18mm,bottom:18mm),footer:context text(size:9pt,fill:rgb("#4d6369"))[Relative Infinity Project #h(1fr) Moving energy · #counter(page).display()])
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#20373b"))
#set par(leading:.6em,spacing:.72em)
#show heading.where(level:1): it => block(below:7pt,text(font:"Noto Sans",size:21pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:7pt,below:3pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#176968"),it.body))
#show link: set text(fill:rgb("#176968"))
#let muted(body)=text(size:10pt,fill:rgb("#41595e"),body)
#let tbl(..args)=table(inset:6pt,stroke:.4pt+rgb("#bdcccc"),..args)

= How does moving energy gravitate?
#muted[Hajduch’s finite local gravity candidate · Weak-field research note · 29 November 2026]

Two streams of matter can move rapidly past a laboratory while remaining at rest relative to each other. Which motion should change their gravitational interaction? In a weak, stationary calculation with the project's finite gravity equation, the answer depends on their *relative* motion. For two streams on a plane the strength per product of proper rest densities, normalized to one at relative rest, is
$ cal(K) = 2 Gamma_"rel"^2 - 1. $
This is the numerator of a field response. Turning it into a force also requires the source distribution, boundary conditions and propagation law. The finite equation gives this limiting result on all three tested sheet orientations and both mesh tilts after coupling matter universally to geometry. It agrees with linearized Einstein gravity in this sector.

== The proposed budget
Suppose a stationary clock advances by $A d t$ and a static local observer sees a body moving at $beta=v/c$. Its clock factor relative to the reference is $f=A sqrt(1-beta^2)$. The proposed division into gravitational potential, motion and processing capacity reads
$ (1-A^2) + A^2 beta^2 + f^2 = 1. $
These are dimensionless shares in a specified reference. The geometry fixes the ideal clock rate. A particular atom can undergo fewer distinguishable changes than its energy would allow. The budget identity also leaves the geometry's response to moving matter undetermined. The source calculation below supplies that missing link for one class of weak fields.

#image("results/response.svg",width:100%,alt:"At larger speed the ideal clock slows, the body's total weak gravitational source rises, and the incremental source at fixed momentum falls. The second panel shows certified convergence of the stationary finite field response.")
#muted[Left, at zero background potential, the total source per unit rest energy rises while an increment of internal rest energy has diminishing effect at fixed momentum. Right, worst matrix entry across six stationary sheet calculations. The upper curve bounds the finite calculation. Both panels are theoretical.]

#pagebreak()
= Getting both responses from one law

Let $W$ be the total proper rest energy of a compact body, including internal energy once. Let $p$ be its canonical spatial momentum. Assume matter couples universally to a metric and that the internal state enters its translational energy through $W$. With a positive Newtonian potential $u=U/c^2$, take a weak stationary isotropic metric, $A=1-u$ and $B=1+k u$ through first order. A static rod measures $B abs(d x)$. Reference time is normalized at infinity. The Hamiltonian and its two derivatives are
$ H=A sqrt(W^2+c^2 abs(p)^2/B^2), quad f=frac(partial H,partial W), quad J=-frac(partial H,partial u). $
Hamilton’s equations multiply the internal proper rates by $f$. The coefficient $J$ measures how the body sources a change in this potential. Evaluate both at $u=0$, holding $p$ fixed when differentiating. With $Gamma=H/W$ and $beta=c abs(p)/H$, the result is
$ f=1/Gamma, quad J/W=Gamma(1+k beta^2), quad
frac(partial J,partial W)=(1-k beta^2)/Gamma. $
The finite field result gives $k=1$ for the static-source and transverse-probe projections tested. At $v=3c/5$, the ideal clock runs at 4/5 of the reference rate, the total source per unit rest energy is 17/10, and an increment of rest energy at fixed momentum contributes 64/125 of that increment to the source. Holding speed fixed is a different protocol. A higher source response in this reference does not imply a freely boosted system can collapse.

== What the finite equation actually selects
Impose a weak modulation of tangential stress on parallel sheets, uniform along their timelike histories. The reference source can be a perturbation about a background. Sheet conservation holds because no stress flows along the normal. Supply the metric variation of the matter action and Newton’s constant. Solve the project's linearized edge equations for the induced intervals. Read the resulting metric with a second sheet. The source and the readout use the same coupling.

For two symmetric stresses the normalized long-wavelength response is twice their tensor contraction minus the product of their traces. Inserting unit timelike velocities gives the relative-motion weight on page 1. For parallel light streams the corresponding numerator vanishes. For opposite light streams it equals eight times the product of the two frame energy densities. Direction therefore matters even if the energy densities coincide. This tensor contraction is also the familiar weak massless spin-two response. The project’s two proposed curvature laws already share the same first variation about flat space. #link("https://arxiv.org/pdf/1005.3497")[Dvali and Gomez, Eq. 34] · #link("https://arxiv.org/abs/1411.5672")[Linearized Regge constraints]

#pagebreak()
= A precision guarantee for sourced gravity

The three sheet normals follow the three spatial lattice coordinates. In each case the six independent stresses lie in the tangent spacetime of the sheet. For the two tilts this gives six distinct geometric cases, each with a six-by-six response. The proof fixes four arbitrary vertex displacements. It reconstructs the ten remaining field equations exactly as polynomials in the layer phase $z$. Their determinant has degree at most 40 after clearing negative powers. Forty-one exact rational evaluations therefore determine it. The source-to-probe numerators have degree at most 36 before extracting the pole.

Writing $x=z-1$, we remove the common zeros of the probed numerators and the determinant and read the leading coefficients exactly. The nonzero physical wave number supplies the scale of the inverse Laplacian. In every case all 36 normalized entries agree at long wavelength with the Einstein tensor pairing on the sheet. A separate direct solve checks the alternating layer, and numerical full-space solves check 24 more phases.

#tbl(columns:(1.4fr,2.6fr),[*Maximum distance of $z$ from one*],[*Worst certified absolute entry difference*],
[1/32],[less than $3.97 times 10^(-4)$],[1/64],[less than $9.85 times 10^(-5)$],[1/1024],[less than $3.83 times 10^(-7)$])

To obtain these guarantees we bound both the rational response and the conversion from the discrete wave number to the physical wave number. A separate determinant check rules out singular hidden variables throughout the indicated punctured neighborhood. The bound decreases to zero, so halving the phase distance reaches any positive tolerance on this observable. About 6,500 cells per period suffice for the last row. The result requires no minimum spatial length. None of these bounds extends to a generic time-dependent source merely by choosing the same mesh size.

== A check against two existing records
In a weak isotropic exterior the leading excess light travel time along a given ray is proportional to $1+k$. The Cassini team tracked the change in radio frequency at solar conjunction, using multiple frequencies to correct for plasma. The VLBA team measured differential solar bending using four background radio sources. Identification of their fitted parameter with $k$ assumes the extension from the sheet sector to a weak spherical field.

#tbl(columns:(1.7fr,1.8fr,1.5fr),[*Published estimate*],[*Spatial response*],[*Residual for $k=1$*],[Cassini Doppler],[$1.000021 plus.minus 0.000023$],[+0.91 quoted errors],[VLBA bending],[$0.9998 plus.minus 0.0003$],[−0.67 quoted errors])
#muted[These are the teams’ published parameter estimates. They constrain propagation outside the Sun. They supply no direct measurement of a moving body's active gravitational source. #link("https://doi.org/10.1038/nature01997")[Bertotti, Iess & Tortora] · #link("https://arxiv.org/abs/0904.3992")[Fomalont et al.]]

#pagebreak()
= Two bodies, one oscillator, one echo

Consider two transparent, disjoint, weakly gravitating spherical shells released from relative rest. Their centers carry an emitter and an instantaneous reflector. The emitter counts oscillator cycles until the light returns. The masses give gravitational lengths $a=G m_A/c^2$ and $b=G m_B/c^2$. Prescribe a quiescent initial field, negligible internal stresses relative to the rest energy density, and negligible pulse backreaction. This spherical calculation uses a Newtonian field with the same weak mass coupling. The full finite mesh calculation in this study has planar sources.

For initial coordinate separation $D$, the source potential integrated along the ray gives a length
$ I=a[1+ln(D/R_A)]+b[1+ln(D/R_B)]. $
The reflecting center moves toward the emitter by $a/2$ before reflection. The emitter moves toward the reflector by $2b$ before reception. Its clock supplies a contribution $-2D u_A$ to the light distance, where $u_A=a/R_A+b/D$. At fixed coordinate separation the propagation term is $2(1+k)I$.

Now specify the *physical* initial distance $L$ using the proper length along the initially static release slice. To first order $L=D+k I$. This change of input cancels the entire $k$ term in the echo. With $I$ and $u_A$ evaluated using $L$ inside the first-order terms, the emitter records
$ c Delta tau_A = 2L + 2I - 2L u_A - a - 2b $
through first order in gravitational strength. Multiplying by its proper frequency gives the cycle count after division by $c$. All three spatial responses $k=-1,0,1$ give this same echo. The solar observations on page 3 have a different geometry and can distinguish them.

Splitting the ray into different regions yields the same integral. An independent calculation integrates the Newtonian momentum flux through the plane between the shells. The result equals the force from differentiating the pair energy, $G m_A m_B/L^2$ to leading order. Thus the initial recoil and the local clock record agree with the joined-region calculation. Exact rational enclosures for the first-order echo coefficient and finite surface-flux tails are included in the data.

== What remains open
The finite operator recovers how relative motion weights a gravitational exchange in the tested stationary sector. The underlying assumption of universal coupling to geometry is shared with GR. The fourth, computational component still needs a physical consequence beyond the clock rate or an independently established capacity bound. The calculation supplies neither a universal upper energy density nor a cosmological bounce. A compact time-dependent source solved on the same finite cells, including its recoil and outgoing energy, would test the range of the result without introducing another adjustable response.
