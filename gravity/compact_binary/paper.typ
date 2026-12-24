#set document(title:"One clock on a radiating pair of bodies", author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:19mm,top:18mm,bottom:18mm),footer:context text(size:9pt,fill:rgb("#4d6369"))[Relative Infinity Project #h(1fr) Compact binary · #counter(page).display()])
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#20373b"))
#set par(leading:.62em,spacing:.74em)
#show heading.where(level:1): it => block(below:7pt,text(font:"Noto Sans",size:21pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:7pt,below:3pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#176968"),it.body))
#show link: set text(fill:rgb("#176968"))
#let muted(body)=text(size:10pt,fill:rgb("#41595e"),body)
#let tbl(..args)=table(inset:6pt,stroke:.4pt+rgb("#bdcccc"),..args)

= One clock on a radiating pair of bodies
#muted[Hajduch’s finite local gravity programme · Research note · 29 November 2026]

Give two equal masses an eccentric orbit. A clock on one body counts cycles from one peak in the companion’s gravitational tide to the next. The peaks draw closer as the orbit radiates. How much can one local law predict about this clock, the recoil of both bodies and the energy carried away?

The finite field equation used in the moving-energy study fixes the leading long-wavelength field operator for time-dependent disturbances in every direction on both tested meshes. Coupling that field universally to matter gives linearized Einstein gravity with the Newtonian normalization. In the resulting weak, slow-motion theory, the same retarded solution gives the outward radiation and the reaction on the orbit. The binary calculation uses this derived long-wavelength equation and a conserved binding stress. A direct retarded binary solve on finite spacetime cells still needs an error bound.

== A count that can be read locally
The clock registers three successive maxima of the external squared tide, proportional at leading order to $r^(-6)$ for center separation $r$. If its two interval counts are $N_0$ and $N_1$, the signed record is $(N_1-N_0)/N_0$. Our mathematical example has eccentricity $3/5$, $G M/(a c^2)=10^(-4)$, and $G M/c^3=1$ s. The bodies’ relative speed at their closest approach is $0.02c$. The fractional count change is *−3.08467 × 10⁻⁸* at leading dissipative order. A one-hertz proper clock accumulates about 0.194 fewer cycles in the second interval. Agreement with GR follows in this regime.

#image("results/balance.svg",width:100%,alt:"Equal masses follow inversion-related ellipses. Mechanical energy loss and outgoing radiation peak near pericenter with different instantaneous profiles.")
#muted[The curves use the specified theoretical orbit. An energy term stored reversibly in the near field accounts for the difference between the two power histories. Its derivative averages to zero over a conservative orbit.]

#pagebreak()
= What a separate process budget must change

The local state contains the geometry and its incoming disturbances, the bodies’ rest energies and four-momenta, the internal Hamiltonian and state, and the phase of the clock. Proper rest energy is measured in joules, momentum in kg m/s, local tidal acceleration per separation in s⁻² and phase in cycles. The reference-dependent clock factor $f=d tau/d t$ converts an internal rate to reference units. A system's energy variance and excitation energy also limit its achieved rate of distinguishable transitions.

Two co-located oscillators accumulating $d C_i=b nu_i d s$ during the same events give $d C_1/d C_2=nu_1/nu_2$ for any common positive $b$. There is a stronger obstruction if a universal rule assigns a transformed energy $F(E)$ to the total rest energy of any pair of independent systems. Changing the energy $y$ of an uncoupled spectator must preserve a local transition of size $Delta$, which requires
$ F(x+y+Delta)-F(x+y)=F(x+Delta)-F(x). $
Setting $x=0$ gives additivity after subtracting $F(0)$. Monotonicity then forces an affine law on a continuous energy interval. A finite check takes two systems with five equally spaced levels each. Of nine possible transformed total energies, the spectator conditions leave only two free choices, the offset and the common slope. A nonlinear total-energy rule would make a local spectral gap depend on the spectator. A genuine resource shared by interacting systems would need an independent state, a transfer law and a differential prediction.

The Paris Rb/Cs comparison constrains one such differential observable. Its measured annual fractional semiamplitude at the specified perihelion phase was $(+0.18 plus.minus 1.71) times 10^(-16)$. A common multiplier predicts zero extra modulation. #link("https://arxiv.org/abs/1205.4235")[Guéna et al.]

== What the cell equation supplies
Each periodic cell has fourteen interval variables. Ten describe a uniform metric variation; four complementary combinations can be eliminated about a flat background. Expand the exact rational field symbol through second order in a general wave covector. On both meshes the ten-by-ten reduced quadratic coefficient equals $-V_4/2$ times the linearized Einstein tensor in the packed metric basis. All components are quadratic in the covector, so the four coordinate covectors and their six pair sums check every coefficient by polarization. The matter action fixes the right-hand side with the same $G$ as Newtonian attraction. This determines the wave energy normalization before using a pulsar measurement.

#pagebreak()
= Recoil and radiation from the same source

In the center-of-mass frame the conservative energy contains the two kinetic energies and $-G m_1 m_2/r$. Differentiate with respect to position for the forces. Differentiate with respect to proper rest energy at fixed momenta and positions for each clock factor. At the order retained the latter is $1-v^2/(2c^2)-U_"other"/c^2$ in the asymptotically normalized reference.

Particles alone have a changing momentum current. The Newtonian cross stress in the field of the two masses supplies the missing divergence. Its volume integral is $-G m_1 m_2 n_i n_j/r$ for unit separation direction $n$. Together the field and particle terms obey $2 integral T^(i j) d^3 x = (d^2/d t^2) sum m x_i x_j$. This moment identity fails if the particle stress is used alone. We absorb constant self terms in the measured masses. The conserved weak binding stress is an explicit completion at this order.

For $I$ the trace-free mass quadrupole, the retarded field yields outward power $P=(G/(5 c^5)) sum_(i,j) (I_(i j)^((3)))^2$, where the sum runs over both spatial indices. The odd part of the same retarded solution produces an acceleration $-2G I^((5)) x/(5 c^5)$ on a body at position $x$ in tidal coordinates. Parenthesized superscripts denote time derivatives. These expressions follow by projecting onto the two transverse wave polarizations. The reaction work plus the outward power is the negative derivative of energy stored reversibly near the source. Independently integrating the work and the torque over one orbit returns the negatives of the emitted energy and angular momentum. #link("https://doi.org/10.1103/PhysRev.131.435")[Peters and Mathews] · #link("https://arxiv.org/abs/0903.1122")[Galley and Tiglio]

== Joining the two halves
An internal face must pass the same field, phase and conjugate flux to its neighbor. Traction is force per area. The energy flux through a moving face includes the energy density swept by the face. Exact calculations check both the Newtonian traction at each tested phase and the energy current on an asymmetric cut through the moving field. The two halves contribute equal amplitudes to the leading wave. Adding their separate powers loses half the energy through the omitted interference term.

The two far hemispheres each receive half the wave energy $E$. The northern one carries $c P_z/E=0.33819$ over the example orbit; the south carries the opposite momentum. A common boost of $0.6c$ along the polar axis gives total $E'=5E/4$ and $c P'_z=3E/4$ for the same packets. The local proper clock and the peaks of the tide survive a second boost in the orbital plane, including the changed coordinate times of the same endpoints.

#pagebreak()
= Which precision can be claimed?

For the specified event record the leading fractional change per orbit equals $dot(P)_b$ in the center-of-mass reference. The mean clock conversion differs from one at relative order $G M/(a c^2)$. Its slow variation gives a higher-order correction to this fractional change. The phase integral for the leading emitted energy reduces to a quartic in the cosine of the true anomaly. Five rational nodes integrate it exactly. Only a factor of $pi$ remains in the fixture. Rational lower and upper sums bound the fractional record to a width below $10^(-18)$. That bound covers evaluating the retained law at the given inputs. It does not include omitted post-Newtonian or finite-size physics.

== Where spacetime refinement first fails as an argument
The stationary study bounded a matrix inverse away from a pole. An outgoing wave travels on a characteristic of the field. At a rational unit phase on a physical null ray, exact arithmetic gives a nonsingular ten-by-ten finite matrix after removing gauge freedom. The continuum matrix there admits two physical transverse null modes. The finite minor is a nonzero Laurent polynomial, so sufficiently near zero phase the continuum and finite characteristic rays still differ on this chosen ray. The leading operators agree while their inverse at resonance cannot obey the stationary bound. A finite-duration retarded estimate with outgoing boundary control and a resolved compact source is needed. The original coarse-step wave instabilities remain in the project record.

== What measurements say
PSR B1913+16 tests the related secular change of the orbital period. The comparison uses its measured period and eccentricity and its rounded masses inferred with a GR timing model. Only the leading energy-loss formula is extended to these unequal masses. Strong internal gravity of neutron stars is an additional extrapolation.

#tbl(columns:(2.3fr,1.5fr),
[*Orbital period change*],[*$10^(-12)$ s/s*],[Published intrinsic timing fit after Galactic correction],[$-2.398 plus.minus 0.004$],[Leading calculation, rounded timing masses],[−2.402102])
#muted[The residual is +1.03 quoted observational errors. Radio arrivals supply the timing fit. The local tide-and-clock protocol in this paper was not performed on the pulsar. #link("https://arxiv.org/abs/1606.02744")[Weisberg and Huang]]

This result connects motion, internal counts and gravitational exchange without a new fitted radiation parameter. The clock-only computational multiplier still cancels from a local ratio under the stated assumptions. Extending the construction to arbitrary local regions requires compatible initial data, transmitted fields and conserved fluxes. The calculation gives no general high-density law or continuation through collapse.
