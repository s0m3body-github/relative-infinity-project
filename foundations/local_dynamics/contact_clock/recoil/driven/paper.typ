#set document(title:"A kick while the flash is in flight", author:"Relative Infinity Project",date:datetime(year:2026,month:12,day:3))
#set page(paper:"a4",margin:(x:22mm,top:21mm,bottom:22mm),footer:context text(size:9pt,fill:rgb("#40535a"))[Relative Infinity Project #h(1fr) 3 December 2026 · #counter(page).display()])
#set text(font:"Libertinus Serif",size:11pt)
#set par(leading:.55em)
#show heading.where(level:1):it=>block(below:7pt,text(font:"Noto Sans",size:22pt,weight:"bold",it.body))
#show heading.where(level:2):it=>block(above:8pt,below:3pt,text(font:"Noto Sans",size:13pt,weight:"bold",fill:rgb("#19656a"),it.body))
= A kick while the flash is in flight
A clock sends one flash to a mirror and receives it back. While the flash is away, two equal masses receive equal and opposite impulses. A finite retarded calculation predicts the momentum carried through the gap and the signed change in the clock reading. The same final impulses can accompany different readings.

== One controlled drive
Measure the empty arm length $L$ and set $T=L/c$. In units of $L$, put a drive at the origin and the two masses at $x=plus.minus 7/24$. Put the clock and mirror on the positive $y$ axis at 1 and 2. Compare freely falling optical elements with identical initial conditions, quiet outer boundary and negligible probe energy. The flash leaves at 0. The drive emits equal packets of energy $E$ toward each mass between $T/8$ and $3T/8$. The first drive signal reaches the clock at $9T/8$, after the empty reflection event.

For the minimal local law, the bodies, drive and packets source the shared weak retarded tensor field. The timelike work depends on relative velocity. Light samples the same quadratic geometry. In the first line below each mass absorbs its packet. In the second, half-energy packets reflect elastically and return to the drive. The two preparations give the same leading impulse $E/c$ to each end. In the third, the original absorbing apparatus has an additional local response to tidal curvature proportional to the opposing launch forces.

#table(columns:(2.2fr,1.3fr,1fr),inset:5pt,stroke:.4pt+rgb("#b3c2c1"),
[*Drive and matter law*],[*Final body impulse*],[*Return coefficient*],
[Absorption, minimal coupling],[$plus.minus E/c$],[−0.19641916],
[Elastic reflection, minimal coupling],[$plus.minus E/c$],[−0.10690606],
[Absorption, driven tidal contact],[$plus.minus E/c$],[−0.19806683],
[Absorption, three linked reservoirs],[$plus.minus E/c$],[−0.19775568],
)
The coefficient multiplies $G E/c^5$ in seconds. A negative sign means an earlier return than with the drive off. At $t=T/2$ each absorbing mass has received $2851/19683$ of its impulse. The traveling packet still carries the remaining $16832/19683$. The opposing face reactions cancel at the central drive. The energy ultimately deposited in the absorbing bodies also gravitates.

== Why the coefficient is finite
The incoming light leg, local proper time and receiving-clock displacement contribute −0.31104858, −0.18156174 and +0.29619116. The trajectory intersections leave a cubic in launch time and one constant logarithm. The measured total and three temporal moments suffice for this gate. The source pulse has normalized profile $630s^4(1-s)^4$ on its emission interval. Its exact absorption coefficient is
$ K = 9979067929/9625000000 + 4 ln(36/49). $
Replacing the emission interval by 128 positive energy packets at their bin centroids gives absolute coefficient error below $9.412 times 10^(-7)$. At a finite energy ratio $E/(m c^2)=10^(-9)$ the minimal coefficient is between −0.19643735 and −0.19640097, including recoil. The alternate coupling is between −0.19808502 and −0.19804864. Both bounds concern the linear gravitational response. Finite source size and higher gravitational orders require additional estimates.

The fourth row keeps the same absorbing apparatus and activates energy transfer between three reservoirs in the drive. Two links carry energy and momentum with equal control delays. The finite-recoil clock interval is [−0.19777387, −0.19773749], separated from the first row by more than 0.00130. A uniform coasting test leaves its strength undetermined.

#pagebreak()
= What travels across the gap?
The local energy and momentum of the drive radiation travel at the light speed. A separate harmonic-coordinate calculation locates the changing gravitational momentum before it reaches the clock. On a transverse vacuum cut at $y=7L/18$, the past light cone at $t=7T/8$ includes the launched pulses and still excludes the absorptions. The gravitational traction difference integrated from $41T/48$ to $7T/8$ is exactly −236196/42875 per unit area in the study’s geometrized normalization. Opposite faces share that same flux. Local gravitational momentum needs a stated stress convention. One returning clock compares invariant events.

The freely escaping tensor energy follows directly from the packets’ directional stress. For the absorbing source the total is $37.37095 G E^2/(c^5 T)$. Each hemisphere carries a signed axial momentum of $plus.minus 7.30412 G E^2/(c^6 T)$. A distant equal-arm instrument broadside to the kick reads the phase according to the difference of the squared arm projections on the source axes. The two orientations on either side of 45° give $plus.minus 239/28561$ of the aligned phase. Merging them loses at least 0.00836805 in one reading. The two reservoir laws give the same phase over this full pulse. Both use the retarded propagation of linearized general relativity.

== What the eclipses test
We used four early J0651 mid-eclipse times to fix the orbital clock and the measured stellar masses to fix the radiated power. Point-mass energy loss gives $dot(P)=-8.189 times 10^(-12)$ s/s. Including synchronous spin-up under the stated stellar inertia model gives $-8.708 times 10^(-12)$. Shared uncertainties in the stellar masses and the early ephemeris enter the prediction covariance.

Eleven later journal times have a joint squared residual of 28.49 against a 95% threshold of 19.68. Even a freely refitted common period derivative leaves 28.47. Eight further observations recovered from dissertation Fig. 3.6 through April 2013 give 9.96 against 15.51 for the fixed point-mass forecast and 35.16 for a constant period. The last eclipse arrived 14.19 seconds early relative to the four-point linear clock, compared with a prediction of 14.77 seconds early. The two tests reuse the early timing calibration.

#image("results/impulse-and-eclipses.png",width:100%)
#text(size:9pt)[The clock and the astrophysical system are separate tests. In the timing panels, bars show the measurements and bands carry early-clock and mass uncertainty.]

#text(size:9pt)[Experimental sources: #link("https://doi.org/10.1088/2041-8205/757/2/L21")[Hermes et al., ApJL 757 L21, Table 2] · #link("https://whitedwarf.org/theses/hermes.pdf#page=113")[Hermes, Fig. 3.6] · #link("https://arxiv.org/abs/1108.3110")[Piro, tidal spin-up]. Related weak pulse calculations: #link("https://arxiv.org/abs/1607.01310")[Rätzel, Wilkens & Menzel]. Executable records are under #raw("foundations/local_dynamics/contact_clock/recoil/driven") and #raw("gravity/compact_binary/j0651").]
