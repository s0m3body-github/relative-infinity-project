#set document(title:"What must a finite local theory know?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:19mm,top:18mm,bottom:18mm),footer:context text(size:9pt,fill:rgb("#4d6369"))[Relative Infinity Project #h(1fr) Foundations · #counter(page).display()])
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#20373b"))
#set par(leading:.6em,spacing:.7em)
#show heading.where(level:1): it => block(below:6pt,text(font:"Noto Sans",size:21pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:7pt,below:3pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#176968"),it.body))
#show link: set text(fill:rgb("#176968"))
#let muted(body)=text(size:10pt,fill:rgb("#41595e"),body)
#let wave=link("https://arxiv.org/abs/1704.05997")[Zhang et al., exact plane waves]
#let gw=link("https://doi.org/10.1103/PhysRevLett.119.141101")[LIGO–Virgo, GW170814]
#let tbl(..args)=table(inset:6pt,stroke:.4pt+rgb("#bdcccc"),..args)

= What must a finite local theory know?
#muted[Hajduch’s five-dimensional proposal · Foundations research note · 29 November 2026]

Hajduch proposes three spatial dimensions, a computational dimension, and gravitational potential. The aim is to calculate what happens in a region from the physical state there and whatever enters it. A redshift measurement can check how an emitted frequency changes between two places. It leaves open a more basic question. Can the theory predict whether two bodies, released beside one another, will meet?

*The central clock alone cannot decide.* In two exact vacuum examples its entire history is identical. The neighboring body starts at the same separation with the same relative motion. In flat space the bodies keep their separation. In a gravitational wave, a body placed along the focusing direction can reach the central one. The contact is a local event that the central body can register on its own clock. #wave

#image("encounter.svg",width:100%,alt:"The flat separation stays at its initial value. With the prescribed focusing tide the normalized separation follows cos(C/2) and reaches zero at pi cycles.")
#muted[Mathematical benchmark with a prescribed constant tidal field. The horizontal axis counts cycles of a single ideal oscillator. No astronomical clock or observed binary has been assigned these parameters.]

== Where the research changes direction
First specify the state needed to predict local motion. Then derive how that state evolves, carries a disturbance and exchanges energy and momentum with matter. Identify the physical process that sets any elementary update and how the reference clock reads it. A general radiation law and an inevitable bounce are downstream claims. The present radiation estimate takes its normalization from GR, and the bounce example stipulates a limiting density and continuation.

#pagebreak()
= A local record with a known answer

In a vacuum plane wave, use a two-dimensional transverse position $X$ and null coordinates $u,v$. The metric can be written
$ d s^2 = -2 d u d v + d X dot d X + (X^T K X) d u^2,
quad K = mat(A,B; B,-A). $
The two directional components $A,B$ have units of inverse length squared. The central body follows $X=0$, $v=u/2$, so $u$ equals its proper length. The metric and its first derivatives on this path are identical to their flat values for every $K$. The spatial variation around the path distinguishes the fields. #wave

Release a second body along a transverse spacelike arm. Parallel-transport the first body’s velocity along the arm to specify initial relative rest. For constant $K$, the exact transverse motion is $X''=K X$, where primes denote changes with $u$. Along the focusing eigenaxis with eigenvalue $-kappa$, separation evolves as $X(u)=X(0) cos(sqrt(kappa)u)$. The neighbor’s longitudinal coordinate is $v=u/2 + X dot X'/2$. At the first transverse zero both bodies also have the same $u,v$. Their trajectories actually intersect.

For central proper length $ell$ per oscillator cycle, contact occurs at $pi/(2ell sqrt(kappa))$ cycles. Flat space has no contact for a nonzero release separation. A finite rational calculation certifies the plotted example between 3.141592653 and 3.141592654 cycles. A central point value of the clock potential, even with the initial positions and velocities, cannot distinguish the examples. A scalar field over a neighborhood can encode directional data through its second spatial differences.

== Recovering the missing directions
Transport a local frame around a rectangle of transverse arm $r$ and span $h$ in $u$. For a constant wave the returned frame gives a transverse vector $b=h K r$. The full transport preserves the Lorentz norm. Its antisymmetric part gives $b$ exactly on the central unit velocity. One arm with both transverse components read fixes $A,B$ under the vacuum plane-wave assumption. A second arm checks that assumption.

#tbl(columns:(2.5fr,1.7fr),
[First arm, span $h=2/5$],[$(1/2, 1/2)$],
[First loop output],[$(17/500,31/500)$],
[Reconstructed $(A,B)$],[$(-7/100,6/25)$],
[Second arm],[$(-1/2,1)$],
[Predicted and directly transported output],[$(11/100,-1/50)$])

#muted[Exact rational fixture in units of the central reference length. It checks the directional readout on prescribed geometry. The later vacuum calculation recovers directional responses on two probe arms. This exact rectangle uses prescribed geometry.]

#pagebreak()
= How a finite rule uses the field

Along one principal axis let $X$ be separation, $P$ its change per unit central proper length, $k$ the signed tidal curvature, and $h$ the interval between local reference events. A candidate finite rule couples the endpoint changes symmetrically,
$ X_1-X_0 = h (P_0+P_1)/2, quad P_1-P_0 = h k (X_0+X_1)/2. $
For rational inputs the nonsingular update is rational and reversible. Its transfer matrix has determinant one. In a constant field it preserves $P^2-k X^2$. The curvature and the reference interval still enter as inputs.

Take two unit intervals, one focusing with $k=-1/4$ and one stretching with $k=+1/4$. From unit separation and zero initial slope, focusing first gives final separation *191/255*. Stretching first gives *319/255*. The two histories have the same central cycle count and zero accumulated rectangular-loop response across both intervals. The ordered field history carries information that a single total loses. Splitting an interval can change this update. A physical cadence or a bound on refinement error remains necessary.

== What the vacuum calculation established
A subsequent linear vacuum calculation solved for interior intervals from initial wave data and recovered both transverse wave responses. The first update also amplified a short disturbance on two different meshes. Using the spatial cell boundary to determine its body diagonal yielded a smaller state. At half the original time step, exact arithmetic proved bounded evolution for every nonconstant mode of an eight-cell-per-side periodic box on both meshes. At the original step this replacement also admitted growing modes.

These controls leave two questions open. Does the error in an actual probe record stay bounded under refinement? Can the same dynamics make moving matter source the field and respond to it? An answer to the second would connect the vacuum calculations to two-body recoil.

== Where existing observations enter
GW170814 was recorded at three differently oriented detectors. Their relative strain responses gave the collaboration a test of wave polarization. Its analysis favored a purely tensor signal over the tested purely scalar alternative by a Bayes factor above 1,000. This is evidence about the detector response under those hypotheses. This note derives no Hajduch waveform for GW170814 and makes no fit to its strain. A future comparison needs the predicted matter and light response of each instrument. #gw · #link("https://gwosc.org/events/GW170814/")[Public strain data]

#muted[The companion research note and standard-library calculation give the derivation, scope, exact fractions, termination argument, and checks under frame changes and reversed transport.]

#pagebreak()
= Can the same law work everywhere?

Hajduch aims to predict what happens locally even when nobody observes the region. Initial conditions and whatever enters through the boundary still matter. Covering a universe requires neighboring regions to agree about signals and exchanges where they meet. An observer can calculate a possible distant history from assumed inputs. Many such histories can be compatible with the records available here.

== What a smaller cell buys
For a fixed physical event and the same inputs, let $Q_n$ be the computed record after $n$ halvings of the cell size. If successive changes obey $abs(Q_(n+1)-Q_n) <= A r^n$ for every sufficiently large $n$ with known constants $A >= 0$ and $0 < r < 1$, summing gives
$ abs(Q_infinity-Q_n) <= (A r^n)/(1-r). $
Once we identify the limiting solution and control arithmetic error, a finite calculation suffices for any positive numerical tolerance. The definition assumes no fundamental cell size. The current weak-wave calculation shows decreasing differences in three directions. A bound valid for arbitrary refinement remains open.

== Which parts of the five-dimensional idea do physical work?
Take two processes in contact, described by a joint state $X$ and a local reference count $C$. If both rates share the same positive multiplier $b$, write $frac(d X, d s) = b F(X)$ and $frac(d C, d s) = b omega(X)$ for any increasing history label $s$. Where $omega>0$, division gives $frac(d X, d C) = frac(F(X), omega(X))$. Every choice of the common multiplier gives the same relation. To identify computational capacity as an independent physical quantity, specify an exchange, constraint or other consequence that survives this change of label. Comparing separated processes additionally requires a law for the signals linking them.

The largest gap is the link between gravity and matter. The two-body reduction obtains recoil using a universal mass coupling. The vacuum calculation carries waves. One common law should yield both, specify the directional neighborhood data needed for tides and fix the reaction on the source. In the quantum sector, phase transport still leaves electron–photon interactions open. For cosmology, the bounce example supplies its high-density rule and its continuation. A derivation from the same local law would give the bounce a different scientific status.

== A test of explanatory economy
Give two gravitating bodies specified initial conditions. Have one emit a signal, the other reflect it, and the first count cycles up to reception. Derive both recoil and the echo count with one coupling. Solve the same problem with the region divided at an internal boundary and check that consistent boundary data give the same records. Count the independently chosen response laws and calibrations needed to get both answers. The number of cells used to evaluate the answer belongs to its computational cost.
