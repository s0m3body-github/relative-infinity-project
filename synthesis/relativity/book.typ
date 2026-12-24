#set document(title: "Hajduch · Finite gravity and local time", author: "Relative Infinity Project", keywords: ("finite gravity", "local time", "five-dimensional process model", "relativity"))
#let teal = rgb("#115857")
#let ink = rgb("#1c2d37")
#let muted = rgb("#526875")
#let wash = rgb("#eef4f3")
#let sans = "Noto Sans"
#set page(paper: "a4", margin: (left: 23mm, right: 22mm, top: 23mm, bottom: 22mm),
 header: context if counter(page).get().first() > 1 {
  set text(font: sans, size: 8pt, fill: muted)
  [Hajduch #h(1fr) Finite gravity and local time]
 },
 footer: context {
  set text(font: sans, size: 8pt, fill: muted)
  line(length: 100%, stroke: .45pt + rgb("#b2c7c5"))
  v(2pt)
  [Relative Infinity Project #h(1fr) #counter(page).display()]
 })
#set text(font: ("Libertinus Serif","DejaVu Serif","Noto Sans"), size: 11pt, fill: ink, lang:"en")
#set par(justify:false, leading: .57em, spacing: .8em)
#set table(stroke: none, inset: (x: 5pt,y:5.5pt), align: left + horizon,
 fill: (c,r) => if r == 0 { teal } else if calc.odd(r) { wash } else { white })
#show link: set text(fill: teal)
#show heading.where(level: 1): it => block(width:100%, below: 12pt,[
 #line(length: 34mm, stroke: 1.5pt + teal)
 #v(6pt)
 #text(size: 25pt, weight: "semibold", fill: ink, it.body)
])
#show heading.where(level: 2): it => block(above: 10pt, below: 5pt, sticky:true, text(font:sans, size:14pt, weight:"semibold", fill:teal, it.body))
#show heading.where(level: 3): it => block(above: 7pt, below: 3pt, sticky:true, text(font:sans, size:11pt, weight:"bold", fill:ink, it.body))
#show math.equation.where(block:true): it => block(fill:wash, radius:3pt, inset:9pt, width:100%, align(center,it))
#let formula(body) = block(fill: wash, width:100%, radius:3pt, inset:8pt, text(font:("DejaVu Serif","Noto Sans"), size:9.5pt, body))
#let filetext(t) = text(font:"DejaVu Sans Mono",size:.85em,t)
#let external(dest, body) = link(dest, body)
#let local(dest, body) = link(label(dest), body)
#let colhead(body) = text(font:sans, size:8.3pt, weight:"bold",fill:white,body)
#let cell(body) = text(font:("Noto Sans","DejaVu Serif"),size:8.5pt,body)
#let illustration(img, caption) = block(width:100%, breakable:false, above:6pt, below:8pt,[
 #image(img,width:100%)
 #v(3pt)
 #text(font:sans, size:8.6pt, fill:muted, caption)
])

#text(font:sans, size:11pt, weight:"bold", fill:teal)[Relative Infinity Project]
#v(8mm)
#text(size:42pt,weight:"semibold")[Hajduch]
#v(1.5mm)
#text(size:27pt,fill:teal)[Finite gravity and local time]
#v(4mm)
#text(font:sans, size:10pt, fill:muted)[Research collection · 28 November 2026]
#v(7mm)
What can a finite calculation tell us about the reading on a physical clock? This collection compares five published measurements with the project’s predictions, then develops a three-clock test of a local process law with no fitted amplitude. The technical chapters give the assumptions, finite error bounds and counterexamples.
#v(5mm)
#text(font:sans,weight:"bold", fill:teal)[Contents]
#v(2pt)
#outline(title:none,depth:1,indent:0pt)
#v(7mm)
#text(font:sans, weight:"bold", fill:teal)[The scientific basis]
#v(2pt)
An atomic clock’s response to height has been measured, and relativity already predicts local elapsed readings without a universal synchronized clock. Regge calculus supplies an established way to model curved geometry with finite cells. Hajduch adds a proposed law for those cells and a five-component interpretation. Existing observations constrain the proposal; a measurement that distinguishes it from Einstein remains open. #external("https://tsapps.nist.gov/publication/get_pdf.cfm?lang=en&pub_id=905055")[Optical clock experiment] · #external("https://doi.org/10.1007/BF02733251")[Regge’s original paper]

#pagebreak(weak:true)
#heading(level:1)[#("Where Einstein matches Hajduch")] <sec-ef2375b26b6903>


#("Raise one of two optical clocks by 33 centimetres. According to Hajduch’s finite clock model, the upper clock gains about 36 cycles for every billion billion cycles counted below. Einstein’s general relativity gives the same answer. In an experiment that made this comparison, the measured rate difference was equivalent to 41 extra cycles, with an uncertainty of 16. At the precision of that experiment, Einstein matches Hajduch. Einstein predicted gravitational redshift more than a century ago. What Hajduch challenges is the conclusion we should draw from its success. How much of the mathematics that predicts a clock reading must also be part of the physical world?")


#("Einstein describes gravity through the geometry of a smooth spacetime, which mathematics allows us to divide indefinitely. An actual clock delivers a finite record. So does a telescope or a gravitational-wave detector. That leaves open an alternative worth investigating. For an experiment with a stated duration and precision, could a finite set of physical rules predict the result with an error demonstrably smaller than the instrument can resolve? The finiteness of our records alone cannot settle whether nature is continuous. It does give us a precise way to ask how much continuity the evidence requires.")


#("Hajduch starts with the idea that time has no independent physical existence. An atom oscillates. A particle decays. A clock accumulates cycles between two events. What we call a rate expresses how much one process changes while another undergoes a specified change. In this picture, reality has five proposed dimensions. Three describe spatial relations. The fourth, computational capacity, describes a system’s ability to undergo distinguishable internal changes. The fifth, gravitational potential, helps determine how processes at different locations compare. Establishing the last two as independent physical dimensions would require a way to measure their effects separately. If both always multiply every clock rate by the same combined factor, even a perfect clock comparison can recover only that combined effect.")


#("Einstein already allows each clock to keep its own time. Two clocks can leave together, follow different paths and compare their readings when they meet again. Neither needs to know what time it was at the other clock halfway through the journey. This matters for a proposed test of absolute rest. Launch two identical clocks in opposite directions at equal speeds and have each store its reading when it cuts a wire placed the same distance from the launcher. The returning signals can arrive whenever they arrive. Special relativity predicts equal stored readings in every freely coasting laboratory under those conditions. To identify absolute rest, Hajduch would have to predict a particular difference that depends on the motion of the whole apparatus. An analysis of archived British and German optical-clock data found no resolved signal for the particular preferred direction tested.")


#("The finite gravity proposal goes further than reinterpreting clocks. It builds on Tullio Regge’s method of assembling geometry from finite cells. Carry a direction around a closed loop of cells and compare it with the direction you started with. The mismatch records curvature. Hajduch proposes a different rule for how that mismatch enters the gravitational equation. For small disturbances of a regular flat network, the Hajduch and Regge equations agree through second order. The first four-cell example inadvertently placed some boundary triangles at exactly zero spacetime area, outside the stated assumptions. With that input corrected and every face checked, the two answers still separate by more than the arithmetic uncertainty.")


#("Bisect the path of the mass and the finer network acquires an extra equation. The inherited lengths fail that equation under both laws, even though every face of the finer network has valid geometry. Finding how the two clock predictions change requires solving the finer network afresh. The present construction also treats the intervals connecting events as independent geometric quantities. Deriving those relationships from the five proposed dimensions remains an open problem.")


#("An orbit gives a sense of the precision at stake. The star S2 follows an elongated path around the centre of our galaxy. Its point of closest approach shifts on successive orbits. For representative orbital dimensions, Hajduch’s original finite free-fall rule and Einstein’s spherical solution differ by about three hundredths of an arcsecond per orbit. The uncertainty in the published 2020 measurement corresponded to roughly 140 arcseconds in the orbital plane. That comparison cannot favor either prediction. A finite calculation also reproduces the observed scale of orbital decay in the binary pulsar PSR B1913+16, but it uses Einstein’s radiation formula and masses inferred using relativity. The harder achievement would be to obtain that decay from Hajduch’s own gravity equation, with the radiation strength fixed in advance.")


#("The sharpest criticism falls on the original model. Imagine two concentric spheres around an isolated spherical star, with vacuum between them. Einstein’s solution assigns the same enclosed mass to both. Hajduch’s original assumption that a single factor governs both clocks and rulers gives two different masses. Changing the shape of that one factor cannot recover both Einstein’s clock rates and his spatial geometry throughout the exterior. There is a finite repair. Give the clock rate and the radial ruler separate roles in a single law for adjacent spheres. Supply the stellar mass at the inner sphere and choose a clock unit at the outer one. The equations then give the same enclosed mass at every sphere and predict the ratio of any two stationary clock readings. Inserting another sphere leaves the answers at the original ones unchanged.")


#("That repair draws on Einstein’s law specialized to a static spherical vacuum. Its success establishes something specific. Finite arithmetic can reproduce those exterior mass and clock relations exactly for squared rates at rational radii and mass, and to any stated positive tolerance for the rates themselves. The earlier orbital difference belongs to the discarded common-factor assumption. Getting the repaired spherical law from Hajduch’s general equation for finite cells would be a further result.")


#("At the largest scale, Hajduch asks whether gravitational contraction must eventually reach a finite density and reverse, with the Big Bang representing the expanding side of an earlier collapse. A model of a closed universe can be constructed in which density rises, peaks and falls while a local clock counts forward throughout. Finiteness by itself also permits a universe to reach its smallest volume and stay there. In the present example a chosen density law produces the reversal. An argument that our universe must bounce would have to derive that law, account for the observed expansion and identify a surviving feature that astronomers could look for.")


#("We now know where the finite account succeeds, and where an observation could teach us something new. Two descriptions can predict the same raised-clock reading. A finite shell law can even reproduce a whole family of Einstein’s predictions. To choose between the physical theories, we need an observable for which their predictions separate by more than the uncertainty, with the assumptions fixed before looking at the result. Whether nature ever sides with Hajduch where the two disagree is the open question.")


#pagebreak(weak:true)
#heading(level:1)[#("Hajduch and Einstein compared with five measurements")] <sec-656bd2b5c37755>


#("Raising an atomic clock and tracking a gyroscope in orbit give two examples where a Hajduch finite calculation and Einstein’s general relativity (GR) agree at the precision of the observation. Mercury gives a different result. Its orbit rules out the simplest clock rule in the original finite model, and the revised coefficient was chosen with that evidence in hand.")


#("The Hajduch column names the rule used in each calculation. Deriving all five rows from the project’s general finite field equation remains open. Years indicate publication. The ± values in the measurement column are the experiments’ quoted uncertainties.")


#table(columns:(1.18fr, .84fr, 1.2fr, .92fr), table.header(colhead[#("Experiment and observable")],colhead[#("Published measurement")],colhead[#("Hajduch finite calculation")],colhead[#("Einstein prediction")]),cell[#("Raised optical clock, 2010. Fractional frequency increase, in units of 10⁻¹⁷")],cell[#("+4.1 ± 1.6")],cell[#("+3.60, weak-field clock rule")],cell[#("+3.60, gravitational redshift")],cell[#("Gravity Probe B, 2011. West–east gyroscope drift, milliarcseconds per year")],cell[#("−37.2 ± 7.2")],cell[#("−39.2, finite rotating-source rule")],cell[#("−39.2, mission prediction for frame dragging")],cell[#("MESSENGER at Mercury, 2017. Fitted gravitational nonlinearity parameter β − 1, dimensionless")],cell[#("(−2.7 ± 3.9) × 10⁻⁵")],cell[#("")#strong[#("+0.5")]#(" with the original linear clock cost, ")#strong[#("0")]#(" with the calibrated quadratic cost")],cell[#("0")],cell[#("Star S2, 2020. Fitted orbital precession amplitude relative to leading GR")],cell[#("1.10 ± 0.19")],cell[#("1 at the order fitted, using the calibrated free-fall rule")],cell[#("1 at the order fitted")],cell[#("Binary pulsar PSR B1913+16, 2016. Intrinsic orbital period change, in units of 10⁻¹² seconds per second")],cell[#("−2.398 ± 0.004")],cell[#("−2.40210, finite evaluation using GR’s radiation law and rounded masses")],cell[#("−2.40210 on the same inputs")])


#heading(level:2)[#("What each comparison tells us")] <sec-ddb4675f524b2a>


#("")#strong[#("A clock raised by 33 centimetres.")]#(" Chou and colleagues compared two aluminium-ion clocks before and after raising one of them. In the local weak field, both calculations give the fractional change as gΔh/c². With Δh = 0.33 m, local acceleration taken as 9.80 m/s² and c = 299,792,458 m/s, the result is +3.5983 × 10⁻¹⁷. The higher clock ran faster. Its measured shift was 0.31 quoted statistical uncertainties above the common prediction. The experiment resolves the height effect and has insufficient precision to distinguish these two clock rules. ")#external("https://tsapps.nist.gov/publication/get_pdf.cfm?lang=en&pub_id=905055")[#("Measurement, Fig. 3")]#(" · ")#local("sec-df11629a2e0e20")[#("Project clock calculation")]


#("")#strong[#("A gyroscope orbiting a rotating Earth.")]#(" Gravity Probe B tracked four gyroscopes against the guide star IM Pegasi. The table uses the mission’s combined, corrected drift along its west–east axis. The finite calculation uses Earth’s measured spin, an orbital radius of approximately 7,018 km from in-flight tracking, and a rule coupling the gyroscope orientation to light travel around a local loop. With a circular polar orbit approximation, it gives −39.2198 to −39.2194 milliarcseconds per year at the stated inputs. That interval bounds the numerical calculation. The experimental uncertainty is ±7.2 in the same units. Both predictions are about 0.28 quoted uncertainties from the observation. ")#external("https://arxiv.org/pdf/1105.3456")[#("Mission result and GR prediction, Table II")]#(" · ")#local("sec-7129c745f73c24")[#("Finite calculation and input sources")]


#("")#strong[#("Ranging to a spacecraft at Mercury.")]#(" Park and colleagues used radio ranging to MESSENGER and a separate Cassini constraint on spatial curvature to infer β, which describes one nonlinear contribution of gravity to Mercury’s orbit. In the early Hajduch clock rule the cost of a local process was 1 + u + λu², where u is the dimensionless gravitational potential. The assumed clock and ruler laws give β − 1 = ½ − λ. Setting λ = 0 gives +0.5, far outside the observed range. Within this family the published constraint translates to λ = 0.500027 ± 0.000039. Choosing the simple value ½ gives Einstein’s prediction. Mercury therefore supplies evidence against the linear version and serves as calibration for the quadratic version. ")#external("https://dspace.mit.edu/entities/publication/376acd74-0228-439d-ba96-2fef07d91acf")[#("Published ranging analysis")]#(" · ")#local("sec-6964d5e43bbf6f")[#("Derivation of β")]


#("")#strong[#("A star passing the Galactic centre.")]#(" The GRAVITY Collaboration inferred the precession of S2 from sky positions and line-of-sight velocities, including observations around its 2018 closest approach. Its 2020 fit measured the amplitude in the table. At representative turning radii from that fit, multiplying the amplitude by the leading prediction gives an equivalent ")#strong[#("13.4 ± 2.3 arcminutes per orbit")]#(". For those same physical radii, the original finite free-fall calculation gives ")#strong[#("12.16717 arcminutes")]#(", and the Schwarzschild geodesic gives ")#strong[#("12.16664 arcminutes")]#(". Their difference is about ")#strong[#("0.032 arcseconds")]#(" against an observational uncertainty of about ")#strong[#("140 arcseconds")]#(". This is a comparison of scales using the published fit. Testing that small difference would require fitting both trajectories to the sky data. The difference belongs to the old common clock-and-ruler rule. The repaired static shell model recovers Schwarzschild and gives the same orbit if the star follows a geodesic. ")#external("https://arxiv.org/pdf/2004.07187")[#("Published amplitude and orbital inputs")]#(" · ")#local("sec-d2a98d16ccad69")[#("Matched-radius calculation")]#(" · ")#local("sec-19f4473cb423d2")[#("Repaired shell model")]


#("")#strong[#("Two neutron stars spiralling together.")]#(" Weisberg and Huang inferred the shortening of the orbital period from radio pulse arrival times. The observed derivative was −2.423 ± 0.001 before the correction for relative Galactic acceleration, in the table’s units. For the calculation, the orbital period is 0.322997448918 days, the eccentricity is 0.6171340, and the rounded component masses are 1.438 and 1.390 solar masses. The masses come from other timing parameters interpreted using GR. A finite sum over six orbital phases evaluates the angular average in Einstein’s leading radiation formula exactly. The resulting −2.40210 is about one quoted observational uncertainty from the corrected measurement. The authors report −2.40263 ± 0.00005 using their full-precision timing solution. The agreement demonstrates a finite calculation of a measured radiation effect. An independent Hajduch prediction still requires a radiation law derived from its own field equation. ")#external("https://arxiv.org/pdf/1606.02744")[#("Published timing analysis, Eqs. 15 and 22–23")]#(" · ")#local("sec-5627da14953c7a")[#("Finite sum and inputs")]


#("The clock and gyroscope measurements resolve effects that both calculations predict. Mercury discriminates between two versions of the finite clock rule. S2 shows how two predictions can differ by a computable amount that existing data cannot resolve. The pulsar shows why using the same successful physical law twice gives one empirical test of that law.")


#pagebreak(weak:true)
#heading(level:1)[#("A parameter-free test of local clock rates")] <sec-3ed7acec175a0d>


#set text(size:10.5pt)

#("Local elapsed counts survive the Mercury result. Mercury constrained a choice of how clocks, rulers and free-falling matter respond to gravity. To see what fixes the old quadratic coefficient in the repaired spherical exterior, put u = GM/(rc²), where r is the normalized isotropic radius, 0 ≤ u < 2, and set the distant clock normalization to one. The exact inverse stationary clock rate C = 1/f and ruler scale S obey")


$ C_("GR") (u)=(2+u)/(2-u)=1+u+u^2/2+u^3/(2(2-u)), quad S(u)=(1+u/2)^2 $


#("Thus the quadratic clock coefficient is exactly ½ and the quadratic ruler coefficient is ¼ in this convention. Both follow from the reduced gravity law. Mercury helped calibrate the ")#emph[#("earlier")]#(" common-factor model. Local clock counting by itself specifies neither coefficient. ")#local("sec-656bd2b5c37755")[#("Mercury measurement and model assumptions")]#(" · ")#local("sec-5b909e291eddae")[#("Static shell derivation")]


#("")#strong[#("A different, parameter-free clock hypothesis.")]#(" Emit a regular pulse train at stationary shell i and count the cycles at stationary shell j between the first and last arrivals. Let Qᵢⱼ be this receiver count divided by the corresponding emitter count for identical calibrated clocks. Ratios compose along stationary links. Make one extra physical assumption: the ratio depends only on the difference x = uᵢ−uⱼ, even when both sites are moved to a different background potential. Fix u independently of those clock readings by a source mass and the matched spatial geometry R = r(1+u/2)². Using a potential ")#emph[#("defined")]#(" from the logarithm of the measured clock rate would make the assumption circular.")


#("Then Q(x+y)=Q(x)Q(y), Q(0)=1. Ordinary weak-field normalization gives Q′(0)=1. Differentiating the composition rule in y at zero gives Q′(x)=Q(x), hence Q(x)=exp(x). In the finite formulation the project’s rational polynomial enclosures evaluate this candidate to any positive requested width; reversing the pulse comparison takes the reciprocal. The exponential clock cost has quadratic coefficient ½ and cubic coefficient ⅙. The Schwarzschild clock cost above has cubic coefficient ¼. This alternative keeps the repaired spatial geometry as a hypothesis while replacing its clock coupling. It is a candidate stationary clock law. Its derivation from the general Hajduch edge law, and a consistent extension to moving matter, remain open. ")#local("sourcefiles")[#("Finite exponential and composition certificate")]


#("")#strong[#("A three-clock discriminator.")]#(" Pick three stationary shells with independently known potentials u+d, u, u−d, with 0 < d ≤ u and u+d < 2. Send identical pulse trains from the inner to the middle shell and from the middle to the outer shell. The difference-only hypothesis gives Q₁₂/Q₂₃ = 1 exactly. Using the Schwarzschild clock factors gives")


$ Q_(12)/Q_(23)-1=(8u d^2)/((2+u)^2 ((2-u)^2-d^2)) > 0 $


#("There is no clock synchronization or fitted amplitude in this comparison. Ordinary GR also composes stationary clock ratios; the distinguishing assumption is that the two equal increments in the independently specified u give identical ratios.")


#("")#strong[#("Scale in an actual clock network.")]#(" Zheng and colleagues compared five strontium ensembles spaced by 2.5 mm. Their measured fractional frequency gradient, in their sign convention, was (−12.4 ± 0.7 statistical ± 2.5 systematic) × 10⁻¹⁹ per centimetre. Their expected gradient magnitude gives an adjacent potential step d ≈ 2.725 × 10⁻¹⁹ to leading order. For one outward link from u+d to u, d(log C_GR)/du − 1 = u²/(4−u²). At Earth's approximate spherical potential u ≈ 7 × 10⁻¹⁰ the predicted single-link separation in log frequency ratio is therefore about 3.3 × 10⁻³⁸. Earth’s rotation, tides and local mass distribution are omitted in this scale estimate. The publication measured a gradient; equal height intervals do not guarantee exactly equal potential steps. The estimate establishes why that measurement cannot select between these stationary laws. ")#external("https://www.nature.com/articles/s41467-023-40629-8")[#("Five-ensemble measurement")]


#set text(size:11pt)

#pagebreak(weak:true)
#heading(level:1)[#("Hajduch — a finite Einstein candidate")] <sec-30b6d815d014c4>


#("")#strong[#("Hajduch")]#(" is this project's name for a proposed finite, event-based law of gravity. A clock counts changes on its own path. A light pulse or a meeting connects records at different places. The mathematical question is whether one rule for finite loops of these events predicts the readings that we attribute to curved spacetime.")


#("This note specifies a field equation on a general finite network of four-dimensional cells, solves a sourced nonlinear case and records a pulsar measurement that its radiation sector must reproduce. The cell geometry and the reference equation come from Regge calculus. The particular choice of finite curvature response below is a project hypothesis. Its agreement with full general relativity and its derivation from the proposed computational and gravitational components remain open. ")#external("https://doi.org/10.1007/BF02733251")[#("Regge, ")#emph[#("General relativity without coordinates")]]


#heading(level:2)[#("1. Physical records and field variables")] <sec-808092bd0c3b26>


#("Choose a finite, oriented collection of events and join them into Lorentzian four-simplices, each specified by five events and ten signed squared intervals. Adjacent cells agree on the six intervals of a shared tetrahedron. Write qₑ for a signed squared interval in length units squared, with signature (−,+,+,+). Require a Lorentzian Gram matrix in each cell, consistent causal orientation, and regular, non-null triangles and faces for the equations below. For a vertex chosen as origin the Gram entries are (q₀ᵢ + q₀ⱼ − qᵢⱼ)/2. These data determine lengths, areas, volumes and the change of local frame across each face. A finite patch needs specified boundary data and a matter model.")


#("On a timelike path made of inertial segments of the cells, an ideal clock with local light length ℓ₀ per calibrated cycle records")


#formula[#("ΔC = Σₑ √(−qₑ)/ℓ₀.")]


#("A light path follows connected, future-directed zero-interval segments through the cells. Two paths that reunite permit a difference of their clock counts, regardless of either clock's initial zero. In the author's five-component description the three spatial components specify local directions, the computational component supplies the reference process, and relative gravitational potential can be read from stationary clock comparisons. In a changing field a single potential value does not determine the directional intervals around an event. Treating those intervals as dynamical link data is an explicit extension. The four-simplex organizes event relations and introduces no universal clock index. Explaining those link data from the five components alone is a further physical question.")


#heading(level:2)[#("2. The field equation")] <sec-dedc064808beaa>


#("Carry a local frame once around a triangle h through its incident cells. The mismatch on return, its holonomy, acts in the two-dimensional plane normal to the triangle. Use the Lorentzian Regge sign for the deficit δₕ in the gravitational action, so a missing spatial wedge around a timelike triangle has positive δₕ. For a rotation choose the branch continuously connected to the flat loop with |δₕ| < π/2. A spacelike triangle on a causally regular loop has a signed boost rapidity. Fix the orientation of the normal-plane generator consistently when extracting the sign. ")#external("https://arxiv.org/abs/1908.10022")[#("Lorentzian angles and action conventions")]#(" · ")#external("https://doi.org/10.1088/1361-6382/ad37e9")[#("Lorentzian hinge geometry")]


#("Let Aₕ be the proper area of the triangle, Vσ the proper four-volume of cell σ, Λ the cosmological constant, and Sₘ the matter action. ")#strong[#("For every interior edge e the proposed Hajduch balance is")]#("")


$ sum_(h supset e) (partial A_h)/(partial q_e) K_h - Lambda sum_(sigma supset e) (partial V_sigma)/(partial q_e) = - (8 pi G)/(c^3) (partial S_"m")/(partial q_e) $
$ K_h = cases(sin delta_h & "rotation", sinh delta_h & "boost") $


#("The derivatives denote local geometric weights obtained by varying just one interval while holding the others fixed. There is a finite algebraic expression for each weight. For a triangle or four-simplex of dimension k, let G be its Gram matrix and W = √|det G|/k! its proper volume. Form Bₑ from the coefficients of qₑ in the entries of G. Then ∂W/∂qₑ = W tr(G⁻¹Bₑ)/2. For rational intervals the trace is rational and only the volume needs a square-root enclosure. The right-hand side says how matter loads that edge. A point particle of mass m on a timelike segment contributes −mc√(−qₑ) to Sₘ. For a particle crossing cell interiors, extremize the sum of the segment actions over interior crossing positions with endpoints fixed. This specifies test motion in the assigned geometry. Compatibility between general matter evolution and all the gravitational balances is an outstanding constraint.")


#("")#strong[#("Why this finite response?")]#(" For an oriented normal-plane transport matrix H the generator coefficient in (H−H⁻¹)/2 is sin δ for a rotation and sinh δ for a boost. Adjacent changes of frame can be composed before reading that coefficient. Their rational half-angle or half-rapidity parameters give exact rational products. The program assembles an edge residual from such compatible transports and geometric weights. General intervals may require outward-rounded algebraic enclosures. A rotation matrix alone cannot count complete revolutions; the small-deficit branch and causal gluing are part of the domain. ")#local("sourcefiles")[#("Implementation")]


#("")#strong[#("The discrete Einstein reference.")]#(" Replacing Kₕ with δₕ gives the Regge edge equation. It follows by varying the gravitational action (c³/8πG)(Σ Aₕδₕ − ΛΣ Vσ) plus Sₘ and the appropriate boundary term for fixed boundary geometry. The simplex Schläfli identity cancels the angle variations in that reference action. The proposed Hajduch equation directly postulates the loop response. Varying an action made by substituting sin δ or sinh δ inside Aₕδₕ would produce extra angle-variation terms. A conserved variational completion of the Hajduch response has yet to be established. ")#external("https://doi.org/10.1007/BF02733251")[#("Regge")]#(" · ")#external("https://web.physics.ucsb.edu/~quniverse/papers/boundary_terms_regge84-wSorkin.pdf")[#("Hartle and Sorkin on boundary terms")]


#("")#strong[#("What can already be bounded.")]#(" On the same geometry with |δₕ| ≤ d < 1, each mismatch |Kₕ−δₕ| is at most d³/[6(1−d²)]. For rotations this follows from the cubic sine remainder and for boosts from the positive hyperbolic-sine series. Thus the change in one edge residual is at most that bound times Σₕ |∂Aₕ/∂qₑ| over its incident triangles. This is a local, fixed-geometry certificate. Converting it to errors on solved intervals, pulse arrivals or clock counts requires stability of the coupled system and control under refinement.")


#("One consequence concerns weak fields. Start from a regular flat mesh and perturb its squared intervals smoothly by an amplitude ε, keeping its connectivity and causal types fixed. Each deficit is then O(ε), and the area weights stay bounded. The Hajduch and Regge residuals agree through second order in ε for the same matter law. In particular their linearized equations on that mesh coincide. An independent prediction for the energy carried by a wave still requires a flux law and a connection to measured detector or timing records.")


#heading(level:2)[#("3. A nonlinear calculation with a material source")] <sec-48bac448630eb5>


#("Glue four four-simplices around one timelike interior edge. Its two tips and any three of four surrounding spatial vertices define one cell. Hold fixed the squared interval b from either tip to each outer vertex and the squared length L² between outer vertices. The only free squared interval is q < 0. Put a point mass with gravitational length μ = Gm/c² on this edge and take Λ = 0. This is a finite boundary-value example. Its input numbers are mathematical checks.")


#("Each of the four interior triangles has area A = √(−qs)/2 with s = b−q/4. Projecting the edges first off the timelike edge and then off the radial direction in the triangle gives the dihedral cosine z = (s−L²/2)/(2s−L²/2). Three cells meet at each such triangle, so δ = 2π−3 arccos z. The full edge balance reduces to")


#formula[#("μ = [(b−q/2)/(4π√s)] K,")#linebreak()#("K_Hajduch = √(1−z²)(1−4z²),       K_Regge = δ.")]


#("On 3L²/8 ≤ s < L²/2, z rises from −1/2 toward zero and δ rises from zero toward π/2. With 0 < b < 3L²/8 the prefactor increases with s. Exclude b = L²/4 and b = L²/3 to keep the fixed tip triangles and tetrahedra non-null. Each law then has a unique root for a source between zero and its endpoint value. The code uses a conservative common source bound. Two interior probes per iteration allow exact-rational root bracketing even if one probe hits the root. Once a sign is certified the bracket contracts by at least one third. Increasing square-root and angle precision resolves at least one of the two signs after finitely many operations.")


#("With b = 5/2 and L² = 8, vacuum gives q = −2 exactly under both laws. With μ = 0.05 the Regge solve gives q ≈ −2.389527147 and the Hajduch solve gives q ≈ −2.396071975. Each certified bracket is narrower than 10⁻⁸ in squared-length units. The original demonstration used b = 2, L² = 8. Its reduced interior equation could be evaluated, but the Gram determinant of a tip triangle, L²(b−L²/4), vanished. The corrected example satisfies the regularity assumptions. Its two roots remain distinct on the fixed complex. ")#local("sourcefiles")[#("Reproduce the solve")]#(" · ")#local("sec-bea4ae7f17bc53")[#("Result of a midpoint refinement")]


#heading(level:2)[#("4. A necessary revision in the spherical sector")] <sec-9b29479562add0>


#("The ")#local("sec-19f4473cb423d2")[#("finite radial action and midpoint refinement test")]#(" now give a static shell solution and an explicit new edge equation on bisecting the four-cell example in §3. The static solution assumes the spherical reduction of Einstein gravity. The midpoint test uses the four-dimensional candidate directly.")


#("The original model uses u = m/r, with m = GM/c² here, and the same s = 1+u+u²/2 for a spatial ruler and a clock cost. At physical radius R = rs, the static spherical metric gives the invariant enclosed mass length M_enc = R[1−(dR/dℓ)²]/2, with radial proper length element dℓ = s dr. In empty Schwarzschild space this quantity must equal m on every shell. The original rule instead gives the exact result")


#formula[#("M_enc/m = 1 + u/(2+2u+u²).")]


#("At r = 2m and 4m this gives 15/13 and 45/41 respectively. The discrepancy is geometric and persists at any arithmetic precision. It explains why exact Einstein recovery requires revisiting the original single-factor rule. Its earlier clock, echo and orbit predictions still belong to that original model. ")#external("https://doi.org/10.1103/PhysRev.136.B571")[#("Spherical mass definition")]#(" · ")#local("sec-a34da4111422db")[#("Original predictions")]


#("For the ")#strong[#("exact Schwarzschild reference branch")]#(", keep the finite radial flux giving u and assign the spatial scale S = (1+u/2)² and stationary clock factor f = (1−u/2)/(1+u/2) for 0 ≤ u < 2. Then R = rS, dR/dℓ = f and R(1−f²)/2 = m identically. Even the finite secant between distinct shells i and j has the exact value ΔR/Δr = 1−uᵢuⱼ/4. Thus rational inputs give rational stationary frequency ratios fᵢ/fⱼ on every mesh. These responses encode the known Schwarzschild exterior in isotropic coordinates. Deriving them from a sequence of solved Hajduch cells would establish a stronger correspondence. ")#external("https://relativite.obspm.fr/blackholes/bholes.pdf")[#("Schwarzschild exterior")]#(" · ")#local("sourcefiles")[#("Rational shell checks")]


#heading(level:2)[#("5. A measured radiation target")] <sec-5627da14953c7a>


#("PSR B1913+16 is a binary in which radio pulse arrival records reveal shortening of the orbital period P. The measurement below is the timing team's fit corrected for relative Galactic acceleration. For this benchmark adopt Einstein's leading quadrupole radiation strength and balance the energy carried outward against the binary's orbital binding energy. The orbit is an adiabatically evolving Newtonian ellipse for the leading radiation calculation, with masses inferred from relativistic timing. This additional correspondence assumption supplies the radiation normalization; the nonlinear cell experiment in §3 does not derive it. ")#external("https://doi.org/10.1103/PhysRev.131.435")[#("Peters and Mathews")]#(" · ")#external("https://arxiv.org/pdf/1606.02744")[#("Weisberg and Huang, Tables 2 and 3 and Eqs. 15 and 22")]


#("The orbital average has a finite evaluation. For true anomaly φ set x = cos φ. Weighting the instantaneous quadrupole power by the dwell interval on the orbit gives the polynomial")


#formula[#("(1+ex)² [12(1+2ex+e²) − 11e²(1−x²)] / 12.")]


#("Its angular mean is exact at six equally spaced phases because its highest harmonic is four. The six x values are 1, 1/2, −1/2, −1, −1/2, 1/2. The mean is B = 1 + 73e²/24 + 37e⁴/96. With masses in solar units and T☉ = GM☉/c³ in the timing paper's units, energy balance gives")


#formula[#("dP/dt = −(192π/5)(2πT☉/P)^(5/3) m₁m₂/(m₁+m₂)^(1/3) B/(1−e²)^(7/2).")]


#("The reporting variable is a dimensionless period change per unit elapsed timing reference. Observers recorded arrivals locally and used a barycentric timing model to infer it. The formula uses that model's time convention. The calculation raises the magnitude to the sixth power, bounds π by rational arctangents, and brackets a single sixth root with integers. At fixed physical inputs it terminates at any positive rational target width. The example requests 10⁻¹⁹ in dP/dt. ")#local("sourcefiles")[#("Executable arithmetic")]


#table(columns:(1fr,1.4fr), table.header(colhead[#("PSR B1913+16 quantity")],colhead[#("dP/dt in 10⁻¹² seconds per second")]),cell[#("Published timing fit")],cell[#("−2.423 ± 0.001")],cell[#("Published Galactic correction subtracted from that fit")],cell[#("−0.025 ± 0.004")],cell[#("Published intrinsic orbital decay")],cell[#("−2.398 ± 0.004")],cell[#("Finite leading-quadrupole calculation at rounded inputs")],cell[#("−2.402102")])


#("The inputs are P = 0.322997448918 days, e = 0.6171340, T☉ = 4.925490947 μs and masses 1.438 and 1.390. The authors obtained the masses using GR relations for periastron advance and the combined redshift and time-dilation timing parameter, independently of the orbital decay parameter for this comparison. The residual is +1.03 quoted observational standard errors using the displayed central values. Rounding the mass inputs matters at the last displayed digits. The finite arithmetic interval excludes input, Galactic and model uncertainties. This reproduces the scale of a measured radiative effect conditional on the GR timing and radiation assumptions. A prediction specific to Hajduch would require computing the radiation and arrival records from the finite field equations with an uncertainty small enough to distinguish them. ")#external("https://arxiv.org/abs/1606.02744")[#("Published measurement and method")]


#heading(level:2)[#("6. What decides the general claim")] <sec-0639544e64df6b>


#enum(spacing: 5pt,[#("")#strong[#("Matter and conservation.")]#(" Derive a compatible matter exchange law and the discrete constraints, or exhibit an admissible finite complex and conserved source for which the proposed balances conflict. That would rule out this closure as written.")],[#("")#strong[#("Refinement and observable records.")]#(" Solve a family of complexes for the same mass and boundary observations. Track a pulse ratio and a clock-count difference as loop areas shrink. Bound the effects of cell shape, allowed refinements and initial data. The spherical mass identity in §4 supplies a coordinate-independent diagnostic.")],[#("")#strong[#("Radiation from the cells.")]#(" Compute the two directional wave responses, outgoing energy and binary orbital decay with the normalization fixed by the same matter coupling used in the static problem. Compare with measured timing or strain and propagate the nuisance-parameter uncertainties. This would connect the general candidate to the measurement in §5.")])


#heading(level:2)[#("7. How the earlier results fit together")] <sec-c73280723c6827>


#table(columns:(1fr,1.4fr), table.header(colhead[#("Question")],colhead[#("Result on record")]),cell[#("What does “finite” buy us?")],cell[#("The critical-magnet calculation bounds an equilibrium threshold probability for a specified rational Curie–Weiss proxy. It illustrates the distinction between arithmetic precision and an observer's chance of detecting an event. Independent review of the general magnet bound remains open. ")#local("sourcefiles")[#("Relative Infinity, §§4 and 10")]],cell[#("What is the computational component?")],cell[#("Two local processes can compare counts between a pair of events. The baseline specifies a bound on quantum transitions achievable for stated energy data. Identifying a common physical resource behind clocks, motion and gravity requires an independent measurement. ")#local("sourcefiles")[#("Process Budget Theory, §§4 and 9")]],cell[#("Can opposed clocks find absolute rest?")],cell[#("Equal wire-triggered counts follow in every coasting laboratory under special relativity. A specified dependence on the laboratory's motion would give a different test. The archived NPL/PTB comparison yielded an interval containing zero for the tested directional signal. ")#local("sec-316345c968c76b")[#("Wire protocol")]#(" · ")#local("sec-0aa7a1c4030954")[#("Archive and fit")]],cell[#("Which gravitational effects have measurements?")],cell[#("The evidence record covers raised clocks, S2 redshift and orbital precession, and the Gravity Probe B gyroscope drift. It records which local laws and measured inputs each comparison uses. Reproducing those results with one solved Hajduch geometry remains open. ")#local("sec-099962023c87cc")[#("Clock and orbit evidence")]#(" · ")#local("sec-a34da4111422db")[#("Free fall and rotation")]],cell[#("Must a collapsing universe bounce?")],cell[#("A specified density law produces a turning point in the closed, homogeneous dust example. Its local reference process counts forward through the reversal. The critical density, the inevitability of cosmic recollapse and an observable signature have yet to be derived from the general equation. ")#local("sec-5caad3594d642d")[#("Cosmological example and assumptions")]])


#("To reproduce the new calculations from the project directory, run ")#filetext("python3 hajduch.py")#(" for the edge and spherical-shell checks and ")#filetext("python3 hajduch_binary.py")#(" for the pulsar comparison. Both use the Python standard library and exact rational bounds.")


#pagebreak(weak:true)
#heading(level:1)[#("Can the same finite law give the mass and the clock readings?")] <sec-19f4473cb423d2>


#("The first Hajduch model assigned one factor to both a spatial ruler and the inverse rate of a stationary clock. It can match a small measured clock shift while assigning different enclosed masses to two spheres in the same vacuum. Here a finite radial action fixes the shell mass and clock ratio together. It implements the static spherical reduction of Einstein gravity. A separate midpoint calculation below tests the project's proposed four-dimensional curvature equation directly. The two calculations make different claims.")


#heading(level:2)[#("Why changing a coefficient cannot save the single-factor rule")] <sec-968cef6b7e735f>


#("Use isotropic radius r, normalized so a distant ruler has unit scale, and set x = m/(2r), with mass length m = GM/c². In this radial convention the exact Schwarzschild spatial scale is S = (1+x)² and the stationary clock rate is f = (1−x)/(1+x). Their product is 1−x². Any common-factor rule S = s, f = 1/s instead gives fS = 1 at every radius, for every possible function s. A constant change of clock or length units cannot remove the radial variation. Thus even a polynomial of arbitrarily high degree in the common factor cannot recover both responses on an exterior interval with m > 0. This argument uses the same isotropic coordinate and the same normalization on both sides. In the original example the invariant mass discrepancy also survives a coordinate change. ")#local("sec-9b29479562add0")[#("Original calculation")]


#heading(level:2)[#("One action for the exterior of a static spherical source")] <sec-5b909e291eddae>


#("Assume vacuum between the shells, zero cosmological constant, zero rotation, a static source, and identical stationary ideal clocks. Label finitely many ordered spheres by ")#strong[#("areal radius")]#(" R, their circumference divided by 2π. Place the inner sphere outside the material source and require R₀ > 2m. Define D as the local outward change of areal radius per proper radial length, on the positive exterior branch. It is a local ruler response; a secant across a thick shell in general gives a different number. Define f as the stationary clock rate in a common, arbitrary normalization. The operational observable is fᵢ/fⱼ, the frequency received at j relative to the emitter's proper frequency at i, measured by identical calibrated processes. A pulse train spanning N emitter cycles spans N fⱼ/fᵢ receiver cycles. Initial clock offsets cancel.")


#("Write Mᵢ = Rᵢ(1−Dᵢ²)/2 and wᵢ = fᵢ/Dᵢ. The first is the invariant spherical mass length for a static slice. Fix one inner mass M₀ = m and one outer normalization wₙ = b > 0. For n intervals choose the finite action")


$ I = sum_(i=0)^(n-1) w_i (M_(i+1)-M_i) - b M_n $


#("This choice has a known physical origin. In areal radius the static metric has radial proper length dR/D and stationary lapse f. The curvature of its spatial slice is 4(dM/dR)/R². The lapse times the proper volume of a thin shell multiplies this by 4πR²(f/D)dR. Up to a constant and a boundary term, the reduced Einstein action is therefore the integral of w dM. The finite sum takes w at the inner end of each interval. The last term permits a free outer mass and fixes its conjugate weight. The clock coupling w = f/D comes from this choice of gravity law. Conservation of a scalar mass by itself would leave f undetermined. Static symmetry is an assumption here. ")#external("https://arxiv.org/pdf/gr-qc/0408067")[#("Deser and Franklin, static reduction")]#(" · ")#external("https://doi.org/10.1103/PhysRev.136.B571")[#("Misner and Sharp, spherical mass")]


#("Vary any free wᵢ by a finite increment. The coefficient of that increment is Mᵢ₊₁−Mᵢ. Vary an interior Mᵢ and the coefficient is wᵢ₋₁−wᵢ. At the outer boundary it is wₙ₋₁−b. Stationarity therefore propagates m outwards and b inwards. These independent variables cover the positive exterior branch because D is positive and R fixed. They give a unique solution, apart from the already specified clock unit,")


$ M_i=m, quad D_i^2=1-(2m)/R_i, quad f_i^2=b^2 (1-(2m)/R_i) $


#("These equations give squared rates exactly on any rational exterior grid. Inserting or removing intermediate spheres preserves the mass and the clock ratio at retained spheres. A positive ratio follows by an integer square-root enclosure of the squared ratio; grid denominator ⌈1/ε⌉ suffices for absolute width ε. Solving the chain takes one pass. The construction takes a mass, radii and a clock normalization as inputs. It assumes the reduced action and requires no fitted shell-by-shell rates or setting clocks at a distance to a common reading.")


#("")#strong[#("Example.")]#(" With m = 1 the physical radii 25/8, 81/16 and 289/32 are the spheres that have isotropic radii 2, 4 and 8. The solved mass lengths are 1, 1 and 1. At b = 1 the clock rates are 3/5, 7/9 and 15/17. A signal emitted at the first and received at the second has frequency ratio 27/35. The program checks the variational equations, all three rates against the independent isotropic expression, refinement, changes of clock unit, and an irrational ratio near the exterior limit. These are exact or enclosed mathematical results for specified inputs. ")#local("sourcefiles")[#("Run the shell calculation")]


#("")#strong[#("A measurable consistency condition.")]#(" Let Fᵢ be the squared frequency of identical clocks at three radii as received at one stationary reference, in common units. F is affine in 1/R. Eliminating both the mass and rate normalization gives")


$ (F_2-F_1)(R_1^(-1)-R_3^(-1)) = (F_3-F_1)(R_1^(-1)-R_2^(-1)) $


#("A test would require independently determined circumferences, common-reference frequency ratios, and a bound on rotation, motion and other departures from the ideal exterior. This relation is shared with Schwarzschild. An observational test of it has not been performed in this calculation. With conventional null propagation and freely falling test bodies in the recovered static metric, the spherical predictions also coincide with Schwarzschild. In particular, the previously quoted S2 orbital difference belongs to the original single-factor model. ")#local("sec-df6c52d61c2f55")[#("Orbit calculation and 2020 measurement")]


#heading(level:2)[#("Debugging the zero-area input")] <sec-3ae992bda810ca>


#("The original squared interval from a tip A to either outer vertex was b = 2. The squared interval between the two outer vertices was L² = 8. Take the two displacement vectors from one outer vertex toward A and the other outer vertex. Their squared lengths are b and L² and their inner product is L²/2. Their Gram determinant is L²(b−L²/4). Its absolute value equals four times the squared proper area. Thus all 12 tip triangles, two tips times six outer pairs, have exactly zero proper area, independently of the mass, root solver or numerical precision.")


#("Distinct vertices can span such a triangle in Lorentzian geometry. For example in flat coordinates (ct, x, y, z), put the outer vertices at (0, −1, −1, 0) and (0, 1, 1, 0), and the tip at (1, 0, 0, 1). All three vertex pairs are spacelike. Yet the displacement from the midpoint of the outer edge to the tip is lightlike and orthogonal to that edge. This is a legitimate null triangle, outside the chosen domain of the field law. The rest of the enclosing four-simplex can retain nonzero volume.")


#("For the corrected calculation keep L² = 8 and the same source, and choose b = 5/2. Each affected triangle now has Gram determinant 4 and proper area 1. These are mathematical boundary data, with no experimental readings changed. The solver also excludes b = L²/3, which would make a tip tetrahedron null, and b = 0, which gives null tip edges.")


#("The independent audit generates every face from the cell vertex sets and its Gram matrix from the pairwise intervals. It checks 53 unique edges, triangles, tetrahedra and four-simplices before splitting and 82 after splitting. The original geometry shows exactly the 12 null faces over the entire interval −4.35 ≤ q ≤ −4 covering the earlier examples. For b = 5/2 every checked face is non-null and every four-cell has Lorentzian signature throughout each corrected root bracket, for vacuum and for both positive-mass solutions. The audit certifies the whole bracket by bounding each determinant, a polynomial of degree at most two in q, at both endpoints and any interior extremum. Its subdivision test concerns the validity of the inherited geometry. The field equation on that geometry is a separate check below. ")#local("sourcefiles")[#("Run the exact face audit")]


#heading(level:2)[#("What happens when an edge of the four-dimensional solution is split?")] <sec-bea4ae7f17bc53>


#("The finite radial action does not establish that the general Hajduch edge equation reduces to it. We can test that equation itself on the four-cell example at zero cosmological constant. Bisect its timelike source edge AB at P and split each incident simplex in two, giving eight cells with the same exterior boundary. First inherit all lengths from the original flat simplices. The particle travels along AP and PB. In the unaltered geometry it accumulates exactly the same total count. P and each of the four surrounding vertices X now define an additional interior edge PX on which the field equation must hold. ")#local("sec-48bac448630eb5")[#("Coarse geometry and matter law")]


#("Write q = AB² < 0 for its signed squared interval, a = AP² = PB² = q/4, b = AX² = BX², and x = PX² = b−q/4. The only triangles incident on PX that inherit curvature are APX and PBX. Each inherits the original deficit δ and response K. All other incident triangles lie in locally flat regions of the original geometry. The particle action depends on AP² and PB², so its partial derivative with respect to PX² at fixed other edge lengths is zero.")


#("For either curved triangle its proper area at independently varied x is one half of the square root of [(a+x−b)/2]²−ax. At the inherited orthogonal midpoint, a+x−b = 0. Each area's derivative with respect to x is √(−a)/(4√x). The new edge residual, including both triangles, is therefore")


$ E_("PX") = sqrt(-q)/(4 sqrt(x)) K = (pi mu sqrt(-q))/(b-q/2) $


#("The last equality uses the solved coarse mass equation with μ = Gm_particle/c². Thus every positive source on the regular worked branch gives a strictly positive residual, where the new equation requires zero. At μ = 0.05, b = 5/2 and outer squared side 8, the inherited Hajduch residual lies between 0.06575044 and 0.06575045. The flat vacuum midpoint passes exactly. The proof applies to the Regge reference on its own sourced solution as well. The number is a dimensionless equation residual on a mathematical example.")


#("This rules out obtaining a refined solution simply by subdividing the old geometry while leaving its event intervals unchanged. It does not decide whether a newly solved eight-cell geometry exists or whether its clock count converges under repeated refinements. Those require solving the additional edge balances while holding the external mass and boundary data fixed. ")#local("sourcefiles")[#("Exact residual and bounds")]


#heading(level:2)[#("What the remaining criticisms require")] <sec-11ce266ed60bcb>


#("The finite static action establishes an exterior correspondence to GR. The interval variables and their coupling to physical processes still need a derivation from the five proposed components in changing, nonspherical fields. The squared-clock relation above already illustrates an obstacle to measuring a separate computational capacity. If every co-located clock rate has the same multiplicative factor, it cancels from every local frequency ratio. A distant stationary frequency measurement determines a relative total factor. To distinguish two unknown factors in that product requires a second observable that responds to them differently, or an independent determination of one. ")#local("sec-099962023c87cc")[#("Clock comparisons and required evidence")]


#("In a freely coasting laboratory the equal-wire protocol gives equal stored readings in every inertial frame under the stated symmetric launch conditions. Delayed communication does not remove that degeneracy. A preferred-rest hypothesis needs a directional amplitude and a frame fixed before examining data. The archived clock comparison already limits one such amplitude. Likewise, the known pulsar decay result borrows the GR radiation strength. To give the four-dimensional candidate its own prediction requires a consistent matter coupling and emitted energy flux, then an arrival-time comparison using masses fitted consistently in the candidate theory. ")#local("sec-0aa7a1c4030954")[#("Directional data fit")]#(" · ")#local("sec-5627da14953c7a")[#("Pulsar assumptions and observed decay")]


#("Finiteness alone cannot force a bounce. A finite state rule can contract down to a smallest volume and then stay there at every subsequent local update. Another rule with the same smallest volume can reverse the contraction. To choose between them needs a physical evolution law at the limiting density. The existing closed-universe example postulates such a reversal. Deriving its density and a measurable consequence from the same dynamics as local clocks remains open. ")#local("sec-5caad3594d642d")[#("Bounce law and assumptions")]


#pagebreak(weak:true)
#heading(level:1)[#("A universe measured by what changes")] <sec-71d7e6f14e4d95>


#heading(level:2)[#("The idea in the author's voice")] <sec-21a30b060efc19>


#("I propose that physical change is fundamental. A clock is one example of it. Put an atom and a clock beside each other. The atom completes a transition while the clock completes a certain number of cycles. What we can observe is a relationship between two processes. I call that relationship a ")#strong[#("rate")]#(". What we usually call time is how we keep track of such changes. My proposal takes the further step that the universe needs no independent time dimension and no master clock.")


#("I describe reality in ")#strong[#("five dimensions")]#(". Three describe where things are and how they move relative to one another. The fourth is ")#strong[#("computational")]#(": the capacity of a physical system to undergo distinguishable internal changes. An atom changing state is an example of computation in this sense. The fifth is ")#strong[#("gravitational potential")]#(": the gravitational conditions that affect how one system's processes compare with another's. Each system keeps its own record. When systems interact, they can compare the records they have made.")


#("I also propose that cosmic expansion inevitably gives way to gravitational contraction. Matter can concentrate only so far. At a critical concentration the shrinking region begins to expand. Applied to the universe as a whole, the Big Bang is the expanding side of a previous contraction. The change that reverses is the change in volume. A local clock can count forward throughout.")


#heading(level:2)[#("What a local clock tells us")] <sec-eb2a10ff5d8420>


#("A clock carries a count along its own path. Release a clock beside me and let it record its reading when it breaks a wire. Subtracting its reading at release tells me how much that clock changed on the way. I can read the result later. Another clock can reach the same place with a different accumulated count because it followed a different path. To assign a common “now” to distant places we must choose how to compare them. My proposal is that physical laws can be written entirely in terms of local changes and the events that connect them. Relativity already gives local elapsed readings and makes distant simultaneity frame dependent. ")#external("https://www.fourmilab.ch/etexts/einstein/specrel/www/")[#("Einstein, §§1–2")]


#("The free-fall calculation predicts just such a count between release and detection. Clocks flown around Earth and compared with the observatory reference after return also accumulated different readings on different journeys, in agreement with relativity. A stronger claim, that opposite wire launches could identify one state of absolute rest, needs an additional law giving a measurable dependence on the motion of the whole apparatus. ")#local("sec-d2a98d16ccad69")[#("Local free-fall calculation")]#(" · ")#external("https://download.itp3.uni-stuttgart.de/rt2324/Hafele_Keating-Experiment.pdf")[#("Hafele and Keating's observations")]#(" · ")#local("sec-94e3652a643d68")[#("Wire protocol and rest-frame criterion")]


#heading(level:2)[#("A mathematical example")] <sec-5caad3594d642d>


#("")#strong[#("Operational meaning of 5D.")]#(" Attach to each material system three spatial displacement components in a stated local frame, a count of distinguishable internal transitions, and a gravitational-potential component defined relative to a stated physical reference. For two processes present together, a finite rate measurement is the ratio of their counts between the same two local events. A distant comparison can use the number of received wave cycles per local clock cycle, with emitter motion and signal propagation modelled. No agreement about what is happening “right now” at a remote location is required.")


#("Gravitational potential has an important qualification. In a stationary field, clocks held at two locations can measure a potential difference by exchanging light. A freely falling point observer cannot read an absolute gravitational potential from a single clock. The established budget reproduces these comparisons once the reference and geometry are given. Making all five components independent physical dimensions would require further equations specifying how the computational and gravitational components affect each other. ")#local("sourcefiles")[#("Project clock and gravity baseline, §§2–5")]


#("")#strong[#("A collapse law using one local reference process.")]#(" Consider an idealized homogeneous, isotropic, positively curved universe filled with pressureless matter. Let C be the accumulated phase of a stable reference process carried with the matter, measured in cycles. Let a be the spatial curvature radius inferred from local spatial geometry, and let ℓ be the distance that light travels locally per cycle of that reference process. In this example ℓ is constant. Homogeneity lets a single local history represent the model without synchronizing distant clocks.")


#("Choose two positive lengths b < B. B is the maximum radius set by ordinary gravitational attraction in this closed dust model. The new length b corresponds to a maximum rest-frame matter density ρc. Since the same matter occupies volume proportional to a³, ρ/ρc = (b/a)³. One candidate law, with primes denoting change per local reference cycle, is")


#formula[#("(a′)² = F(a) = ℓ² (B/a − 1) [1 − (b/a)³]")#linebreak()#("a″ = (dF/da)/2")]


#("The first factor recovers the closed dust Friedmann law at low density when the reference process tracks comoving proper duration. The second factor and the continuation of the acceleration law through the turning points are modelling choices. No clock measurement in this project fixes b. This example uses neither a cosmological constant nor a dark-energy component.")


#list(spacing: 5pt,[#("")#strong[#("At maximum expansion")]#(", a = B. The change in radius is zero and a″ = −ℓ²[1 − (b/B)³]/(2B) < 0. The next change is contraction.")],[#("")#strong[#("At maximum concentration")]#(", a = b. The change in radius is zero and a″ = 3ℓ²(B/b − 1)/(2b) > 0. The next change is expansion.")],[#("")#strong[#("Between them")]#(", F(a) is positive. Both endpoints are simple zeros, so each is reached after a finite number of reference cycles in the continuous-phase description: the cycle integral near either endpoint behaves as the integral of 1/√distance. The acceleration law fixes the direction there and prevents an indefinitely stalled solution.")])


#("Thus an expanding solution must recollapse and a contracting solution must bounce ")#strong[#("under these assumptions")]#(". An internal observer could recognize the reversal from a sequence of local matter-density readings: rising, reaching a maximum, then falling. The same reference process orders all three observations.")


#("")#strong[#("What finite arithmetic can check.")]#(" Choose units with ℓ = b = 1 and B = 4. The model gives (a′)² = 7/8 at a = 2, a″ = 9/2 at the bounce, and a″ = −63/512 at turnaround. For an observer who starts a reference counter at the bounce and reads its accumulated phase at maximum expansion, the predicted reading lies between ")#strong[#("6.3296 and 6.3388 cycles")]#(" (rounded outwards). Those numbers apply only to these illustrative parameters. The finite numerical bound encloses the model's prediction for this observation. It supplies no empirical value for a physical limiting density. ")#local("sourcefiles")[#("Exact-rational calculation")]


#("To reproduce the enclosure, run ")#filetext("python3 local_bounce_cycles.py")#(". For 0 ≤ s ≤ 1 set D = s² + (1−s)² and a = b + (B−b)s²/D. Along the expanding solution the reference phase increases by 2a² ds / [ℓD√(a²+ab+b²)]. This expression is regular at both ends. The code bounds the increasing factor a²/√(a²+ab+b²) at cell endpoints using integer square roots, and bounds D separately on each side of its minimum at s = 1/2. Doubling the number of cells shrinks the enclosure to any positive rational tolerance: both factors have bounded derivatives on this interval, D ≥ 1/2, and the outward rounding per integrand value falls as the inverse square of the cell count. The example needs 2,048 cells for a width below one hundredth of a cycle. The continuum law is the reference model for this finite calculation. A physical theory built entirely from finite local events remains a further step.")


#heading(level:2)[#("Where evidence enters")] <sec-4ea9b13d46dae2>


#("Relational descriptions and bounces have mathematical precedents. Ashtekar and colleagues used a scalar field as an internal clock in a closed quantum cosmology and found both recollapse and a bounce for the states they studied. Their equations differ from the illustrative law above. The open problem specific to this proposal is to derive the high-density reversal from the ")#strong[#("computational and gravitational components")]#(" while preserving measured clock ratios. Ordinary clock redshift alone supplies no such derivation. ")#external("https://arxiv.org/abs/gr-qc/0612104")[#("Closed loop quantum cosmology")]


#("A viable model of our universe would also have to reproduce the observed era of accelerated expansion and the hot matter and radiation after a bounce. The closed dust example omits those ingredients. For an observational comparison, the cosmic microwave background provides a concrete test: some published bounce models can reduce unusual patterns on the largest angular scales, but those same parameter choices predict correlations among three sky fluctuations that Planck data disfavor. A calculation of the fluctuation spectrum through the proposed bounce would make this comparison possible for the five-dimensional model. ")#external("https://arxiv.org/abs/2212.05977")[#("Planck test of three bounce models")]


#heading(level:2)[#("Research handoff")] <sec-621c532ea71991>


#("")#strong[#("Hajduch")]#(" is the author's name for the finite Einstein programme. Its general candidate assigns a directional response to transport around each finite loop and balances the resulting curvature against matter at each edge. The specification includes a sourced nonlinear solve, a correction needed for an exact Schwarzschild exterior, and an actual binary timing measurement with the radiation assumptions made explicit. ")#local("sec-30b6d815d014c4")[#("Hajduch field equation and evidence")]


#("Recorded 28 November 2026.")


#("The ")#local("sec-a34da4111422db")[#("finite gravity candidate")]#(" develops the first local field rules independently of the continuum field equations. It gives exact clock and echo predictions and a finite propagation test. Its spatial network, source motion and nonlinear clock response still have to be explained by the physical model.")


#list(spacing: 5pt,[#("")#strong[#("Author's position.")]#(" Use “five-dimensional” when presenting the proposal: three spatial dimensions, one computational dimension (formerly “processing”), and one gravitational-potential dimension (also called “attractional potential”). Process speed means how much one physical system changes per change of a specified local reference. Distant systems may exchange records later. The proposal requires no synchronized distant clocks and treats time as having no independent existence.")],[#("")#strong[#("Event-to-event dynamics.")]#(" Specify a release, crossing, reflection or closest approach, and predict a spatial record or the cycles of a named process between two such events. A numerical step denotes a subdivision of a spatial path. The first free-fall rule uses two stationary conservation postulates. It predicts both a radial drop count and an S2-like orbital advance, with a signed difference from Schwarzschild GR well below the 2020 observational uncertainty. Coupled changes of the matter and field remain open. ")#local("sec-d2a98d16ccad69")[#("Free fall from one event to the next")]],[#("")#strong[#("What the bounce example establishes.")]#(" In the chosen closed, homogeneous dust model, the signs of the acceleration at the two turning points force recollapse at maximum radius and expansion at maximum density. The density factor and its continuation through the turning points were supplied as model assumptions. The finite enclosure of 6.3296 to 6.3388 cycles is a prediction for one dimensionless example. ")#local("sec-5caad3594d642d")[#("Calculation and assumptions")]],[#("")#strong[#("What the data establish.")]#(" The published clock comparisons support the relativistic clock factor. The NPL/PTB fit found no resolved extra signal along the chosen cosmic-microwave-background direction. The opposing-clock proposal, a preferred frame and a universal positive floor on clock rate each have their own predictions. None was needed to obtain the illustrative bounce. The user's empirical approach is to test predictions against existing observations and their uncertainties. ")#local("sec-099962023c87cc")[#("Clock and particle evidence")]],[#("")#strong[#("Immediate priority.")]#(" Reconstruct observed relativity effects with finite mathematics. Set the observable, physical domain, observing span and numerical error budget before evaluating agreement. Start with clock ratios, light travel and orbital precession. For each, record the finite GR reference, how it compares with the data and which 5D local rule recovers it with parameters fixed. Tracking deflection and delay on nonradial paths, rotating sources, binary orbital decay and gravitational-wave signals extend the coverage. A common finite law for how matter moves and sources gravity is the next step toward a reconstruction of Einstein's field dynamics. ")#local("sec-df6c52d61c2f55")[#("Finite orbit benchmark and published comparison")]#(" · ")#local("sourcefiles")[#("Relative Infinity criterion, §4")]],[#("")#strong[#("Cosmology objective.")]#(" Derive a relation between computational capacity, gravitational potential and locally measured concentration that fixes the reversal law or predicts the critical density. Then identify a measurable consequence, such as a particular pattern of primordial fluctuations, and compare it with existing data. The mathematical task includes recovering the observed expansion history. The physical values of the critical density and cycle duration remain open.")],[#("")#strong[#("Stationary rotation.")]#(" The finite mass-current extension predicts the measured Gravity Probe B drift to its precision using in-flight orbit and geodetic inputs. Its weak-field rule shares the leading GR prediction. A disturbance produced by changing mass currents and exchange of angular momentum with the source still need finite local dynamics. ")#local("sec-7129c745f73c24")[#("Gyroscope result and assumptions")]])


#illustration("../../foundations/five_dimensional_model/five_dimensional_process_model.png",[Original project illustration of the stationary clock rule. The common clock-and-ruler factor shown here belongs to the earlier model. The repaired spherical law and the difference-only clock hypothesis are developed separately in this collection.]) <original-figure>

#pagebreak(weak:true)
#heading(level:1)[#("Evidence for the five-component budget under relativity")] <sec-099962023c87cc>


#("Working research note, 28 November 2026. The proposed budget reproduces the observed size and direction of clock shifts from motion and gravitational potential in the comparisons below. Its clock equation gives the same prediction as relativity at every point tested. The question left open is whether a physical computational capacity exists that can be measured independently of a clock reading.")


#heading(level:2)[#("What the proposal predicts")] <sec-2368b26020acc8>


#("In the project's notation, the three spatial components contribute through the local squared speed, the gravitational component through the lapse α, and the available computational capacity through the clock factor f. For a massive system in the stated observer frame,")


#formula[#("f = dτ/dt = α sqrt(1 − (v_x² + v_y² + v_z²)/c²).")]


#("Here τ is the system's proper time, t is the reference coordinate time, and the velocity components are measured in the local orthonormal frame normal to the chosen time slices. The proposed five nonnegative allocations apply where the dimensionless gravitational term g = 1 − α² is nonnegative. The measurable clock comparison uses a ratio of rates or elapsed times, with signal propagation accounted for. The interpretation of f as available capacity adds no adjustable parameter to these comparisons. ")#local("sourcefiles")[#("Working baseline, §§2–5")]


#heading(level:2)[#("Checks against published measurements")] <sec-a011a155b178ba>


#table(columns:(.91fr,1.17fr,1.24fr), table.header(colhead[#("Physical question")],colhead[#("Prediction")],colhead[#("Measurement and assessment")]),cell[#("How fast does a moving ion clock run?")],cell[#("For lithium ions at 0.338c in the laboratory frame, f ≈ 0.941146. In the experiment's two-beam frequency comparison the predicted residual ε is zero.")],cell[#("Four published frequencies give ε = +1.47 × 10⁻⁹, or 0.64 of the reported standard uncertainty from zero. ")#external("https://arxiv.org/pdf/1409.7951")[#("Botermann et al., Table I and Eq. 4")]],cell[#("Does a clock gain time when raised?")],cell[#("For two Earth-fixed laboratory clocks, raising one by 0.33 m changes their fractional frequency ratio by +3.60 × 10⁻¹⁷ in the local weak field.")],cell[#("The measured change was (+4.1 ± 1.6) × 10⁻¹⁷. The difference is 0.31 of the quoted statistical uncertainty. ")#external("https://tsapps.nist.gov/publication/get_pdf.cfm?lang=en&pub_id=905055")[#("Chou et al., Fig. 3")]],cell[#("Do gravity and motion together give the redshift of the star S2 near closest approach to the Galactic centre?")],cell[#("At first post-Newtonian order, the gravitational and transverse Doppler terms contribute about 200 km/s in redshift-equivalent velocity near pericentre. Their predicted combined amplitude is 1 in the collaboration's normalization.")],cell[#("The orbit and spectroscopy fit gave 0.90 ± 0.09 (statistical) ± 0.15 (systematic). This is a joint check on the two terms, after modelling the line-of-sight velocity and light travel time. ")#external("https://arxiv.org/abs/1807.09409")[#("GRAVITY Collaboration, 2018")]],cell[#("Does gravitational potential affect two internal processes differently?")],cell[#("For hydrogen and cesium clocks subject to the same change in external potential, the universal clock factor cancels in their frequency ratio. The predicted differential response coefficient β is zero.")],cell[#("The fitted coefficient was (2.24 ± 2.48) × 10⁻⁷, consistent with zero. This constrains any proposed difference between these two hyperfine transitions. ")#external("https://tf.nist.gov/general/pdf/2916.pdf")[#("Ashby, Parker and Patla, Eqs. 2–3")]])


#heading(level:3)[#("Reproducing the laboratory comparisons")] <sec-df11629a2e0e20>


#("The lithium experiment measured parallel and antiparallel laser frequencies for resonance with the same moving ion population. Their product cancels the first-order longitudinal Doppler dependence. With both rest-frame transition frequencies included, the observable is ε = √(νₐνₚ / (ν₁ν₂)) − 1. The uncertainty of 2.3 × 10⁻⁹ comes from the experiment. The following exact-rational checks reproduce the central result from Table I and the raised-clock prediction from the reported height change and local acceleration. The arithmetic bounds enclose calculations on the quoted inputs. Experimental uncertainties are reported separately above.")


#block(width:100%, fill:wash, inset:8pt, text(font:"DejaVu Sans Mono",size:7.9pt)[#("from fractions import Fraction as F")#linebreak()#("")#linebreak()#("# Four measured frequencies in MHz. Bound the square root by squaring endpoints.")#linebreak()#("antiparallel, parallel = F(\"384225534.98\"), F(\"777210326.98\")")#linebreak()#("rest_1, rest_2 = F(\"546455143.0\"), F(\"546474960.7\")")#linebreak()#("ratio_squared = antiparallel * parallel / (rest_1 * rest_2)")#linebreak()#("assert (1 + F(\"1.474e-9\"))**2 < ratio_squared < (1 + F(\"1.475e-9\"))**2")#linebreak()#("")#linebreak()#("# Weak-field change in clock rate from raising one clock in the same laboratory.")#linebreak()#("c = 299_792_458  # m/s")#linebreak()#("fractional_shift = F(\"9.80\") * F(\"0.33\") / c**2")#linebreak()#("assert F(\"3.598e-17\") < fractional_shift < F(\"3.599e-17\")")])


#("These comparisons use published frequency determinations and fitted results. The original spectra, clock time series and stellar orbit would be needed for independent fits.")


#heading(level:2)[#("Proposed clock launches with equal wires")] <sec-316345c968c76b>


#("Start identical clocks together at one event in a freely coasting laboratory in flat spacetime. Launch them in opposite directions at equal speeds u relative to the launcher. Each clock stores its own elapsed time when it cuts a wire at a mark a distance L from the origin, measured with the apparatus at rest. The observable is the difference D between the two stored readings. They can be collected at any later time. Comparing them requires neither synchronized remote clocks nor a correction for the return signal's travel time.")


#("")#strong[#("Special-relativity prediction.")]#(" For ideal matched launches with constant speed after departure, each cut occurs at laboratory time T = L/u, and each traveling clock records τ = T√(1 − u²/c²). The centre clock reads T at the event simultaneous with the cuts in the launcher frame. Its reading when the messages arrive is a later event. A break is a physical event on which observers agree. Observers in relative motion can assign different times to the two distant breaks. ")#external("https://sites.pitt.edu/~jdnorton/teaching/Einstein_graduate/pdfs/Einstein_STR_1905_English_reset.pdf")[#("Einstein, 1905, §§1–4")]


#("For example, set L = 3 light-seconds and u = 0.6c. In the launcher frame each clock travels for 5 seconds and records 4 seconds. Now let the whole apparatus coast past Earth at 0.6c along the launch axis. In Earth's inertial frame the backward clock comes to rest and reaches its cut after 4 seconds. The forward clock reaches its cut after 8.5 Earth seconds at a distance of 7.5 light-seconds from the launch event. Its proper time is √(8.5² − 7.5²) = 4 seconds. Even an apparatus known to be moving relative to Earth gives D = 0.")


#("")#strong[#("If the wire is a tether.")]#(" A clock pulling a wire taut and snapping it has a different trigger from a clock crossing a fixed mark. Specify where it breaks and where the reading is latched. A detector at the clock can latch the local break immediately. A break at the anchor takes time to reach an onboard detector. Stretch, breaking tension and any deceleration affect the recorded duration. With mirror-symmetric tethers and launch histories, relativity still predicts equal readings by symmetry, even when the constant-speed formula no longer applies.")


#("")#strong[#("What would count as evidence.")]#(" A null D measures symmetry at the achieved precision. The present five-component baseline predicts it for every inertial launcher velocity. To infer a preferred rest frame, an extension must predict how D (or another specified observable) varies with launcher velocity and orientation relative to that frame, including how clocks, launchers and wires respond. For a proposed directional effect, swap clocks and tethers between arms and repeat at different orientations and laboratory velocities. A candidate signal must follow the predicted pattern above uncertainties from launch speed, cut position, detector delay, rotation and gravitational differences. A null result can then exclude the predicted range of effects. This is a thought experiment until readings and uncertainties exist.")


#heading(level:3)[#("Could equal wire readings identify rest?")] <sec-94e3652a643d68>


#("At the common launch each clock stores its own phase, and at its local wire break it stores another. Let ΔC₊ and ΔC₋ be those two differences, in cycles of identical calibrated processes. Changing either clock's zero by any constant cancels in its own difference. The elapsed counts and their difference can therefore be compared from the stored records even when the two breaks are assigned different spatial synchronization conventions. Opposite arms of the same coasting apparatus are related by a reflection in its rest frame. Under Lorentz-invariant clock and material laws, identical mirrored launch and trigger histories give equal counts at every common boost. The finite free-fall model's velocity relative to a stationary gravitating source supplies a physical reference only where that source is present.")


#("For an operational rest-frame criterion, consider three orthogonal pairs of arms of proper length L. Use ℓ₀, the local light distance per reference cycle, to express each signed difference as Dᵢ = (ΔCᵢ₊ − ΔCᵢ₋)ℓ₀/L. An illustrative extra law at fixed launch speed would give Dᵢ = κ ")#strong[#("V")]#("·")#strong[#("n")]#("ᵢ/c, where ")#strong[#("n")]#("ᵢ is the arm direction and ")#strong[#("V")]#(" is the apparatus velocity relative to a proposed frame. This ansatz specifies the response of the complete apparatus; its coefficient and domain would need a physical derivation. If κ is independently known and nonzero, three readings determine the three velocity components under this law. With residuals consistent with zero and simultaneous bounds |Dᵢ| ≤ d for all three components, the inferred speed is bounded by √3 cd/|κ| within the domain of the law. An unconstrained κ allows arbitrarily weak response. A single null can also occur when the arm is perpendicular to the motion. The present model supplies no such nonzero coupling. ")#external("https://arxiv.org/abs/1703.04426")[#("Optical-clock search for one specific directional law")]


#heading(level:2)[#("Existing tests of a preferred direction for clock rates")] <sec-a379d46fe6c0df>


#("The wire proposal has two experimental counterparts. Transported clocks measure the elapsed time on different paths. Directional clock comparisons search for a repeatable change as a clock's velocity turns relative to the sky. To distinguish a preferred-frame extension from the five-component baseline, the extension must predict a residual after the ordinary motion, gravity and signal-transfer terms have been applied.")


#table(columns:(.91fr,1.17fr,1.24fr), table.header(colhead[#("Experiment")],colhead[#("Observable and published result")],colhead[#("Relevance to the wire proposal")]),cell[#("Hafele and Keating, flights in 1971")],cell[#("Four cesium clocks compared with the US Naval Observatory timescale on return. Eastward they lost 59 ± 10 ns (prediction −40 ± 23 ns). Westward they gained 273 ± 7 ns (prediction +275 ± 21 ns).")],cell[#("This uses the stored elapsed times the wire protocol calls for. Earth's rotation gives eastbound and westbound clocks different speeds in the Earth-centred nonrotating frame. Flight altitudes and durations also enter. The ground clock need not record the most time. ")#external("https://download.itp3.uni-stuttgart.de/rt2324/Hafele_Keating-Experiment.pdf")[#("Hafele and Keating, Table 1")]],cell[#("Turner and Hill, 1964")],cell[#("Nuclear resonance between a source on a centrifuge rim and an absorber near the centre. The team looked for a shift as the velocity direction changed relative to the stars. The fitted equatorial component of coupling times laboratory velocity was 2.2 ± 8.4 m/s.")],cell[#("A direct search for a clock-rate term that changes sign on velocity reversal. The reported quantity is a product, so extracting a preferred-frame speed would require an independent coupling strength. The rotor measures a resonance shift rather than a stored elapsed time. ")#external("https://doi.org/10.1103/PhysRev.134.B252")[#("Turner and Hill")]],cell[#("Delva et al., 2017")],cell[#("Four strontium clocks at European laboratories were compared over optical fibres. As Earth turned, a preferred velocity relative to the cosmic microwave background would give a sidereal modulation in their test model. The temperature-corrected Paris–Braunschweig fit gave α = (−0.38 ± 1.06) × 10⁻⁸, consistent with the relativity value of zero.")],cell[#("A numerical test for an extension that predicts this directional dependence. The authors found a daily signal before modelling the Paris clock-room temperature. Local clock comparisons helped identify the environmental contribution. ")#external("https://arxiv.org/pdf/1703.04426")[#("Delva et al., Eqs. 6 and 9–11")]])


#heading(level:3)[#("Applying the optical clock result to a proposed effect")] <sec-3186082f0c6f9b>


#("Delva et al. used a dimensionless violation coefficient α (unrelated to the gravitational lapse in the baseline). The time-varying fractional frequency residual for a pair of sites is proportional to 2α ")#strong[#("w")]#(" · (")#strong[#("v")]#("₁ − ")#strong[#("v")]#("₂)/c². Here ")#strong[#("w")]#(" is Earth's velocity relative to the chosen cosmic microwave background frame, and the site velocities are measured in nonrotating geocentric coordinates. Their fitted Paris–Braunschweig signal has amplitude 3.54 × 10⁻¹⁰ for α = 1. Multiplying by the published uncertainty gives a one-standard-uncertainty sensitivity of about 3.75 × 10⁻¹⁸ in fractional frequency for that particular signal. A model with the same waveform can be compared directly with the fitted coefficient. A different preferred direction, clock response or time dependence requires its own prediction and fit. ")#external("https://arxiv.org/pdf/1703.04426")[#("Delva et al., Table I and Eqs. 10–11")]


#("For example, assume the ")#emph[#("only")]#(" extra effect in the ideal wire experiment is this same clock-rate term, that the two arms coast at velocities +")#strong[#("u")]#(" and −")#strong[#("u")]#(" in the launcher frame, and that both trigger times stay fixed at T in that frame. To leading order at low speeds the directional difference in stored times then has magnitude |D|/T = 4|α ")#strong[#("w")]#(" · ")#strong[#("u")]#("|/c². Here ")#strong[#("w")]#(" is the launcher's velocity relative to the chosen frame. This is one conditional translation between observables. The project baseline supplies α = 0. A proposed nonzero value, or a predicted change in the wires themselves, requires a physical law from the extension.")


#heading(level:3)[#("Public measurements for an independent comparison")] <sec-b86e1e4be1afa4>


#("Pizzocaro et al. released European fibre-network clock ratios from a separate 2023 campaign, with one-second time tags, validity flags and metadata per clock pair. The same ytterbium-ion transition at NPL and PTB provides a comparison across two sites while holding the transition type fixed. A prospective test would specify the preferred direction, predicted phase and amplitude for that pair before examining residuals. Use the documented flags and clock corrections, account for tides and correlated noise, and test whether a solar-day environmental signal can be distinguished from the predicted sidereal variation over the actual observing windows. The authors identify inconsistencies in parts of the archive. The archive is a source for a new fit, and the numerical results above come from the published experiments. ")#external("https://zenodo.org/records/16539534")[#("Public clock-ratio data")]#(" · ")#external("https://arxiv.org/abs/2604.27963")[#("Pizzocaro et al., campaign analysis")]


#heading(level:2)[#("Independent fit to the NPL and PTB ytterbium clocks")] <sec-0aa7a1c4030954>


#("")#strong[#("Result.")]#(" The 2023 observations are consistent with zero directional change in the rate of this atomic transition. For the specific cosmic-microwave-background (CMB) template defined below, the primary fit gives α = −4.16 × 10⁻⁸ with a day-jackknife standard error of 29.94 × 10⁻⁸. The approximate 95% interval is ")#strong[#("−6.80 × 10⁻⁷ to +5.96 × 10⁻⁷")]#(". It is conditional on the preferred direction, rate law, noise model and environmental controls. The five-component baseline and ordinary relativity both predict α = 0. The project does not yet derive a nonzero value for this extension.")


#("")#strong[#("Observations.")]#(" The source is the Pizzocaro et al. clock-comparison archive, released under CC BY 4.0. The downloaded ZIP matches the authors' MD5 checksum ")#filetext("d72833aa30a5f43f500ca111329bf412")#(". The selected folder is ")#filetext("NPL_YbE3-PTB_Yb_CombKnoten")#(". It compares the same ytterbium-ion E3 transition at Teddington, UK, and Braunschweig, Germany. Of 403,014 rows, 374,671 carry a valid flag. They provide 104.08 hours of measurements on 16 UTC dates between 10 and 31 March. Each valid second has equal weight. Adding the archive's static redshift correction of −1.18692 × 10⁻¹⁵ gives a mean NPL/PTB fractional difference of −7.088 × 10⁻¹⁸, reproducing the published −7.1 × 10⁻¹⁸ after rounding. The paper's uncertainty on this mean describes a different measurement from the uncertainty on the directional slope. ")#external("https://zenodo.org/records/16539534")[#("Original data and licence")]#(" · ")#external("https://arxiv.org/abs/2604.27963")[#("Campaign paper, Table II")]#(" · ")#external("https://github.com/INRIM/optical-link-data-format")[#("Comparator format and sign convention")]


#("")#strong[#("Prediction and controls.")]#(" Before examining the readings we chose the clock pair, the CMB direction and the primary model with daily offsets and a 24-hour environmental term. The measured variable is the fractional frequency of NPL relative to PTB. The directional predictor is q(t) = 2 ")#strong[#("w")]#("(t) · [")#strong[#("v")]#("NPL(t) − ")#strong[#("v")]#("PTB(t)]/c², with a fitted coefficient α. For a positive α in this convention the numerator clock gains relative frequency when its velocity projects more strongly along ")#strong[#("w")]#(". The CMB velocity used for the solar system barycentre is 369 km/s toward right ascension 11 h 11 min 36 s, declination −6°54′. We add Earth's orbital velocity and calculate the two site velocities in geocentric celestial coordinates. The time series uses Astropy's built-in ephemerides, approximate laboratory coordinates, bundled Earth-orientation data and five-minute interpolation. The peak magnitude of q on the observed seconds is 4.45 × 10⁻¹⁰ per unit α. ")#external("https://arxiv.org/pdf/1703.04426")[#("Delva et al., Eqs. 3 and 6")]


#("The regression fits a separate constant on each observing day, the fixed directional waveform, and a sine and cosine with a 24-hour UTC period. This allows an arbitrary phase and amplitude for a repeatable solar-day disturbance. We subtract the leading lunar and solar degree-two body-tide frequency shift using an elastic response factor of 0.69. The correction ranges from −6.5 to +5.4 × 10⁻¹⁸. Site-specific ocean loading and clock-room temperatures were not independently reconstructed. ")#external("https://projects.npl.co.uk/itoc/project-structure/reg/time-variable/")[#("NPL project description of the tidal potential at clocks")]


#table(columns:(.91fr,1.17fr,1.24fr), table.header(colhead[#("Fit to the same valid readings")],colhead[#("α in units of 10⁻⁸")],colhead[#("Approximate 95% interval in the same units")]),cell[#("Daily offsets and directional term only, with the body-tide correction")],cell[#("−3.36")],cell[#("[−8.41, +1.70]")],cell[#("")#strong[#("Primary fit, including solar-day terms")]#("")],cell[#("")#strong[#("−4.16")]#("")],cell[#("")#strong[#("[−67.97, +59.65]")]#("")],cell[#("Primary fit with body-tide correction omitted")],cell[#("−5.66")],cell[#("[−68.00, +56.68]")],cell[#("Primary fit with two-calendar-day uncertainty blocks")],cell[#("−4.16")],cell[#("[−54.96, +46.64]")],cell[#("Separate solar-day waveforms before and after the summer-time change")],cell[#("+42.32")],cell[#("[−30.50, +115.15]")])


#("The intervals use a delete-one-observing-day jackknife (two-day blocks in the indicated row) and a Student-t multiplier with the number of occupied blocks minus one degrees of freedom. This allows serial correlation within a block. Correlations across blocks and unmodelled environmental shifts limit the interpretation of the intervals.")


#("")#strong[#("Why the uncertainty grows.")]#(" A sidereal day is about four minutes shorter than a solar day. During the 20.46-day span of these readings the two phases drift apart by only about 20°. After removing daily offsets, the solar sine and cosine explain 99.39% of the remaining directional predictor's squared variation on the observed timestamps. Only 0.61% is available to distinguish the effects. The tighter interval in the first row depends on assuming away that solar-day variation. The more flexible summer-time check even changes the sign of the estimate. These observations provide no positive evidence for the proposed preferred direction and give a weaker constraint on this waveform than the dedicated 2017 clock experiment.")


#("")#strong[#("Reproduction.")]#(" Run ")#filetext("python3 clock_data_test.py")#(" in this directory. The script verifies the ZIP, applies the flags and metadata, and recomputes all five rows. Tested with Python 3.12, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, astropy-iers-data 0.2026.11.23.0.35.53 and PyYAML 6.0.4. Add ")#filetext("--plot clock_data/clock_direction_fit.png")#(" with Matplotlib installed to regenerate the figure. A synthetic addition of 3 × 10⁻⁸ to α was recovered at the fitted amplitude. A separate direct least-squares calculation using explicit day indicators reproduced the primary coefficient and the 0.61% information fraction. ")#local("sourcefiles")[#("Analysis script")]#(" · ")#external("https://zenodo.org/records/16539534")[#("Verified archive")]#(" · ")#local("fit-figure")[#("Fit comparison figure")]


#illustration("../../clocks/directional_comparison/clock_direction_fit.png",[Coefficient estimates for the NPL/PTB clock comparison under alternative treatments of daily environmental variation. The horizontal bars show the project’s approximate 95% intervals.]) <fit-figure>


#heading(level:3)[#("How large would the clock signal be?")] <sec-eb787b9fb89eab>


#("The ordinary relativistic clock shifts in the five-component baseline are measurable. The predicted ")#emph[#("extra directional signal")]#(" after accounting for those shifts is exactly zero in that baseline. For the CMB extension tested here, the largest absolute fractional frequency change during the valid observations is 4.45 × 10⁻¹⁰ times |α|. The fitted standard error on α corresponds to 1.33 × 10⁻¹⁶ on this signed waveform amplitude. This is the sensitivity to a particular sky pattern after fitting the solar-day terms. It differs from the uncertainty on the mean clock ratio.")


#("Two conditional examples show why the distinction matters. An illustrative |α| = 10⁻⁸ would give a peak shift of 4.45 × 10⁻¹⁸, about thirty times smaller than the standard error here. At the other extreme, suppose a new mechanism adds a fractional slowdown −|")#strong[#("w")]#(" + ")#strong[#("v")]#("|²/(2c²) on top of the standard prediction, with clock comparison and wire triggers unaffected. Taking the difference between the two clocks leaves the directional term −")#strong[#("w")]#(" · (")#strong[#("v")]#("₁ − ")#strong[#("v")]#("₂)/c². That corresponds to α = −1/2 and a peak shift of 2.23 × 10⁻¹⁰, far outside the measured interval. Neither coefficient follows from the project baseline.")


#("In the ideal wire experiment this latter example would give |D| ≈ 2|w_parallel|L/c², with w_parallel the launcher's preferred-frame velocity projected onto an arm and L the one-way arm length. For a 1 km arm aligned with an illustrative 369 km/s velocity, the opposite clocks would differ by about 8.2 ns. This estimate assumes low speeds and unchanged trigger events. Any change to how the extension treats rods, launch speeds or triggers must be included before comparing a predicted wire result with readings.")


#heading(level:2)[#("Reciprocal clocks and a possible minimum rate")] <sec-de805e0e4ae678>


#("Suppose Earth and a coasting ship pass each other with both clocks set to zero. At relative speed √3 c/2, γ = 2. At the event where the ship clock reads one hour, the Earth frame assigns two hours to the Earth clock simultaneous with that event. The ship frame assigns half an hour to the Earth clock simultaneous with the same ship event. These are two different events at Earth. Every observer agrees on the reading at each event. No physical clock reverses, and interchanging frames does not multiply two slowdowns on a single clock. ")#external("https://sites.pitt.edu/~jdnorton/teaching/Einstein_graduate/pdfs/Einstein_STR_1905_English_reset.pdf")[#("Einstein, §§1–4")]


#("The A → B → C example changes when the clocks travel around a large circle and meet again. Consider a stationary clock on a circular track in a flat, inertial laboratory and a traveling ideal clock that passes it twice, one lap apart, at constant speed v in that laboratory. Between these shared events the traveling clock accumulates √(1−v²/c²) times the stationary clock's count, for identical calibrated processes. The traveling clock changes direction throughout the lap. Comparing its successive instantaneous rest frames does not give a single simultaneity convention around the circuit. For three clocks, compute each path's own count between its specified departure and reunion events. The two passing clocks can read the final difference side by side. The storage-ring muon measurement below tests this accumulated slowing using particle decays. ")#external("https://sites.pitt.edu/~jdnorton/teaching/Einstein_graduate/pdfs/Einstein_STR_1905_English_reset.pdf")[#("Einstein, §4")]#(" · ")#external("https://www.nature.com/articles/268301a0")[#("Bailey et al.")]


#("The flat-spacetime clock factor f = 1/γ stays positive at every speed accessible to a massive clock and approaches zero as speed approaches c. A finite resource bound already gives a positive minimum over an experiment's allowed preparations. For fixed rest mass m and a cap E_max on total energy in the specified laboratory frame, f ≥ mc²/E_max in standard relativity. Claiming a positive minimum that persists as the allowed energy increases gives a different empirical question.")


#("")#strong[#("A prediction with a sign.")]#(" To illustrate that question, suppose f = max(1/γ, f_min) in the laboratory under test, with conventional beam kinematics and an unchanged local mean decay lifetime τ₀. The lab lifetime is τ₀/f. Above the threshold γ = 1/f_min, the lab lifetime plateaus at τ₀/f_min. If observers divide the measured lab lifetime by the usual γ, the inferred proper lifetime will fall below the low-speed value. Below threshold this model and special relativity give the same result. This hard floor is an example for testing the idea. A law tied to a cosmic frame would also require the laboratory-to-cosmic-frame transformation.")


#table(columns:(1fr,1.4fr), table.header(colhead[#("Published comparison")],colhead[#("Signed residual and interpretation")]),cell[#("CERN positive muons, γ ≈ 29.3")],cell[#("The proper lifetime inferred from the storage ring was 2.1966 ± 0.0020 μs. The independent rest value used in the paper was 2.19711 ± 0.00008 μs. Fast minus resting is −0.00051 μs, about −0.25 standard deviations. The sign agrees with the example floor acting at this speed, but the uncertainty is about four times the difference. ")#external("https://www.nature.com/articles/268301a0")[#("Bailey et al., Table 2")]],cell[#("Fast and slow short-lived neutral kaons")],cell[#("CERN NA48 measured 70–170 GeV kaons (γ ≈ 141–342) and reported 89.598 ± 0.048 statistical ± 0.051 systematic ps after relativistic reconstruction. KLOE measured slow kaons at 89.562 ± 0.029 statistical ± 0.043 systematic ps. Fast minus slow is +0.036 ± 0.087 ps assuming independent uncertainties added in quadrature. The central difference points opposite to the floor prediction and is only 0.41 standard deviations. This comparison uses the published fits rather than a reanalysis of decay lengths and momenta. ")#external("https://arxiv.org/abs/hep-ex/0205008")[#("NA48")]#(" · ")#external("https://arxiv.org/abs/1011.2668")[#("KLOE")]])


#("KLOE also performed a different check directly relevant to the opposed-clock proposal. They compared decays of the same particle species in cones along and opposite the cosmic microwave background dipole. Their Table 3 gives the normalized lifetime asymmetry (τ₊ − τ₋)/(τ₊ + τ₋) = (−0.2 ± 1.0) × 10⁻³. A larger-sample check gave (−0.13 ± 0.40) × 10⁻³ with statistical uncertainty only. Both include zero. Directional asymmetry and a rate floor depending only on speed are distinct observables. ")#external("https://arxiv.org/pdf/1011.2668")[#("KLOE, §4 and Table 3")]


#("The high-energy comparison probes clock factors down to about 0.0029 under standard kinematics. A hard floor below that value makes identical predictions throughout the NA48 energy range. A quantitative fit for a floor inside the range would use energy-resolved decay-length distributions, acceptance and resolution for both decay modes. Choosing a floor after seeing a single residual can improve an in-sample fit by construction. A corroborating observation would be the same onset and plateau in independent measurements.")


#heading(level:2)[#("Finite GR benchmark for orbital precession")] <sec-df6c52d61c2f55>


#("The next observable after stationary clocks and radial echoes is the angle by which the closest point of a bound orbit advances in one revolution. Consider a negligible-mass body moving freely outside a spherical, nonrotating source. Compare two successive closest approaches, and measure the excess azimuth above one full turn relative to fixed directions in the orbital plane. An observer on Earth infers this intrinsic angle from a fit to projected sky positions and line-of-sight velocities. These are different stages of the calculation.")


#("")#strong[#("Finite construction.")]#(" Write m = GM/c² and use the physical turning radii r_min = mp/(1+e) and r_max = mp/(1−e). For 0 < e < 1 and p > 6+2e, the GR azimuth accumulated per unit orbital phase χ is (1−x)⁻¹ᐟ² with x = (6+2e cos χ)/p. The advance in turns is the angular mean of this expression minus one. Its order-N finite prediction sums terms n = 1 through N with coefficient binom(2n,n)/4ⁿ times the mean of xⁿ. That mean is rational for rational p and e. Expand (6 + ez + e/z)ⁿ and retain the constant coefficient, then divide by pⁿ. This selects exactly those terms with nonzero angular mean. The finite calculation needs only counts, powers and fractions. GR supplies the reference orbit law. ")#external("https://link.aps.org/accepted/10.1103/PhysRevD.96.084057")[#("Schwarzschild geodesic, Eq. 4.10")]


#("")#strong[#("Error bound.")]#(" Set q = (6+2e)/p < 1. All omitted terms are nonnegative and each coefficient is at most one. The finite sum bounds the answer below, and adding qᴺ⁺¹/(1−q) bounds it above. The width falls geometrically to any positive requested tolerance. For a whole family p ≥ p_min and e ≤ e_max, choose the order using q_max = (6+2e_max)/p_min < 1. The same order then suffices for every orbit in that domain. Over k identical revolutions the accumulated angular error is bounded by k times the single-orbit bound. This certificate covers the ideal orbit calculation with fixed inputs. ")#local("sourcefiles")[#("Executable benchmark")]


#("")#strong[#("S2 at the Galactic Centre.")]#(" The GRAVITY Collaboration's 2020 Table E.1 gives a central mass of 4.261 million solar masses, distance 8.2467 kpc, angular semimajor axis 125.058 mas and eccentricity 0.884649. Treating the fitted elements as representative turning-point elements gives p ≈ 5330.736. This conversion is adequate for comparing the scale of the precession. The fit used a first-post-Newtonian orbit model, so interpreting the difference between first and higher orders as observable would require refitting the data in the same coordinate convention. ")#external("https://www.aanda.org/articles/aa/pdf/2020/04/aa37813-20.pdf")[#("GRAVITY Collaboration, Appendices C and E")]#(" · ")#external("https://arxiv.org/abs/1510.07674")[#("IAU nominal mass conversion")]


#table(columns:(.91fr,1.17fr,1.24fr), table.header(colhead[#("Quantity")],colhead[#("Result per orbit")],colhead[#("What sets it")]),cell[#("Leading GR advance, 3/p turns")],cell[#("12.1559 arcmin")],cell[#("Published central inputs")],cell[#("Finite enclosure of the Schwarzschild advance")],cell[#("[12.166627, 12.166695] arcmin")],cell[#("Two rational terms, with an advance tolerance of 0.001 arcmin")],cell[#("Enclosure when all four inputs vary over their quoted marginal fit errors")],cell[#("[12.108, 12.226] arcmin")],cell[#("Conditional range over a rectangular input set. The fit parameters are correlated")],cell[#("Published 2020 precession amplitude")],cell[#("1.10 ± 0.19 times leading GR")],cell[#("Joint fit to the astrometry and spectroscopy, including orbital parameters")])


#("For the parameter box the angular mean at each order decreases with p and increases with e, as is evident from its positive powers of e² and 1/p. This puts the extrema at the two corners used in the script. The box has no assigned joint probability. The published amplitude puts GR's value of 1 about 0.53 quoted fit errors from the central result. Its uncertainty corresponds to about 2.3 arcminutes on the leading scale. The numerical error budget of 0.001 arcmin is a project choice well below that scale. The observational comparison uses the authors' joint fit. The subsequent finite test-body rule gives 12.167166 to 12.167171 arcminutes per orbit for the matched geometry. Its two conservation postulates add no coefficient fitted to S2. ")#external("https://arxiv.org/abs/2004.07187")[#("Published fit and model")]#(" · ")#local("sec-d2a98d16ccad69")[#("Event-to-event calculation")]


#heading(level:2)[#("Gravity Probe B gyroscope drift")] <sec-a7693352e90fd4>


#("The rotating-source extension now has a comparison against a measured gyro drift. Using the in-flight GPS orbit and geodetic Earth spin, it predicts −39.2 mas/yr in Gravity Probe B's west–east channel. The published joint measurement is −37.2 ± 7.2 mas/yr. The local loop-to-gyro coupling is a postulate, and the same leading drift follows from GR. The comparison uses the mission's corrected result. ")#local("sec-7129c745f73c24")[#("Model and inputs")]#(" · ")#external("https://arxiv.org/pdf/1105.3456")[#("Measured drift, Table II")]


#heading(level:2)[#("Evidence still required")] <sec-cb9d9828c2968b>


#("For orbital radiation the finite leading-quadrupole benchmark gives −2.4021 × 10⁻¹² for the dimensionless period derivative of PSR B1913+16. The measured, Galactic-corrected derivative is (−2.398 ± 0.004) × 10⁻¹². The comparison adopts the GR radiation normalization and the authors' GR-derived masses. Deriving an independent prediction from the Hajduch edge equation is open. ")#local("sec-5627da14953c7a")[#("Inputs and reproduction")]#(" · ")#external("https://arxiv.org/abs/1606.02744")[#("Weisberg and Huang")]


#enum(spacing: 5pt,[#("")#strong[#("For the computational rate bound.")]#(" Define one computational event operationally. The baseline chooses evolution from a pure state to an orthogonal state under an isolated, time-independent internal Hamiltonian. Record the initial state, the local energy distribution, the final-state overlap and its uncertainty, the elapsed reference time, and an independent determination of f along the trajectory. The predicted minimum accumulated proper duration is 1/R_Q, with R_Q fixed by the energy distribution. A reproducible transition faster than this limit, with the assumptions and experimental uncertainties accounted for, would challenge the combined bound. For imperfect state discrimination, use the bound for the measured overlap. ")#local("sourcefiles")[#("Working baseline, §4")]#(" · ")#external("https://arxiv.org/abs/0905.3417")[#("Levitin and Toffoli")]],[#("")#strong[#("For a physical mechanism beyond the clock equation.")]#(" Specify an observable for which the proposed mechanism gives a different value from relativity plus quantum mechanics, including its sign, magnitude and regime. One available observable is the change in the hydrogen/cesium frequency ratio per unit change in gravitational potential divided by c². If the mechanism predicts unequal coupling, derive that coefficient independently and compare it with the measured β above. If it predicts universal scaling, this clock ratio is insensitive to the mechanism. A claim of five independent physical dimensions would also need an operational way to vary or measure an additional degree of freedom.")],[#("")#strong[#("For finite mathematics as a description of these observations.")]#(" Specify the allowed measurement protocol, observation duration, number of repetitions, observable and distinguishability threshold. Construct a finite interval for the observable over that protocol, including input uncertainty, and compare it with the measurement. The two numerical enclosures above illustrate the arithmetic for fixed inputs. Physical indistinguishability over a class of experiments requires a bound valid for every protocol in that class. ")#local("sourcefiles")[#("Relative Infinity research notes, §4")]])


#pagebreak(weak:true)
#heading(level:1)[#("A finite local law for gravity and process rates")] <sec-a34da4111422db>


#("This document records the earlier static, free-fall and rotation models. The ")#local("sec-30b6d815d014c4")[#("Hajduch general field specification")]#(" introduces a nonlinear candidate and identifies which of the earlier clock and spatial rules can recover exact spherical vacuum GR.")


#("The five-dimensional proposal needs a law by which matter changes spatial and computational measurements. This first candidate takes a finite arrangement of matter as input and predicts two local observations: the number of receiver cycles spanned by an incoming pulse train and the number of emitter cycles before an echo returns. Its inputs are rational numbers and counts. The solver receives no spacetime metric. Einstein gravity enters only when comparing predictions.")


#heading(level:2)[#("Field and measurement rules")] <sec-78c0fdc8fea647>


#enum(spacing: 5pt,[#("")#strong[#("Spatial and matter data.")]#(" Represent a bounded region by finitely many sites joined by links. The arrangement represents three spatial directions; the worked spherical case groups sites into shells. Each link has a positive rational weight and a baseline length. Each interior site has a nonnegative rational source strength. Fix the dimensionless attractional potential u at the boundary from the specified environment. Each connected component touches a boundary. Lengths below are in units of the distance light travels per reference cycle at zero potential.")],[#("")#strong[#("Gravitational potential.")]#(" The flux along link ij is wᵢⱼ(uᵢ − uⱼ). The sum of outgoing fluxes at each interior site equals its source strength. This is a postulated, finite conductance law. Contributions cancel on internal links when sites are grouped. The resulting rational linear system has a unique solution: its quadratic form with zero boundary variation is the sum of wᵢⱼ(xᵢ − xⱼ)² over links. It vanishes only when every variation is zero. Finite elimination determines the stationary field; the order of elimination has no physical timing meaning.")],[#("")#strong[#("Computational capacity.")]#(" Define a dimensionless cost s(u) = 1 + u + λu², with λ ≥ 0. Two identical stationary processes at sites i and j have a predicted emitted-to-received frequency comparison ν_received/ν_emitted = sⱼ/sᵢ, where emission is at i. Operationally, emit N+1 pulses separated by N emitter cycles and count the receiver's phase between the first and last arrivals. It advances by N sᵢ/sⱼ cycles. Ratios compose through intermediate sites, and reversing a stationary link gives the reciprocal. No clocks are set equal.")],[#("")#strong[#("Effect on space and signals.")]#(" Postulate that a baseline spatial segment corresponds locally to s times its baseline length. A homogeneous segment therefore costs s times as many local light-travel cycles per unit baseline length. Including the computational response gives an optical link cost hᵢⱼ(sᵢ²+sⱼ²)/2, using a symmetric endpoint average. On a specified outward path with an immediate return over the same links, the one clock at i records twice the sum of these costs divided by sᵢ. The link length response is an additional testable assumption. A clock-rate rule by itself leaves an echo prediction undetermined.")])


#("These rules supply a candidate for stationary states of the project's three spatial, one computational and one gravitational dimensions. The graph potential is a familiar discrete potential law. The clock and spatial responses are physical postulates. Their common dependence on u is the proposed connection between process speed and gravity. A universal tick or an independently evolving time coordinate is unnecessary for either protocol.")


#heading(level:2)[#("Exact finite result")] <sec-ee4ab1e6346383>


#("For spherical shells at rational radii a < b, choose the link weight ab/(b−a). It scales as transverse area divided by separation for close shells, and splitting a link into two preserves its total resistance in series. For a central source Q, conservation makes every shell carry Q. Thus u(a)−u(b) = Q(1/a−1/b). The inverse-radius dependence follows from the chosen spherical weights and the flux law. The angular structure and the weights themselves are assumed spatial inputs.")


#("Take four shells at radii 1, 2, 3 and 4, source strength 1/10, outer potential zero, and λ = 1/2. Solving all node balances gives potentials (3/40, 1/40, 1/120, 0). A train spanning ")#strong[#("3,200")]#(" inner-clock cycles spans ")#strong[#("3,449")]#(" outer-clock cycles. A pulse reflected by the outer shell returns after ")#strong[#("208946669/35759232")]#(" inner-clock cycles on this mesh. These are predictions for specified inputs. ")#local("sourcefiles")[#("Executable calculation")]


#("The pulse frequency ratio is unchanged by radial refinement. For the echo, monotonicity bounds every refined sum between the right- and left-endpoint sums of s². After conversion to round-trip emitter cycles their difference is at most 2h(s_inner²−s_outer²)/s_inner, where h is the largest radial spacing. Bisecting the links therefore achieves any positive rational numerical tolerance in finitely many refinements. This certifies agreement within the radial model for a fixed source and boundary. Experimental uncertainties in mass, radii and clock counts are separate.")


#heading(level:2)[#("How a field change reaches another site")] <sec-7e60fca6d46fef>


#("A finite alternative must also say how a disturbance travels. Give each site its last two field values and one message from each neighbour at the preceding dependency depth. With dᵢ the sum of link weights at i, postulate the reversible local update")


#formula[#("nextᵢ = 2uᵢ − previousᵢ + [sourceᵢ + Σⱼ wᵢⱼ(uⱼ − uᵢ)]/dᵢ.")]


#("The depth labels which messages an update depends on. Sites can process their inputs as they arrive without synchronizing clock readings. Assigning these dependencies physical durations and recovering equivalent records for moving observers are separate tasks. Holding two consecutive layers equal recovers exactly the stationary balance law. A change can cross at most one link per further dependency layer.")


#("For example, take a line of six sites numbered 0 through 5, with unit weights and its ends held at zero potential. Prepare a stationary unit source at site 1 and transfer it to site 2. The field at detector site 4 is 1/5 initially, remains 1/5 on layers 1 and 2, and changes to 13/40 on layer 3. That is a finite prediction of which events can influence the detector. The transfer itself is prescribed here.")


#("The field evolution also has an internal consistency check. For a fixed source, subtract its stationary field and call two successive deviations x and y. The rational quantity Σᵢ dᵢ(yᵢ−xᵢ)² + Σᵢⱼ wᵢⱼ(xᵢ−xⱼ)(yᵢ−yⱼ), counting each link once, is conserved. Substituting the update cancels the site and link contributions. It is nonnegative: rewrite the link products using the mean and difference of the two layers, then use (p−q)² ≤ 2(p²+q²) on each difference link. This is a field invariant with fixed sources and boundaries. A physical mass, momentum and energy exchange law for moving sources is still needed.")


#heading(level:2)[#("What existing observations say about the rules")] <sec-6964d5e43bbf6f>


#("To interpret solar-system constraints we make explicit extra assumptions: link directions sample isotropic space densely, the weak isolated-source field has u = m/r with m calibrated from Newtonian gravity, and freely moving test bodies follow the effective metric seen by clocks and rulers. In isotropic spatial coordinates the squared clock factor is 1/s² and the spatial factor is s². Algebra to second order gives")


#formula[#("1/s² = 1 − 2u + (3 − 2λ)u² + terms of order u³")#linebreak()#("s² = 1 + 2u + terms of order u².")]


#("In the standard parametrized post-Newtonian comparison these give γ = 1 and β = 3/2 − λ. The linear-cost candidate λ = 0 gives β = 1.5. Under this metric interpretation it conflicts with Mercury tracking: Park et al. obtained β−1 = (−2.7 ± 3.9) × 10⁻⁵ using the Cassini constraint on γ. The economical choice λ = 1/2 gives β = γ = 1. ")#strong[#("This is calibration using known measurements.")]#(" There is no independent derivation of λ yet, and this comparison does not constitute a new fit to the spacecraft data. ")#external("https://dspace.mit.edu/entities/publication/376acd74-0228-439d-ba96-2fef07d91acf")[#("Mercury result")]#(" · ")#external("https://www.nature.com/articles/nature01997")[#("Cassini result")]


#heading(level:2)[#("A measurement on which the calibrated candidate differs")] <sec-11897b44c2fbb2>


#("Compare two stationary clocks outside a spherical source. Match the same independently calibrated mass length m and the same ")#strong[#("circumferential radii")]#(" R, defined by circumference divided by 2π. Using the same numerical coordinate radius in different theories could create a spurious difference.")


#("Use units m = 1. Choose network radii 2 and 4, source Q = 1 and outer potential 1/4, representing a segment of the isolated inverse-radius profile. The finite field gives u_inner = 1/2, u_outer = 1/4. The postulated isotropic spatial scale gives R = rs, hence physical radii 13/4 and 41/8. With the pulse train sent outward:")


#table(columns:(1fr,1.4fr), table.header(colhead[#("Prediction")],colhead[#("Squared received-to-emitted frequency ratio")]),cell[#("Finite candidate, λ = 1/2")],cell[#("(41/52)² = 1681/2704")],cell[#("Schwarzschild GR at the same two physical radii")],cell[#("(1−2/R_inner)/(1−2/R_outer) = 41/65")])


#("The candidate's ")#strong[#("frequency ratio is about 0.724% lower")]#(". This is an illustrative strong-field benchmark, not a reported observation. The exact rational squared difference is −123/13520. It tests the spatial scale law as well as the computational response. Such a stationary comparison would require a source compact enough to have both stations in its exterior and independent estimates of the mass and physical radii. ")#external("https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S6.html")[#("Schwarzschild reference solution")]


#heading(level:2)[#("Two local measurements at matched physical radii")] <sec-cf2de99608308d>


#("Hold the calibrated coefficient λ = 1/2 fixed. Consider an isolated, spherical, nonrotating mass with two stationary exterior stations A (inner) and B (outer). Use the same weak-field mass length m = GM/c² and the same circumferences 2πR in both calculations. In the network u = m/r, s = 1 + u + u²/2 and R = rs. Restrict the comparison to 0 < u_B < u_A < √2, where R increases outwards. Both protocols use local records with no clock synchronization. The finite model assigns cycle counts to clock and signal events. The Schwarzschild calculation predicts the same observables from the exterior metric. ")#external("https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S6.html")[#("GR reference, §6.1")]


#("")#strong[#("Stationary frequency comparison.")]#(" Send regularly spaced pulses from A and compare them with the receiver's own clock at B. Write P for the received frequency divided by the emitted frequency and F = 1 − 2m/R. The network gives P₅ = s_B/s_A. GR gives P_GR = √(F_A/F_B). At every station the chosen cost law satisfies the exact identity")


#formula[#("s²F = s(s − 2u) = (1 + u + u²/2)(1 − u + u²/2) = 1 + u⁴/4.")#linebreak()#("(P₅/P_GR)² = (1 + u_B⁴/4)/(1 + u_A⁴/4).")]


#("At fixed r_B/r_A the weak-field frequency ratios agree through cubic order. The first fractional difference is −(u_A⁴ − u_B⁴)/8. Its sign predicts a slightly lower received frequency in the finite model. This cancellation follows from the previously chosen cost and spatial rules with no new fit.")


#("")#strong[#("Single-clock radial echo.")]#(" At A record the local phase between sending a pulse and receiving its immediate reflection from B. Write E for the local elapsed light distance (c times the GR emitter proper time, or the corresponding local phase times the calibrated length per cycle). The finite prediction on a specified mesh is Σ Δr(s_left² + s_right²)/s_A. The Schwarzschild prediction follows by integrating radial light propagation dR/F and converting the result to the emitter clock reading,")


#formula[#("E_GR = 2√F_A [R_B − R_A + 2m ln((R_B − 2m)/(R_A − 2m))].")]


#("To see where a difference arises, compare the network optical cost per unit r with the GR propagation integrand at the same R. Since dR/dr = 1 − u²/2, the integrand ratio is (1 + u⁴/4)/(1 − u²/2). The emitter's conversion contributes another factor of 1/√(1 + u_A⁴/4). In a refined network the leading fractional echo difference is therefore positive and quadratic. The average of u²/2 over the baseline interval is m²/(2r_A r_B) = u_A u_B/2. Corrections are cubic or higher at fixed r_B/r_A.")


#("The entries below give 100 × (finite prediction / GR prediction − 1), with r_B = 2r_A. Each echo entry rounds to the displayed value for 4,096 equal radial links and every further subdivision. These are calculated differences for specified geometries.")


#table(columns:(.91fr,1.17fr,1.24fr), table.header(colhead[#("Inner potential u_A")],colhead[#("Outward frequency ratio")],colhead[#("Round-trip emitter count")]),cell[#("0.01")],cell[#("−0.0000001172%")],cell[#("+0.002503%")],cell[#("0.10")],cell[#("−0.001172%")],cell[#("+0.25299%")],cell[#("0.50")],cell[#("−0.72377%")],cell[#("+6.76378%")])


#("")#strong[#("Numerical certificate.")]#(" In units m = 1, the optical cost f = s² expands as 1 + 2/r + 2/r² + 1/r³ + 1/(4r⁴). The code bounds the integral term by term using the project's rational logarithm bounds. Every finite endpoint-average sum exceeds or equals that integral by convexity. For mesh spacing at most h, the excess in emitter light distance is at most 2(r_B−r_A)h² f″(r_A)/(12s_A), since f″ is positive and decreasing. Halving h reduces this bound by four. The code also tightens the logarithm and square-root enclosures with each doubling of the shell count. This gives finite termination for any positive target width at fixed endpoints. The integral is a tool for bounding the finite network's records. The program checks the enclosure against exact graph solutions and verifies a fractional echo interval width below 10⁻⁷ for each row. ")#local("sourcefiles")[#("Reproducible comparison")]


#("")#strong[#("Connection to observations.")]#(" Raising an optical clock 33 cm gives a common leading fractional rate increase gΔh/c² ≈ 3.60 × 10⁻¹⁷. Chou et al. measured (4.1 ± 1.6) × 10⁻¹⁷. For an isolated spherical Earth with u ≈ 7 × 10⁻¹⁰, the clock identity puts the separation between the predictions near (u³/2)gΔh/c² ≈ 6 × 10⁻⁴⁵ at matched mass and radii. This sets the scale of the discrimination problem in that experimental geometry. Earth's rotation, tides and external sources are outside this estimate. ")#external("https://tsapps.nist.gov/publication/get_pdf.cfm?lang=en&pub_id=905055")[#("Chou et al., Fig. 3")]


#("For existing spacecraft data, the corresponding observable would be the change in the round-trip signal phase along the actual moving, nonradial link. Cassini measured the two-way frequency shift as its radio path passed near the Sun. A quantitative comparison requires a finite rule for the nonradial path, station and spacecraft motion, and a treatment of tracking and plasma uncertainties. The two models should predict the same recorded samples with the same constraints on the mass and trajectory. The published first-order γ already informed the weak-field comparison above. The higher-order phase prediction would provide the separate test. ")#external("https://pubmed.ncbi.nlm.nih.gov/14508481/")[#("Cassini experiment")]


#heading(level:2)[#("Free fall from one event to the next")] <sec-d2a98d16ccad69>


#("The state of a test body is specified at a crossing of a spatial shell. Inputs are the local potential, the body's direction and its motion relative to the stationary material there. A reference process may count cycles between two events on its own path. The motion law has no time coordinate, synchronized clocks or universal update count. The shell index orders crossings along this particular path. A spatial angle can increase while the radial motion reverses.")


#("")#strong[#("Local postulate.")]#(" Use m = GM/c² as the length unit, u = m/r, s = 1 + u + u²/2 and circumferential radius R/m = s/u. Write β for motion as a fraction of local light propagation, measured over the same short baseline using one local reference. For example, a local Doppler comparison can determine the relative motion. Adopt the special-relativistic local boost γ² = 1/(1−β²). In a stationary spherical field, postulate that the body carries the same two labels from one shell to the next,")


#formula[#("E = γ/s,                 j = (R/m) γ β_tangential.")]


#("The first specifies how local motion changes with gravitational potential. The second specifies how the direction changes with radius. A launch determines both labels from local data. The inward or outward sign is part of the initial state. These conservation rules add physics to the clock and ruler postulates. In the smooth static limit they reproduce the spatial trajectories of massive geodesics of the effective metric with clock factor 1/s and spatial scale s. This is a known fixed-energy description of motion. The finite transfer law below uses the project's particular s, whose quadratic coefficient was already calibrated. ")#external("https://arxiv.org/abs/1508.06755")[#("Gibbons on spatial trajectories at fixed energy")]


#("")#strong[#("A radial drop with a countable outcome.")]#(" Release the body from rest at A and record its speed ratio at the crossing B. The rule gives β_B² = 1 − (s_A/s_B)². At weak potential this recovers β_B² ≈ 2(u_B−u_A). The onboard phase between the two events can also be read at B. Let ℓ₀ be the distance light travels locally during one rest cycle of that reference process. The stationary local reference accumulates one cycle per ℓ₀β of path length traversed by the body, and the moving reference accumulates 1/γ as many. Its count along an element of baseline path length dℓ is therefore s dℓ/(ℓ₀ γβ). This constructs a count from spatial displacement and two local ratios.")


#("For release at u = 0.01 and detection at u = 0.02 the predicted local β² is 0.019799076. The body's accumulated phase lies between ")#strong[#("918.83 and 919.36 cycles")]#(" for a reference with ℓ₀ = m. Other reference wavelengths multiply the count by m/ℓ₀. To bound it even at release, put u = a + (b−a)x², where a and b are the endpoint potentials. The integrand for the dimensionless count becomes")


#formula[#("2√(b−a) s(a) s(u) / [u² √((1+(u+a)/2)(s(u)+s(a)))].")]


#("It is finite at x = 0. It decreases because s(u)/u² decreases and the square-root denominator increases. Right and left endpoint sums with outward integer square roots enclose the count. Their width falls to zero under bisection, including the rounding error. ")#local("sourcefiles")[#("Executable release and crossing")]


#("")#strong[#("A finite rule for the next orbital crossing.")]#(" For a nonradial orbit let φ denote spatial azimuth and w the signed radial slope, with w = −u β_radial/β_tangential. The local labels give")


#formula[#("w² = F(u) = [E²s(u)⁴ − s(u)²]/j² − u².")]


#("On a finite shell link take F at the two ends and midpoint and interpolate a quadratic Fᵢ. In the certified domain Fᵢ = H − k(u−C)² with k > 0. The signed pair (u,w) moves along this conic to the next crossing. One exact, reversible transfer within the link is")


#formula[#("u′ = C + [(1−kz²)(u−C) + 2zw]/(1+kz²)")#linebreak()#("w′ = [(1−kz²)w − 2zk(u−C)]/(1+kz²).")]


#("Here z = tan(√k Δφ/2)/√k chooses a spatial angle within that link. Rational z gives a rational map for rational state and coefficients. Its reverse uses −z, and substitution preserves w²+k(u−C)². Adjacent links agree on the crossing slope squared. At a simple turning point the signed transfer reverses radial direction. At the matched shell samples the rule uses the original F exactly. An orbital benchmark can specify the two physical turning radii instead of a launch direction by solving F(a) = F(b) = 0 for E² and j². The code verifies that launches at either apsis recover those same labels.")


#("")#strong[#("Angle certificate.")]#(" For shell width h and endpoint values F_l and F_r, the azimuth swept on a monotone branch is 2 atan(√k h/(√F_l+√F_r))/√k. Doubling the sum from apocentre to pericentre accounts for the return branch. Dividing by one full turn and subtracting one gives the advance. Integer square roots, alternating rational arctangent bounds and Machin's identity for π enclose each sum.")


#("For the refinement guarantee let a < b denote the two turning potentials and W = (u−a)(b−u). Bound |F‴| by M on their interval. The quadratic interpolation remainder divided by W is at most δ = Mh²/[12(b−a)] for any mesh with maximum width h. Indeed the two cell endpoint factors divided by W have product at most h/(b−a), and the third factor lies within h/2 of the midpoint. The code bounds F/W below by concavity, using the upper bound on F″ and the two endpoint zeros. It checks that both F/W and Fᵢ/W exceed 1/2, where the inverse square root has derivative magnitude below 2. Integrating with the normalized weight du/(π√W), of total mass one, bounds the advance error by 2δ turns for the mesh and by 4δ between that mesh and any subdivision. This reference integral provides an error certificate for the finite transfers. Halving the mesh reduces δ by four, and the arithmetic precision increases with refinement.")


#("")#strong[#("S2 comparison.")]#(" For the representative stellar orbit in the evidence record, both predictions use exactly the same two circumferences and mass. The rational station choices differ from the requested physical radii by less than one part in 10²³. Using 128 links and a target width of 0.00001 arcminute per orbit gives the following outward-rounded intervals.")


#table(columns:(1fr,1.4fr), table.header(colhead[#("Advance between successive closest approaches")],colhead[#("Arcminutes per orbit")]),cell[#("Finite fall, including every radial subdivision of this mesh")],cell[#("[12.167166, 12.167171]")],cell[#("Schwarzschild GR at the matched radii")],cell[#("[12.166638, 12.166639]")],cell[#("Finite fall minus GR")],cell[#("[+0.000527, +0.000532]")])


#("The difference is about ")#strong[#("0.032 arcsecond in the orbital plane")]#(". The published 2020 uncertainty corresponds to about 2.3 arcminutes in that plane. The comparison uses representative orbital elements from the collaboration's correlated first-order fit. Translating this small model difference into an astrometric signal requires modelling the sky projection, spectroscopy, and arrival of light for each theory. The calculation establishes a signed difference with fixed coefficients for a stationary external source and negligible test mass. The role of local cycles as physical clocks, the origin of the two conservation rules, and the reaction of the source remain separate physical questions. ")#external("https://arxiv.org/abs/2004.07187")[#("S2 observations")]#(" · ")#local("sec-df6c52d61c2f55")[#("Finite GR benchmark")]


#heading(level:2)[#("Rotation measured by Gravity Probe B")] <sec-7129c745f73c24>


#("")#strong[#("Measured observable.")]#(" Gravity Probe B tracked the orientation of four orbiting gyroscopes with respect to the guide star IM Pegasi. The empirical target here is the collaboration's combined, corrected west–east drift during the science mission. It includes corrections for guide-star motion and solar geodetic precession. The comparison uses the published measurement and its uncertainty. ")#external("https://arxiv.org/pdf/1105.3456")[#("Everitt et al., Table II")]


#table(columns:(1fr,1.4fr), table.header(colhead[#("West–east drift")],colhead[#("Milliarcseconds per Julian year")]),cell[#("Measured by Gravity Probe B")],cell[#("−37.2 ± 7.2")],cell[#("Finite rotating-source extension, leading order")],cell[#("−39.2")],cell[#("Observed minus calculated")],cell[#("+2.0, or +0.28 quoted standard errors")])


#("")#strong[#("Inputs.")]#(" Li et al. reconstructed the orbit from onboard GPS and checked it against laser ranging. Their Fig. 4 gives the short-period mean semimajor axis as an offset in metres above 7,017 km. In the science interval the points lie near 7,018.0 km; 7,017.9–7,018.2 km brackets the plotted values. We use the rounded central value as the radius of a circular polar orbit. The star's declination is 16.84126106°. Earth's spin angular momentum is 5.86029 × 10³³ kg m²/s from the EGM2008 zero-tide geodetic estimate. None of these is inferred from the gyroscope drift. We use the tabulated G and c and the Julian year for unit conversion. ")#external("https://einstein.stanford.edu/RESOURCES/presentations/tech_reviews/sdarticle.pdf")[#("In-flight orbit, Li et al., Fig. 4")]#(" · ")#external("https://inspirehep.net/files/ed750b3415a09e55686b66baab034604")[#("GP-B guide direction and axes, Eqs. 1–4")]#(" · ")#external("https://doi.org/10.1140/epjc/s10052-024-13301-8")[#("Earth angular momentum, Table 2")]#(" · ")#external("https://ssd.jpl.nasa.gov/astro_par.html")[#("JPL constants")]


#("")#strong[#("How mass motion enters a link.")]#(" In the source rest frame the project's static light cost per baseline length is n = s². Adopt the existing local Lorentz boost for each slowly moving source element and add the effects of its mass current linearly at first order. For a boost β along a link, the forward and backward costs have magnitudes (n+β)/(1+nβ) and (n−β)/(1−nβ). Their difference contains n²−1 = s⁴−1 = 4u to first order in u. The signed correction to an oriented edge in three dimensions is therefore −H·Δx, with H = 4 Σ uₖ ")#strong[#("v")]#("ₖ/c evaluated at the link midpoint and uₖ = GΔMₖ/(c² distanceₖ). This use of boosted static links and linear superposition for a stationary current is a new physical assumption. H has directional components on the existing spatial links. The calculation prescribes the source motion.")


#("Send light both ways around the same small closed loop and count the difference in returns on its emitter's reference process. The spin contribution in light-length units is −2 Σ H·Δx. Reassigning one-way costs by an endpoint difference cancels around the loop. A loop rotating at angular velocity Ω has the ordinary first-order kinematic contribution 4(Ω·normal) area/c. ")#strong[#("The gyro postulate is that a torque-free axis follows the local rotation which cancels the spin part of the return asymmetry.")]#(" Thus its signed rotation component per local cycle is (ℓ₀/2) Σ H·Δx / area, where ℓ₀ is the local light distance per cycle. A positive rotation of the axis gives a change along its rotation vector crossed with the gyro direction. This concerns the contribution that reverses with source spin. It does not calculate the geodetic drift due to the satellite's orbital motion. A closed light loop is the model's local rule; GP-B measured a material gyroscope and telescope. This coupling recovers the usual leading weak-field gravitomagnetic transport law. Its coefficient was not fitted to the GP-B result. ")#external("https://einstein-new.stanford.edu/content/sci_papers/papers/Schiff_PRL_Vol%204-215.pdf")[#("Schiff's gyroscope calculation")]


#("")#strong[#("Finite calculation for a spherical current.")]#(" For a uniform shell of radius a and an exterior observer at r, the angular moment needed in the current sum is the mean of cos θ divided by source-to-observer distance. Substitution of that distance d gives the polynomial (r²+a²−d²)/(4r²a²) on [r−a,r+a]. Its three-point Simpson sum is exact and gives a/(3r²). A rigid layer has angular momentum ")#strong[#("J")]#(" = (2/3) M a² ")#strong[#("ω")]#(". Adding concentric layers gives H = 2G (")#strong[#("J")]#(" × ")#strong[#("r")]#(")/(c³r³) outside a spherically stratified rotating source. The same result holds for any subdivision into such layers with the same total angular momentum.")


#("Use local squares of half-side hr, aligned with the radial and transverse axes. Each circulation is a sum of four signed midpoint link costs. For the normalized dipole (")#strong[#("Ĵ")]#(" × ")#strong[#("x")]#(")/|")#strong[#("x")]#("|³ with |")#strong[#("x")]#("| = 1, the radial response to unit radial spin is A = 2t and the transverse response to unit transverse spin is B = t − 2/(1−h²)², where t = (1+h²)⁻³ᐟ². Direct summation of the edges yields these terms. Linearity and reflection symmetry give the response for general spin as B ")#strong[#("Ĵ")]#(" + (A−B)(")#strong[#("Ĵ")]#("·")#strong[#("n")]#(")")#strong[#("n")]#(", with ")#strong[#("n")]#(" the radial unit vector. Over a uniform circular polar orbit the average of (")#strong[#("Ĵ")]#("·")#strong[#("n")]#(")")#strong[#("n")]#(" is ")#strong[#("Ĵ")]#("/2. Four equally spaced orbital phases give this quadratic average exactly. The mean signed response is therefore D(h) = (A+B)/2. Its value increases to 1/2 under refinement. The west-axis projection is −cos(declination) in the published basis. The projected drift in radians per reporting second is")


#formula[#("−[G J/(c² r³)] D(h) cos(declination).")]


#("The local prediction can equivalently be reported per calibrated detector cycle. The use of a reporting year requires no shared clock phase in the model. The conversion between coordinate and detector clock rates contributes beyond the retained order in this spin term.")


#("")#strong[#("Arithmetic and physical scope.")]#(" The code bounds each inverse distance by integer square roots, π by rational arctangents, and the star projection by an alternating cosine sum. Monotonicity of D(h) encloses all finer loops between the computed lower bound on D(h) and 1/2. Halving h reduces the leading width proportionally to h²; the arithmetic scale grows with refinement. For the rounded inputs, h = 1/1024 gives [−39.2198, −39.2194] mas/yr. Varying the semimajor axis across the GPS plot bracket gives [−39.222, −39.216] mas/yr. These intervals bound numerical and specified radius effects. The model treats Earth as spherical and the orbit as circular and polar. It omits higher multipoles, the detailed ephemeris and higher relativistic orders. The physically meaningful comparison is the table above. We did not refit telemetry. The leading prediction agrees with GR, so this measurement supports compatibility and does not select the 5D interpretation. Removing or reversing the source spin and checking radius scaling are mathematical checks. ")#local("sourcefiles")[#("Executable calculation")]


#heading(level:2)[#("What it would take to become a general theory")] <sec-4b7e5e3fafb977>


#heading(level:3)[#("Coverage of observed relativity")] <sec-98bc4f1025232b>


#("The finite candidate presently covers a test body, stationary clocks and radial light signals outside a prescribed spherical source. Several predictions have rational error bounds for these protocols. The local Lorentz boost is assumed, the quadratic cost was chosen using weak-field information, and the free-fall rules add two conservation postulates. The S2 calculation compares with a published fit at representative inputs. The signed 5D–GR separation is much smaller than that observation's uncertainty. Numerical refinement sharpens our knowledge of this separation. Its nonzero value also means the present candidate already differs from exact Schwarzschild GR. ")#local("sec-d2a98d16ccad69")[#("Free-fall comparison")]


#table(columns:(.91fr,1.17fr,1.24fr), table.header(colhead[#("Milestone")],colhead[#("Work still needed")],colhead[#("A check that would count")]),cell[#("Complete a weak, stationary-field test")],cell[#("Derive nonradial light propagation, model the actual motion of the endpoints, and include signal-transfer and input uncertainties.")],cell[#("Predict a measured deflection angle or two-way radio frequency shift with fixed coefficients, including the sign and a numerical error bound smaller than the observational uncertainty. ")#external("https://pubmed.ncbi.nlm.nih.gov/14508481/")[#("Cassini experiment")]],cell[#("Make the source dynamical")],cell[#("Give an event-to-event rule for matter to source gravity and respond to it, including mass currents, stresses and local exchange of energy and momentum. Show that admissible choices of update order, reference process and spatial subdivision give the same physical records to the stated tolerance.")],cell[#("Start with two moving masses, recover mutual attraction in the weak limit, and predict a change in a received pulse as the field changes.")],cell[#("Extend rotation to dynamical sources and radiation")],cell[#("The stationary spin extension reproduces the measured GP-B west–east drift to its reported precision. Derive the production and transport of the directional field when the source varies, and its energy exchange with matter.")],cell[#("Predict binary orbital decay or a detector signal with the coefficients fixed. ")#local("sec-7129c745f73c24")[#("GP-B comparison")]#(" · ")#external("https://journals.aps.org/prx/abstract/10.1103/PhysRevX.11.041050")[#("Double Pulsar timing")]],cell[#("Establish the claimed range")],cell[#("State which source distributions, field strengths, observers and measurement protocols one finite construction covers. Prove error bounds on those observables and compare with independent data over that range.")],cell[#("A bound chosen from the protocol and the observational error budget before inspecting the residual. A claim extending to cosmology also requires a law for expanding matter and a comparison with its measured history.")])


#("The stationary scalar solve is identical for opposite source spins at fixed density. The new current term gives a signed response measurable as an angle relative to a guide star. Propagation after a change of spin and feedback on the source remain open.")


#("The absolute-rest and high-density bounce hypotheses have separate empirical targets. Matching existing relativity experiments constrains those hypotheses. Deriving either one requires additional physical content.")


#heading(level:3)[#("Further derivations")] <sec-1059db4a092bb1>


#list(spacing: 5pt,[#("")#strong[#("Moving matter and light during a disturbance.")]#(" The free-fall rule propagates a test body in a prescribed stationary exterior. Supply the corresponding local exchanges when the source responds, including the energy and momentum carried by the field, and advance a light pulse through changing links. A concrete test is to predict the first affected return pulse in emitter cycles in the six-site example.")],[#("")#strong[#("Directional geometry.")]#(" The stationary current extension gives the links a directional light cost. To predict dynamical tidal shear and gravitational radiation, derive the evolution of directional responses and relate it to the readings of a detector with two differently oriented arms. Actual detector networks already constrain polarization. ")#external("https://ligo.org/science-summaries/gw170814/")[#("LIGO–Virgo polarization test")]],[#("")#strong[#("Reference independence and error bounds.")]#(" Measuring the same pulse exchange with a different local reference process should give compatible dimensionless records after calibration. A general construction must establish this for moving observers and give a finite error certificate for the allowed protocols, including nonradial paths and uncertain inputs. The radial refinement bound is one restricted example. ")#local("sourcefiles")[#("Relative Infinity observational criterion")]],[#("")#strong[#("High concentration and the Big Bang.")]#(" Increasing the source in this stationary law smoothly increases s. There is no rule here that reverses matter flow. A finite matter-and-field update must conserve the relevant quantities and yield both the change from expansion to contraction and the reversal at finite concentration. The earlier closed-universe example establishes those reversals once its acceleration law is supplied. Deriving that behaviour from the local update remains open. ")#local("sec-71d7e6f14e4d95")[#("Local bounce example")]])


#("Run ")#filetext("python3 finite_gravity.py")#(" to reproduce both pulse comparisons and the radial refinement and branching checks. The inputs and predictions are rational. No continuum solver, field metric or external data file is an input to the finite calculation.")


#pagebreak(weak:true)
#heading(level:1)[#("Finite mathematics, magnets and process budgets")] <foundation>


The project began by asking how large a finite model must be before an observer, using a specified protocol and finite resources, can no longer distinguish it from a reference description. The model size may depend on the resource bounds. A numerical interval bounds arithmetic error; a probability bound answers how often an observable event could occur. Both matter when comparing a finite construction with an experiment.

#heading(level:2)[The critical magnet]
In the equilibrium, zero-field Curie–Weiss proxy, take $N$ spins, total signed spin $S$, a threshold $0<a<=1$, and rational weight parameter $q_N=2N/(2N-1)$. For $N>=10$ the candidate bound in the project is
$ Pr(abs(S)/N >= a) <= 10/(N a^4). $
The bound concerns the probability of crossing one magnetization threshold under this proxy. Its supporting examples use exact integers or fractions. Independent review of the general proof and transfer to the conventional critical model remain open. This is a finite-mathematics precedent for the relativity work; it supplies no experimental evidence for the gravity law.

#heading(level:2)[A clock rate and a quantum transition rate]
In the continuum baseline, $f=(dif tau)/(dif t)$ is the clock rate relative to a specified observer’s coordinate time, and $v$ is the speed measured by the local observer normal to the time slices. With lapse $alpha$ and $g=1-alpha^2$, the geometric identity for a massive system is
$ g+(1-g) v^2/c^2+f^2=1. $
For an isolated system with time-independent internal Hamiltonian, the achieved rate $R$ of distinguishable orthogonal transitions per unit coordinate time satisfies $R/R_Q <= f$ under the quantum speed-limit assumptions of the baseline. Here $R_Q$ is the bound on the local transition rate set by the state’s energy data. Equality would require the process to saturate its bound. The identification of a shared physical resource for gravity, motion and computation remains a hypothesis.

#pagebreak(weak:true)
#heading(level:1)[#("Source files and reproduction")] <sourcefiles>


The PDF attachment named #filetext("Hajduch_project_sources.zip") contains the project’s Markdown research notes, Python calculations, and the figures in this collection. Open the attachments panel in a PDF reader to extract it. The attachment includes the complete Relative Infinity notes and both Process Budget Theory baselines.

To reproduce the gravity calculations, extract the attachment, open its directory and run the following commands with Python 3 and assertions enabled.
#formula[
 #filetext("python3 hajduch.py") #linebreak()
 #filetext("python3 hajduch_star_geometry.py") #linebreak()
 #filetext("python3 hajduch_spherical.py") #linebreak()
 #filetext("python3 hajduch_binary.py") #linebreak()
 #filetext("python3 finite_free_fall.py") #linebreak()
 #filetext("python3 finite_frame_dragging.py")
]
The complete list of standard-library checks appears in #filetext("AGENTS.md"). The clock-direction fit additionally uses NumPy, SciPy, Astropy and PyYAML. Its input is the public #external("https://zenodo.org/records/16539534")[Pizzocaro et al. clock-ratio archive]. Save that ZIP as #filetext("clock_data/zenodo-16539534.zip") before running #filetext("python3 clock_data_test.py"). The analysis checks its checksum. The published measurements and input assumptions are linked in the corresponding chapters.
