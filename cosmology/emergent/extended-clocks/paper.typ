// Relative Infinity · Build with Typst 0.14.2 in this directory.
#let base = "https://github.com/s0m3body-github/relative-infinity-project"
#let tree = base + "/blob/v2026.12.24/"
#let research = tree + "cosmology/emergent/"
#let kit = research + "extended-clocks/"
#let download = base + "/releases/download/v2026.12.24/"
#let navy = rgb("10253d")
#let ink = rgb("1b3347")
#let blue = rgb("005eaa")
#let orange = rgb("b54809")
#let light = rgb("eef4f9")
#let sand = rgb("fff2e4")
#let grey = rgb("4b6477")
#let bodyfont = "Libertinus Serif"
#let sans = "Noto Sans"
#let tone(t,sz:9pt,c:grey,w:"regular") = text(font:sans,size:sz,fill:c,weight:w,t)
#let pick(url,t) = link(url,tone(t,sz:9pt,c:blue,w:"bold"))
#let small(t) = {set par(leading:6pt); tone(t,sz:10pt)}
#let marker(t) = tone(t,sz:9.5pt,c:orange,w:"bold")
#let topic(n,t) = {
  marker(n)
  v(4pt)
  heading(level: 1)[#t]
}
#let lead(t) = {set par(leading:8pt); text(size:16.5pt,fill:navy,t)}
#let call(t) = block(width:100%,fill:sand,inset:(x:15pt,y:12pt),stroke:(left:2.5pt+orange),radius:2pt)[
  #set par(leading:7pt)
  #text(size:14pt,fill:navy)[#t]
]
#let plate(file) = block(width:100%,above:10pt,below:10pt)[#image(file+".svg",width:100%)]
#let refs(t) = { v(1fr); line(length:100%,stroke:.6pt+rgb("cddae3")); block(above:4pt)[#t] }
#let data(cols,..items) = {
  set text(size:10.2pt,font:sans)
  set par(leading:3pt)
  table(columns:cols,align:(x,y)=>if x==0 {left+horizon} else {right+horizon},
    stroke:none,inset:(x:8pt,y:8pt),fill:(x,y)=>if y==0 {navy} else if calc.odd(y){light} else {rgb("f8fafc")},
    ..items.pos().enumerate().map(((i,cell))=>if i < cols.len() {text(fill:white,weight:"bold",cell)} else {cell}))
}
#set document(title:"How Extended Clocks Measure Spacetime",author:("Martin Hajduch","Relative Infinity Project"),
  keywords:("massive Thirring model","solitary waves","clock response","finite size"))
#set page(paper:"a4",margin:(left:54pt,right:54pt,top:61pt,bottom:56pt),
  header:context if counter(page).get().first()>1 [
    #tone([R E L A T I V E   I N F I N I T Y],sz:8pt,c:orange,w:"bold") #h(1fr) #tone([HOW EXTENDED CLOCKS MEASURE SPACETIME],sz:8pt)
    #v(3pt)
    #line(length:100%,stroke:.5pt+rgb("ccd8e1"))
  ],footer:context if counter(page).get().first()>1 [
    #tone([Martin Hajduch   /   Relative Infinity Project],sz:8.5pt)
    #h(1fr) #tone([24 December 2026     /     #counter(page).display("1")],sz:8.5pt,c:navy)
  ])
#set text(font:bodyfont,size:13.6pt,fill:ink,lang:"en")
#set par(leading:8pt,spacing:14pt)
#show heading.where(level:1):it=>block(above:8pt,below:19pt)[#set par(leading:8pt)
  #text(size:26pt,weight:"bold",font:sans,fill:navy,tracking:-.5pt,it.body)]
#show heading.where(level:2):it=>block(above:17pt,below:8pt)[#tone(it.body,sz:13pt,c:navy,w:"bold")]
#show math.equation.where(block:true):set block(above:9pt,below:9pt)
#show math.equation:set text(size:13.6pt,fill:navy)
#show strong:set text(fill:navy)
#show link:set text(fill:blue)

#page(margin:0pt,fill:rgb("060e19"),header:none,footer:none)[
  #image("cover.png",width:100%,alt:"A blue clock and an amber clock rest on a common sheet of light.")
  #block(inset:(x:49pt,top:25pt,bottom:34pt),width:100%)[
    #set par(leading:10pt)
    #tone([MATHEMATICAL RESEARCH   /   24 DECEMBER 2026],sz:9.6pt,c:rgb("ffad5c"),w:"bold")
    #v(13pt)
    #text(size:35pt,weight:"bold",font:sans,fill:white,tracking:-.65pt)[How Extended Clocks \ Measure Spacetime]
    #v(10pt)
    #text(size:20pt,fill:rgb("d1e4f6"))[_Why different clocks can agree about time \ and disagree about motion._]
    #v(22pt)
    #line(length:52pt,stroke:2.8pt+rgb("ff870e"))
    #v(8pt)
    #text(size:15pt,fill:white)[Martin Hajduch   ·   Relative Infinity Project]
    #v(2pt)
    #tone([Developed with OpenAI Codex. The collaboration and the limits of our checks are described on page 13.],sz:10pt,c:rgb("bed1df"))
    #v(36pt)
    #link(kit+"README.md")[#tone([READ ONLINE   ↗],c:rgb("ffb365"),w:"bold")] #h(16pt)
    #link(download+"Build-a-Clock.html")[#tone([BUILD A CLOCK   ↗],c:rgb("ffb365"),w:"bold")] #h(16pt)
    #link(kit+"record.md")[#tone([CHECK THE RECORD   ↗],c:rgb("ffb365"),w:"bold")]
  ]
]

#topic("01    /    THE QUESTION")[What is a clock, really?]
#lead[One clock ticks three times while the other ticks once. Mark every third tick on the faster clock. Now change the room around them. Will the marks still line up?]

A pendulum swings. A quartz crystal vibrates. An atomic clock uses an atomic transition to keep an oscillator on frequency. We count recurring events and compare the totals between a start and a finish.

In relativity an ideal clock measures proper time along its path. Two calibrated ideal clocks that follow the same path between the same events agree about the elapsed time. But every instrument we build occupies space.

#call[What happens when the part of the universe experienced by one side of the clock differs from the part experienced by the other?]

In _Hidden Phase_ we asked what a detector loses when it records a wave’s brightness and misses its phase. Here we put that phase to work. A wave can look perfectly still in a photograph and carry a clock inside it.

#plate("anatomy")

#small[The orange curve locates the object. The blue hand represents a phase we can calculate at its centre. It advances a quarter turn from one picture to the next. All four pictures give the same intensity.]

We learned to choose two different waves so their leading clock disagreement disappeared. Their responses to a weak force then differed by *more* than before. What connects the two readings?
#refs[#pick(tree+"foundations/hidden_phase/README.md")[Previous article   /   Hidden Phase] #h(1fr) #pick(kit+"anatomy.svg")[View figure 1]]

#pagebreak()
#topic("02    /    THE MODEL")[Building a clock from waves]
#lead[What keeps a particle together?]

That question took us from our early Gaussian wave packets to a more enduring object. Imagine two waves travelling in opposite directions along a line. Each can turn into the other. The strength of each also shifts the phase of its partner. Under the right conditions, the pair sustains a localised pattern.

The centre stays put while the phase there turns steadily. Count a full turn as one cycle. The instrument in this study is an ideal reader of that phase.

#plate("field")

== The two equations

We use a known family of solitary waves in the massive Thirring model. In our units the propagation speed, undisturbed conversion rate and nonlinear strength are one.

$ i(partial_t + partial_x) u = v - abs(v)^2 u, quad
  i(partial_t - partial_x) v = u - abs(u)^2 v. $

The two left sides carry the waves in opposite directions. On the right each first term converts the other wave, and each cubic term changes phase. To vary the environment, multiply only the conversion terms by a positive field $m = e^sigma$.

A single angle $a$ chooses the wave’s width and natural angular frequency. We start with 0.60 and 0.85 radians. Both clocks experience the same field at the same centre. We can read them separately.

#refs[#pick("https://arxiv.org/abs/1312.1019")[The established model and its solitary waves] #h(1fr) #pick(research+"moment_response.md")[Profile and source]]

#pagebreak()
#topic("03    /    THE FIRST TEST")[Two clocks in a changing universe]

During each cycle of the first clock we counted how many cycles the second completed. We used the first interval to calibrate the ratio. In the original preparation the ratio changed by as much as *0.106%*.

Perhaps the field was changing too quickly for the clocks to adjust. If the leading effect depended on two time derivatives, giving the clocks twice as long should reduce the error fourfold. We recorded the field and played it back for fresh clocks, slowing its evolution as far as one sixty-fourth speed.

#plate("slowdown")
#data((1fr,1fr,1.3fr,1.35fr),
  [Stretch],[Forecast],[Signed peak],[Same interval],
  [1×],[+1,057.5],[+1,057.54],[+1,057.54],
  [4×],[+66.1],[−215.79],[+148.39],
  [16×],[+4.13],[−189.04],[+136.72],
  [64×],[+0.258],[−194.46],[+136.15])

#small[All errors in parts per million. The peak retains the sign of the largest absolute departure. The last column follows the original cycle-14 interval stretched along with the source.]

*The peak changed sign and moved.* The reading at the original stage stayed positive. Both disagreed with the forecast. We had stretched the history in time while leaving every difference between the centre and the edges of a clock in place.

#refs[#pick(research+"speed_forecast.md")[Original forecast] #h(1fr) #pick(research+"record_findings.md")[All seven speeds and controls]]

#pagebreak()
#topic("04    /    THE CLUE")[What does shape have to do with time?]

Try swinging a hammer while holding it near the head. Now grip the end of the handle. The material is the same. Changing its distance from your hand changes the effort it takes to swing.

Our waves gave us a related calculation. First we located the part of the wave that responds to a change in conversion rate. Call that distribution the *source*. It differs from the brightness used to locate the object.

Weight each piece of source by the square of its distance from the centre and add them up. This is the second moment. Now ask how half that moment changes as we move between waves of slightly different energies.

#call[The slope gave us a number we had already seen while driving the clocks in time.]

#data((1fr,1fr),
  [Method for the ordinary pair],[Signed coefficient],
  [Stationary shape and derivative],[+0.47343104938169],
  [Driven equations in time],[+0.47343104938161],
  [Driven equations in space],[−0.47343104938169])

The rough value 0.473 was known. The two routes agreed to about thirteen decimal places. Changing the numerical order moved the temporal coefficient by about $1.46 times 10^(-13)$.

== Why opposite signs?

There is a special wave-like change in the environment that both clocks follow together. With the appropriate preparation, a change of coordinates removes it exactly. In the weak, smooth limit the contributions from change across space and change in time must cancel on that wave.

== Back to the failed forecast

At 64× we froze each spatial snapshot, solved for both clocks in equilibrium and added up their cycles. We obtained *−193.50 ppm* at the same peak as the evolving replay. Replacing the whole field by its centre value reduced that frozen peak below 0.001 ppm. At the original speed the frozen estimate was only +143.75 ppm. Fast dynamics mattered there.

#refs[#pick(research+"moment_findings.md")[Two ways of calculating the response] #h(1fr) #pick(kit+"record.md")[Forecast ledger]]

#pagebreak()
#topic("05    /    THE PREDICTION")[Can we build two clocks that agree?]

Keep clock A at 0.60. Replace its usual partner, B, with a different clock, C. Before running the comparison we wrote down a new angle for C.

#call[*1.29877495384 radians.* Its natural frequency is only about a third of A’s. The two clocks should have the same leading sensitivity.]

Halving the slow driving frequency reduced the ordinary disagreement about fourfold. The new pair gave *sixteenfold* suppression. Then we adjusted how the spatial pattern changed with the frequency.

#plate("staircase")

Each of the last three rows requires its own relationship between spatial wavelength and temporal frequency. They apply to the linear response under that drive. The final row used high-precision arithmetic at wavelengths held out from the earlier estimate of the path.

== Try the switch

#pick(download+"Build-a-Clock.html")[Download Build your own clock] and open it in your browser. Choose ordinary clocks. Then find a matching clock. Look at the natural frequencies and the leading difference. Leave the angles where they are and compare the motion.

#small[The interactive experiment evaluates the wave formulas and the leading rate response. Its force comparison includes a full spatial integral. It works offline.]
#refs[#pick(research+"moment_forecast.md")[The chosen second angle] #h(1fr) #pick(research+"clock_path_order.md")[The five new wavelengths]]

#pagebreak()
#topic("06    /    THE CONNECTION")[But do they move together?]

A force can pull a little harder on the far edge of an object than at its centre. How much does that unevenness matter? We calculated the response to a weak external gradient with range 64, keeping the first clock fixed.

#data((1.1fr,1.4fr,1fr,1fr),
  [Pair],[Clock gap, leading],[Force, leading],[Force, full],
  [A and B],[0.473431],[0.000141633],[0.000141676],
  [A and C],[0 at exact match],[0.000227720],[0.000227776])

#small[Absolute differences. Force columns give the normalised response per unit translational inertia. The full integral retains all spatial orders at first order in the applied gradient.]

The second mechanical gap is *60.77% larger*. Both gaps are small. Each object's full response remains close to one. The calculation concerns translation of the whole wave. Tracking a peak in a movie would ask a different question.

#plate("slopes")

#align(center)[#block(fill:light,inset:(x:35pt,y:9pt),radius:3pt)[#text(size:20pt,fill:blue)[$ K = (dif (E B))/(dif E) $]]]

The left curve gives half the source moment. Its slope is the clock coefficient $K$. Dividing its height by energy $E$ gives the mechanical coefficient $B$ on the right. A and C share a slope. They sit at different heights. In this family *every distinct pair* matched in this way differs mechanically.

#refs[#pick(research+"clock_mechanics.md")[Derivation and classification] #h(1fr) #pick(research+"crossed_findings.md")[Tests with and without self-fields]]

#pagebreak()
#topic("07    /    THE LONG ECHO")[When does a common spacetime emerge?]

This time we stretched the recorded environment in space as well as time. We kept each clock at its original size. We also lengthened the signal journey to cover comparable stages of the history.

An observer sends a pulse to an ideal relay and times the echo. Half the elapsed clock reading gives a radar distance in units with signal speed one. We compare the first and last of three early distances.

#plate("common")

#data((1fr,1.65fr,1.3fr),
  [Stretch],[Ordinary RMS, ppm],[Radar growth],
  [16×],[0.452574],[+2.117800%],
  [32×],[0.107778],[+2.117784%],
  [64×],[0.027296],[+2.117780%],
  [128×],[0.006945],[+2.117779%])

The local clocks became harder to tell apart. The echo still changed by about the same fraction. This comparison uses the root mean square of 29 calibrated interval readings. The signed peak on page 4 answers a different question.

#small[We prescribed the field. The local periodic detector region has length 96. The long signal travels on the extended prescribed path. At 128× doubling the local region gives 0.006922 ppm. At 32× the separate whole-ring calculation gives 0.108817 ppm. The table includes a mesh extrapolation. Extra digits identify the run.]

#refs[#pick(research+"scale_replay.md")[Instrument and alignment] #h(1fr) #pick(research+"common_findings.md")[Sensitivity to detector size]]

#pagebreak()
#topic("08    /    THE LESSON")[What have we actually learned?]

#lead[An ideal point clock has no width. For the waves we studied, we can calculate the first price of giving a clock some width.]

A single spatial moment appears in the response to a force and in the clock rate. A derivative separates the two readings. We can use that distinction to choose two clocks that suppress one disagreement even as the other grows.

== Where we were wrong
*Slow down the environment.* We expected +0.258 ppm. At 64× the largest departure was −194.46 ppm. Variation across space was still there.

*Stretch the spatial pattern.* We then expected −48.38 ppm when we doubled the spatial scale of the slow experiment. The equilibrium peak was +54.57 ppm. Even at fixed cycle 38 the reading became +10.04 ppm. At the original scale, a local approximation missed whole bands of the field sampled by the clocks. The full spatial response recovered the sign change.

*Infer motion from agreement about time.* The two measurements use different operations on the source. By the time we ran the mechanical check we had a prediction for the larger gap. The intuitive shortcut failed.

*Call a ratio near eight a cubic law.* After removing a possible fourth-order term, two matched records gave a norm ratio of 7.991. Their signed similarity was −0.045, where a common shape would give +1. Sixteen intervals changed sign. Detector sensitivity eventually exceeded the signal.

== The boundary of the result

The mathematical claims concern selected classical waves on a line. The numerical results support them in specific regimes. A common local time in a prescribed field leaves open how a physical source would create that field. We have no demonstration here for three-dimensional matter, quantum clocks or a computational origin of the equations.

#call[Every measurement of spacetime is made with something that exists within spacetime. How much can we learn about the universe by understanding the instruments with which we measure it?]

#refs[#pick(kit+"record.md")[Evidence including the misses] #h(1fr) #pick(research+"clock_review.md")[Questions for an independent reviewer]]

#pagebreak()
#topic("MATHEMATICS    /    I")[From a wave to a response]
#set text(size:13.2pt)
#set par(leading:7.8pt,spacing:13.5pt)
For $0 < a < pi/2$ write $s=sin a$, $omega=cos a$. In the sign convention of page 3 take the rest solution
$ u = (s e^(-i omega t))/(cosh(s x - i a/2)), quad v = (s e^(-i omega t))/(cosh(s x + i a/2)). $
The charge density is $abs(u)^2+abs(v)^2$. Its integral is $Q=4a$. Rest energy $E=4 sin a$ obeys $dif E/dif Q=omega$. At the common symmetry centre the ideal reading is $y=-partial_t arg(u+v)/omega$ with phase unwrapped.

== The stationary moment

The source conjugate to a change in unit mass is
$ j=2 op("Re")(u^* v) = partial_x^2 ln[cosh(2 s x)+cos a]. $
Its integral is $E$. Subtract $2 s abs(x)-ln 2$ from the logarithm before integrating twice by parts. The distributional second derivative of that subtracted term is supported at zero. Its second moment vanishes. On the positive half-line expand the decaying remainder in powers of $e^(-2s x)$. The integrated terms are absolutely summable.
$ I_2=integral x^2 j(x) dif x = 4/s sum_(n=1)^infinity ((-1)^(n+1) cos(n a))/n^2 = (pi^2/3-a^2)/s. $

== Fixed centre and fixed charge

For a smooth stationary family in an applied mass perturbation $epsilon w(x)$, the constrained energy variation at fixed charge leaves the explicit overlap $integral j w dif x$. Differentiate this integral along the family and divide by $omega$ to obtain fractional clock response. Interchanging the two derivatives requires a common energy, fixed reference and consistent boundary work.

With $w=x^2/2$ the response is $K=(dif I_2/dif Q)/(2 omega)$. For a static cosine, keep $k$ fixed when differentiating the full transform,
$ cal(S)_a(k)=2 pi k (cosh(a z))/(sinh(pi z)), quad z=k/(2 sin a), quad
chi_a(0,k)=(partial_a cal(S)_a(k))/(4 cos a). $
The continuous limit gives $chi_a(0,0)=1$. For A and B the two static responses also coincide near $k=0.570295894584$, at a common value near 1.23211. Both clocks are sensitive there.

#refs[#pick(research+"moment_response.md")[Contour derivation] #h(1fr) #pick(research+"form_history.md")[Full-spectrum replay]]

#pagebreak()
#topic("MATHEMATICS    /    II")[Why a match must split in motion]

Suppose the translating inertia of an isolated stress-balanced object is $E$. The force at first order in a weak scale field is the negative overlap of its gradient with $j$. For an even source choose the even part of the gradient to be $g_0 cosh(x/L)$. The force divided by $-g_0 E$ is
$ R_L=1/E integral j(x) cosh(x/L) dif x=1+B/L^2+O(L^(-4)), quad B=I_2/(2E). $

The static clock probe weights the field itself. The force probe weights the gradient. Keep the centre and source identical. With $omega=dif E/dif Q$ this yields
$ K = (dif (E B))/(dif E) = B+ tan(a) B'(a), quad
 B=(pi^2/3-a^2)/(8 sin^2 a). $
The full force integral is $pi z cos(a z)/sin(pi z)$ with $z=1/(2L sin a)<1$. This calculation concerns the translational degree of freedom in the weak incident field. Changing the inertia, source, stress balance or boundary conditions requires a new comparison.

== Two partners and no third

$B$ decreases strictly because its positive numerator decreases and its denominator increases. Write $P=pi^2/3$, $g=a/(2 sin(2a))$ and $K=-B-g$. Then $(ln g)'' =4/sin^2(2a)-1/a^2 > 0$, so $g''>0$. Direct differentiation gives
$ 8 B'' = (-2+8a cot a+(P-a^2)(2+6 cot^2 a))/sin^2 a. $
For $a <= pi/4$ this is positive. Above $pi/4$, $B'' >= -1/2$ while $g''=g(4+8cot^2(2a)-4cot(2a)/a) >= 4g >= 2a$. Thus $K''<0$ throughout. Since $K$ diverges to minus infinity at each endpoint, it has a unique maximum. Every lower level occurs twice.

== How preparation spoils the match

At a distinct match the slopes of $K$ have opposite signs. Adding charge $h$ to both preparations shifts each angle by $h/4$. The derivative of the second-minus-first difference is $[K'(a_2)-K'(a_1)]/4 < 0$. For A and C it is approximately $-2.04647525$. The charges stay fixed during a run. At any small, fixed, nonzero preparation error a quadratic term can overtake a quartic one as the drive gets slower.

#refs[#pick(research+"clock_mechanics.md")[Full proof] #h(1fr) #pick(research+"turn_review_results.json")[Independent derivative calculation]]

#pagebreak()
#topic("MATHEMATICS    /    III")[From space to time]

Take $sigma=ln m$, $p=t+x$, $q=t-x$ and
$ dif s^2=e^(2 sigma) dif p dif q, quad cal(R)=2e^(-2 sigma)(partial_x^2-partial_t^2)sigma. $
If $2 sigma=F(p)+G(q)$, choose $U'=e^F$ and $V'=e^G$. In the equations on page 3, substitute $u=sqrt(V')u_0(U,V)$ and $v=sqrt(U')v_0(U,V)$, with the old solution written in null coordinates. In each equation all terms acquire the same factor. The metric becomes $dif U dif V$. With equal functions, aligned primitives and transformed initial profiles, the symmetry centre stays fixed. Both normalised rates there equal $m(t,0)$ exactly.

== The regular forced solution

Take an even drive $sigma=epsilon cos(nu t) cos(k x)$. Use the decaying fixed-charge forced solution. The proof in the linked appendix uses phase-rate variables, so a constant phase contributes no spurious pole. Parity fixes translation. The charge row fixes the remaining frequency freedom since $dif Q/dif omega=-4/s$.

With spatial weight $e^(eta x)$ on the positive half-line, $0<eta<s$, the bounded inverse at zero gives a local Neumann series in $nu^2$. The cosine forcing is analytic in $k^2$ for $abs(k)<s-eta$. The sufficient frequency radius depends on an inverse norm. Its numerical value remains uncertified.

The exact diagonal $nu=k$ and the static derivative fix the leading difference $Delta K (nu^2-k^2)$. In the weak, smooth limit the local fractional discrepancy is $Delta K cal(R)/2$ to this order. A released clock can carry additional excitations.

== The second curve

For exact matching write $Delta chi=(nu^2-k^2)[T nu^2-J k^2+O((nu^2+k^2)^2)]$. The measured coefficients are $T approx 39.02501904$ and $J approx 2.76041878$. Put $r=nu/k$ and $z=k^2$. The analytic extension after division by $k^4(r^2-1)$ has value $T r^2-J$ at $z=0$.

Assume $T != 0$, $J/T > 0$ and $J/T != 1$. The positive root $r_0=sqrt(J/T)$ is simple. The implicit function theorem supplies a local curve $r(z)$. Truncation after degree $n$ gives $Delta chi=O(k^(2n+6))$. Exact leading order requires a nonzero first omitted coefficient. The argument concerns weak monochromatic drives and exact tuning.

#refs[#pick(research+"analytic_response.md")[Operator, weighted inverse and proof] #h(1fr) #pick(research+"clock_digits.md")[Precision tests]]

#pagebreak()
#topic("RESEARCH RECORD    /    CONTRIBUTIONS")[Who did the work?]

*Martin Hajduch* founded Relative Infinity and originated its physical proposal. He directed the research, kept asking what an observer inside the system could establish, brought in mathematical proposals, challenged the results and shaped the story of this paper.

*OpenAI Codex*, called Astra in the research conversation, contributed to the mathematics, experiment design, implementation, numerical analysis, literature comparison and writing. AI-assisted conjectures also failed. We kept the misses. Martin selected the AI-generated cover. The six scientific figures come from the stated equations and archived calculations. The Relative Infinity Project provides the software.

This work grew out of the exchange between us. We cannot assign reliable percentages of the ideas. Separate calculations can share an error. This article awaits independent mathematical review and replication.

== Where this sits in earlier work

#pick("https://arxiv.org/abs/1312.1019")[Contreras, Pelinovsky & Shimabukuro] study stability of the massive Thirring solitary waves. We adopt an established wave family and specify a phase detector.

#pick("https://arxiv.org/abs/1711.11320")[Rätzel et al.] model gravity and acceleration in finite resonators. #pick("https://arxiv.org/abs/2204.07869")[Bravo, Rätzel & Fuentes] study extended light clocks. Our calculation uses a classical solitary wave, with a different measurement and background.

#pick("https://arxiv.org/abs/1405.5077")[Harte] develops multipole methods for extended bodies. Our question is how a force moment connects to a clock derivative on one constrained family. The literature comparison establishes context and leaves priority open.

== Reproduction and review

Download the #pick(download+"Extended-Clocks.zip")[reader’s kit] and open the extracted folder. In that folder run the following with Python 3.10 or later.

#block(width:100%,fill:light,inset:9pt)[#text(size:11pt)[#raw("python3 -S verify.py --source reports\npython3 -S figures.py",block:true)]]

These commands check the profiles and force contrasts, read the archived comparisons and redraw the six figures. They leave the full field histories unchanged.

The #pick(kit+"record.md")[prediction ledger] distinguishes earlier observations from forecasts, with original revision IDs, failed precision checks, later outcomes and links to the solvers. The #pick(research+"clock_review.md")[review guide] identifies assumptions that could change the result. The historical comparison with relativity remains open.

#refs[#pick(base+"/releases/tag/v2026.12.24")[Relative Infinity   /   24 December 2026] #h(1fr) #pick(base+"/issues/new?template=extended-clocks.md")[Submit a mathematical review]]
