#set document(title: "The Vanishing Signal", author: "Relative Infinity research programme",
  description: "What must an observer remember when the evidence disappears?")
#let ink = rgb("#0c2137")
#let sea = rgb("#006873")
#let orange = rgb("#a34812")
#let mist = rgb("#e9f4f4")
#let dim = rgb("#425970")
#let rule = rgb("#c0d0da")
#let sans = "DejaVu Sans"
#let home = "https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.31/"
#let article = home+"repo/publication/vanishing-signal/"
#let lab = home+"synthesis/consolidation/world/relational/observer/"
#let small(body, color: dim) = text(font:sans, size:8.6pt, fill:color,body)
#let tag(body, color: sea) = text(font:sans, weight:"bold", size:8.7pt, fill:color, tracking:0.72pt,body)
#let url(where,body) = link(where,text(fill:sea,weight:"bold",body))
#let play = "https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.31/Keep-the-Signal.html"
#let hair() = line(length:100%,stroke:0.55pt+rule)
#set page(paper:"a4",margin:(x:0mm,top:0mm,bottom:15mm))
#set text(font:"Libertinus Serif",size:13pt,fill:ink,lang:"en")
#set par(leading:.60em,spacing:.80em)
#let top(n,kicker,title) = block(above:0pt,below:12pt)[
  #tag([#n  /  #kicker],color:orange)
  #v(3mm)
  #text(26pt,weight:"bold",tracking:-0.3pt)[#title]
]
#let sub(body) = block(above:11pt,below:5pt,text(15.3pt,weight:"bold",fill:sea,body))
#let caption(body) = block(above:5pt,below:13pt)[#set par(leading:3.5pt)
  #small(body)]
#let chart(name,alt,explain) = block(above:11pt,below:9pt)[
  #image(name,width:100%,alt:alt)
  #caption(explain)
]
#let boxnote(kicker,body) = block(width:100%,inset:(x:13pt,y:11pt),radius:4pt,fill:mist,above:12pt,below:10pt)[
  #tag(kicker)#v(5pt)#body
]
#let tab(cols,..args) = block(width:100%,above:10pt,below:9pt)[
  #set text(size:9.6pt,font:sans)
  #table(columns:cols,align:(i,j)=>if i==0 {left+horizon} else {center+horizon},
    stroke:none, inset:(x:5pt,y:6pt),
    fill:(i,j)=>if j==0 {ink} else if calc.odd(j) {rgb("#e9f1f5")} else {rgb("#f3f7fa")},
    ..args)
]
#let th(s) = text(weight:"bold",fill:white,size:9pt,s)
#let endnote(s)= {v(1fr);hair();v(1pt);small(s)}
#image("cover.png",width:100%,alt:"The Vanishing Signal. A luminous wave in front of distant galaxies. Fine lines trace a woman's profile on the right.")
#v(11mm)
#block(width:100%,inset:(x:22mm))[
  #tag[PHYSICAL OBSERVERS] #h(1fr) #small[31 DECEMBER 2026]
  #v(5mm)
  #text(25pt,weight:"bold",tracking:-0.3pt)[What must an observer remember \
  when the evidence disappears?]
  #v(4mm)
  #set text(size:15.5pt)
  #set par(leading:.66em,spacing:1.04em)
  You get one photograph of 352 speedometers. Behind the panel, 352 collisions begin at the same instant. Somewhere in those moving needles is the setting of a machine. You will need it later to predict which of two targets should move.

  Would you take the picture while the needles are swinging, or wait for them to settle?

  *Take it while they are moving.* At time 10 the panel distinguishes all 353 settings in our model. At time 14 three settings give exactly the same picture. They still call for three different decisions.
]
#v(1fr)
#block(width:100%,inset:(x:22mm))[
  #hair()
  #v(2mm)
  #tag[TRY THE EXPERIMENT] #h(1fr) #url(play)[Keep the Signal ↗]
  #caption[Download the single HTML file and open it in a browser. All the readings travel with it.]
]
#set page(paper:"a4",margin:(x:22mm,top:23mm,bottom:22mm),
  header:context [#tag[RELATIVE INFINITY™] #h(1fr) #small[PHYSICAL OBSERVERS  /  31 DEC 2026]#v(2mm)#hair()],
  footer:context [#hair()#v(1mm)#small[The Vanishing Signal]#h(1fr)#small[Relative Infinity™   /   #counter(page).display("1 / 1",both:true)]])
#top("01","THE FIRST PHOTOGRAPH","Two needles tell three stories")
A moving driver meets a resting probe of equal mass. If the driver passes through the encounter, the probe ends at rest. If their relative motion reverses, the probe takes over the incoming velocity. Close to the threshold between those outcomes, a collision can last a long time.

There are 352 such pairs in parallel. Each has a slightly different threshold. A single writer prepares the probes with a common sample of the setting, called the *gain*. We keep the instrument fixed and change the gain.
#chart("velocities.svg","Velocities on two probes separate the three trials at time 10 and coincide by time 14.",
[Follow B, the blue diamond. At time 10 its first velocity is close to C’s and its second is close to A’s. The two readings together distinguish it from both neighbours.])
#tab((1.85fr,1.3fr,1.2fr,1.2fr),
th[Trial and time],th[Gain],th[Probe 173],th[Probe 174],
[A at time 10],[972/973],[0.413531],[0.000000],
[B at time 10],[990/991],[0.767018],[0.052749],
[C at time 10],[1008/1009],[0.815739],[0.390894],
[A, B, C at time 14],[Unchanged],[0.815739],[0.000000])
#sub[How far apart is far enough?]
Allow an error of up to 0.1 in either direction on each dial. Two readings more than 0.2 apart cannot be confused. At time 10, probe 173 separates A from B. Probe 174 separates B from C. The smallest guaranteed gap on the assigned dial for any neighbouring gains exceeds 0.26227. At 12 it still exceeds 0.20245.
#endnote[Readings are rounded to six decimal places before dial error. Time, velocity and position use dimensionless laboratory units. The observer has an exact clock.]
#pagebreak()
#set text(size:13.6pt)
#set par(leading:.65em,spacing:.96em)
#top("02","THE SECOND PHOTOGRAPH","Where did the difference go?")
By time 14 all 352 encounters in A have ended. The same holds for B and C. At each station the three trials have taken the same exit. The exit rule fixes the velocity at zero or at the station’s incoming speed.

*Even an infinitely precise speedometer would give no clue.* The equality follows from the mechanics of the exit. It survives when we remove every last bit of rounding from the table.

Now point the camera at the track.
#chart("positions.svg","At 14 the three trials have distinct positions at each of the two stations despite matching velocities.",
[Positions from the finer full simulation. Each row gives the location of one probe at the same laboratory time. The velocity listed above each panel is common to the three trials.])
#sub[The probe that came to rest]
Probe 174 is motionless in every trial. In C it has travelled more than a unit farther than in A. The area under its velocity curve up to time 14 is larger. The position remembers something about the journey.

A ruler could distinguish these histories. So could a camera that had kept the first photograph. Both would change what information our observer is allowed to use.
#boxnote("THE RULE OF THE EXPERIMENT")[
One panel, read once, gives the simultaneous velocities of the probes. The observer cannot see positions, the writer, trial labels or the experimenter’s log. We will now give it a small memory and count exactly how much that helps.
]
#endnote[The photographs are a way to picture a mathematical observation rule. Collecting many simultaneous readings in one moving body is a separate physical problem.]
#pagebreak()
#top("03","THE DECISION","Why one bit falls short")
A pointer inside the machine starts at −2°. Each press of *WRITE* turns it through $10w$ degrees, where $w$ is the gain. At *STOP*, the pointer’s angle determines whether a target launches. A tiny difference per press can matter after a thousand presses.

Would it launch if we stopped after 1,262 writes? What if we stopped after 1,280 instead? These are two possible stopping points for one preparation. The number of writes is separate from the time on the collision clock.
#tab((.9fr,1.5fr,1.5fr,1.4fr),
th[Trial],th[1,262 writes],th[1,280 writes],th[Answer pair],
[A],[Move],[Move],[11],
[B],[Stay],[Move],[01],
[C],[Stay],[Stay],[00])
#caption[In degrees, take the shorter circular distance between $20 n w$ and 4 after $n$ writes. Launch exactly when that distance is strictly below 10.41074°. The doubled angle comes from the two mode populations in the model.]
#sub[Two states have to fail somewhere]
At 14 every dial reads the same across the three trials. If memory has only two states, two of the trials must share one. Ask the question on which those two trials disagree. The observer sees the same panel, recalls the same memory and hears the same question. One answer must be wrong.
#sub[Three states work across the whole catalogue]
At 10, read the setting’s rank in the ordered list, starting at zero. Keep the remainder when that rank is divided by three. At 14 any two different ranks with the same remainder are at least three places apart. One of the dials still separates them by more than 0.8. The late photograph and that single remainder identify the gain together.

Try it on A, B and C. Their ranks are 172, 173 and 174. The marks to store are 1, 2 and 0 respectively. When the late panel leaves all three possible, each mark picks out exactly one.
#boxnote("WHAT TWO FIXED BITS BUY")[
They can encode the three marks needed to bridge the gap between photographs. A machine that must also track every future write without a free counter and answer at any stop up to 3,072 needs 241,169 predictive states, or 18 fixed bits.
]
#endnote[The proof uses separation at rank distance three and the order of the readings for more distant ranks. #url(lab+"calibration/snapshot.pdf")[Read the mathematical supplement ↗]]
#pagebreak()
#top("04","THE COURIER","Can a moving body remember?")
The photograph let us reason about information. Now we put the memory inside the model. Two of the probes have a pair of internal modes and their own clocks. A passing body can pick up the marks they make. It knows nothing of A, B or C.
#sub[Leave two marks]
Near time 10, each probe records whether its average velocity over a short interval falls below a cut. The cuts are 0.545 on probe 173 and 0.260 on probe 174. A low reading calls for the corresponding target to move.

The physical record is an imbalance between two mode populations. With the stipulated initial phases, the imbalance has the sign we need and the recording leaves the probe’s motion undisturbed.
#chart("timing.svg","Late and early exchanges of a pair of records with fresh carriers, on opposite sides of the collection window.",
[The upper line gives the courier time to collect the marks. On the lower line a pair of fresh states replaces the records first. The spacing is schematic.])
#sub[Change one appointment]
The courier reaches the probes after time 16. The velocities have already settled. The courier can still pick up the two imbalances and carry their effects to two targets farther down the track. Later drivers put those targets to the test.

For example, B is above the first cut and below the second. Its marks tell the first target to stay and the second to move.

Each local clock also schedules an exchange with a spare carrier. The carrier takes the old record away and leaves a ready state that signals “move”. Advance the exchanges from 33–35 to 14–16 and keep the original recording time. What instructions get through?
#endnote[The full model supplies 711 translating bodies, two internal clock coordinates, selected contacts, aligned phases and ready states. #url(lab+"snapshot-physical.md")[Inspect the apparatus ↗]]
#pagebreak()
#top("05","THE INTERVENTION","The evidence leaves early")
Read the velocities of the two targets at times 56 and 64. A moving target has velocity close to −1. A target that stays put has velocity close to zero. The same decision is required at both readings.
#chart("targets.svg","Late export gives 11, 01 and 00 for A, B and C. Early export gives 11 every time.",
[The left column comes from the gain and the two stopping points. The other columns come from target velocities in the saved integrations.])
With the records still in place at pickup, all three trials deliver the required answers. Send the marks away first and the courier delivers “move both” every time. A still succeeds. B and C fail.

The spare carriers keep the information beyond reach of this courier. Across trials the probe positions still differ. Within each trial, advancing the exchange changed the checked positions at 14 and 32 by less than $1.02 times 10^(-9)$ in the finer simulation.
#sub[Two instructive failures]
*The writer arrived late.* We first put it at −14 at time −10. It reached the probes at +4, after contact had begun. All three full trials gave 00. Starting it at −4 let the writer finish at −5. The ledger keeps all 102 initial rejections.

*The answer survived a bad reset.* A phase shift of 0.001 radians in B left both target answers correct. The probe reset error reached 0.003214. With aligned phases it stayed below $1.8 times 10^(-10)$. Testing only the answers would have missed a problem for reuse.
#endnote[The paired intervention covers three histories, two apparatus sizes, two timings and two resolutions. The physical recorder answers the two selected questions for these histories only.]
#pagebreak()
#set text(size:13.2pt)
#set par(leading:.62em,spacing:.88em)
#top("06","THE LIMITS","What can we ask of an observer?")
The panel at time 14 cannot tell three trials apart. The positions still distinguish the three histories. Neither experiment shows that information has disappeared from the complete physical state.

#boxnote("THE QUESTION TO ASK NEXT")[
If two histories look identical to an observer, which physical interaction could still tell them apart? Specify what the observer may touch and when it may do so.
]
#sub[Change what the observer knows]
Our example uses one characterized instrument. Keep every threshold within five millionths of unit gain but withhold the settings from the decoder. Two different instruments can now produce an ambiguous early reading. The table counts the possible symbols a helper who knows the gain needs to choose from. One symbol gives no extra information.
#tab((3.45fr,.61fr,.61fr,.61fr,.61fr),
th[Record available],th[10],th[12],th[14],th[20],
[Snapshot, example bank known],[1],[1],[3],[3],
[Snapshot, settings withheld],[2],[2],[3],[3],
[History, bank known],[1],[1],[1],[1],
[History, settings withheld],[2],[2],[2],[2])
A helper who knows the current gain has an advantage over a manufacturer. A permanent device label has to work before anyone knows which gain will be used. For the time-12 survey in the supplement, verifying all 496 pairs among 32 devices gives a lower bound of five bits. A survey of five well-chosen stations attains it under the stated error limits.
#sub[Follow the evidence]
#url(article+"README.md")[Illustrated article] · #url(play)[Offline experiment] · #url(article+"record.md")[Reproduction and failures] \
#url(lab+"calibration/waiting.pdf")[Mathematical paper] · #url(lab+"calibration/snapshot.pdf")[Supplement] · #url(lab+"calibration/review.md")[Review questions]

The velocity result is mathematical. The delivery apparatus is a classical simulation with deliberately selected contacts. Laboratory feasibility and independent specialist review remain open.
#v(1fr)
#hair()
#v(2mm)
#tag[CONTRIBUTIONS]
#v(2mm)
#small[Martin Hajduch founded Relative Infinity, set the research objectives, manufacturing challenge and resource comparisons, and directed the cover design. The supplied technical note and Python check credit OpenAI ChatGPT. Their answers were available before the project replay. OpenAI Codex contributed mathematical development, apparatus design, software, simulations, analysis, illustrations, writing and typesetting. The cover was created with OpenAI image generation under Hajduch’s direction. #url(lab+"snapshot-runs.md")[Research chronology ↗]]
