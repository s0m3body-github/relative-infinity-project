#set document(title: "Hajduch’s universe — Particle Love", author: "Relative Infinity Project", date: datetime(year: 2026, month: 12, day: 20))
#let ink = rgb("#121d35")
#let teal = rgb("#00685f")
#let clay = rgb("#a73919")
#let pale = rgb("#e3f3ef")
#let rule = rgb("#c0ced4")
#let sans = "Noto Sans"
#let serif = "Noto Serif"
#let base = "https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/quantum/particle_love/"
#let tag(body) = text(font: sans, size: 9pt, fill: teal, weight: "bold", tracking: .7pt, body)
#let head(body) = block(above: 17pt, below: 11pt)[#text(font: sans, size: 14pt, weight: "bold", fill: teal, body)]
#let title(body) = block(above: 10pt, below: 15pt)[#text(font: serif, size: 25pt, tracking: -.5pt, weight: "bold", body)]
#let small(body) = text(font: sans, size: 9.5pt, fill: ink, body)
#let callout(body) = block(width: 100%, fill: pale, inset: (x: 13pt, y: 10pt), radius: 3pt)[#body]
#let ref(url, body) = link(url)[#text(font: sans, weight: "bold", fill: teal)[#underline(offset: 2pt)[#body]]]
#set page(paper: "a4", margin: (x: 19mm, top: 21mm, bottom: 20mm),
  header: context [
    #tag[HAJDUCH’S UNIVERSE] #h(1fr) #tag[RELATIVE INFINITY PROJECT]
    #v(3pt)
    #line(length: 100%, stroke: .65pt + teal)
  ],
  footer: context [
    #line(length: 100%, stroke: .55pt + rule)
    #v(1pt)
    #small[Particle Love    /    20 December 2026 #h(1fr) #ref(base+"README.md")[Article]   ·   #ref(base+"methods.md")[Sources and code] #h(15pt) #counter(page).display("1 / 1", both: true)]
  ])
#set text(font: serif, size: 12pt, fill: ink, lang: "en")
#set par(leading: .69em, spacing: 1.08em)

#text(size: 43pt, weight: "bold", tracking: -1pt)[Particle Love]
#v(-4pt)
#text(size: 16pt, fill: teal)[How much independence can two particles retain #linebreak() and still behave as one?]

#image("dancers.png", width: 100%, alt: "Two dancers in separate pools of light reach towards each other.")

#head[Can two particles dance together simply because #linebreak() they hear the same music?]

Two dancers learn the same two songs. They rehearse together. Then they go to separate rooms, each with a copy of both recordings.

If they agreed yesterday to dance to the first song, we know how they stay in step today. Now let one dancer choose the song at the last possible moment. How does the other know which one to play?

#head[What remains after two particles part?]

In Hajduch’s universe, physical events happen whether anyone watches or not. An observer gets a record of some of those events. Could two different accounts of what happened give the observer the same answer?

We gave each end of a simulated pair the same two random directions in three dimensions. Each detector has an arrow of its own. A direction that points into the forward half of the detector’s sphere gives a plus. The other half gives a minus.

#v(1fr)
#callout[*Try it twice.* Give one detector the choice of direction, then replay exactly the same pair with the other detector choosing. Which answers change?]

#pagebreak()
#tag[01   /   THE COMPUTER REPLAY]
#title[Two ways to get the same score]

Each detector would prefer the direction that lines up most closely with its arrow, either along it or directly against it. We let one detector choose for both. Then we give that role to the other detector, keeping the directions and the detector settings fixed.

#image("replay.svg", width: 100%, alt: "Replaying an example changes plus plus into minus minus, preserving the product. Across the simulation 28.56 percent of pairs change at least one sign.")
#v(2pt)
#small[The brighter arrow is the choice. One candidate points along A and the other points opposite B. Both signs flip, so their product stays the same. The figures below the example refer to all simulated pairs.]

#head[Which answer changed?]

We score a pair by multiplying its two signs. Matching signs score +1. Opposite signs score −1. Averaging the scores gives the correlation.

The selected direction changed in *43.39%* of the replays. In some of those cases, both directions gave the same signs. At least one sign changed in *28.56%* of all pairs. The difference between the average products was only +0.000097, with a simulation standard error of 0.000344 across eight independent blocks.

We can make this comparison because the computer can reuse the same hidden inputs. An actual pair leaves one set of records. Changing the chooser in software tells us nothing about which detector acts first in nature.

#v(1fr)
#callout[#tag[WHY THE AVERAGES AGREE] #linebreak()
In three dimensions the larger of two absolute projections has density 2x on the unit interval. The resulting mean sign product is the cosine of the angle between the detectors. It is the same whichever end chooses. We use the convention that parallel detectors agree. #ref(base+"methods.md")[See the derivation.]]

#pagebreak()
#tag[02   /   THE TRAPPED IONS]
#title[How far can we turn the dial down?]

At zero the pair always uses the first direction. At one both ends always use the selected direction. Halfway, a coin toss picks the rule for each trial. The two ends share their initial directions even at zero.

#ref("https://arxiv.org/pdf/1612.01618#page=4")[Tan and colleagues] varied the number of settings in a chain of measurements on trapped ions. Each reading sums the probabilities of breaking a specified pattern of answers. We used one dial for their three series and fitted a separate contrast for each series.
#v(2pt)
#image("fits.svg", width: 100%, alt: "Fitted ranges for all three error assumptions with all data and the short chains alone.")
#v(2pt)
#small[Only the final tenth of the dial is shown. The lines show how far we can turn it down at a chosen cost in fit. They carry no assigned confidence level. With the strongest assumed error correlation, even the best overall fit is poor.]

#head[Where agreement ends]

All three fits using the 33 readings put the dial at one. Using only the short chains and assuming independent errors, our predictions for the longer chains match the quantum calculation. Both share a problem. In one series, staying within twice each plotted error requires a contrast of at least 0.98055 at 14 settings and at most 0.97983 at 11. We kept both readings.

#head[Who picks the song?]

The #ref("https://arxiv.org/pdf/quant-ph/0507120#page=5")[choice method] of Degorre, Laplante and Roland needs just one bit to tell the other end which direction won. The ions were measured sequentially. In the separate #ref("https://arxiv.org/pdf/1508.05949#page=3")[Delft experiment], the distance and timing rule out an ordinary signal carrying that choice. The physical mechanism remains open.

#v(1fr)
#callout[_The dancers already know both songs. What, if anything, lets them share a choice they hadn’t made when they parted?_]
