# Can the same four stations cover every boost direction?

[Rate and assumptions](rate.md) · [Trial score](readout.md) · [Exact certificate and challenges](rectangle.py) · [Evidence](rectangle.json) · [Tests](test_rectangle.py)

**Two assignments of roles to four fixed sites suffice for the timing and light-cone conditions below.** Put the early pair at one end of a long rectangle. Repeat with the early pair at the other end. The important change is where a receiver could assemble a triple. It can sit beyond the short side of the rectangle.

This is a kinematic alternative to the eight rotated squares in [Bancal et al., Appendix E](https://arxiv.org/pdf/1110.3795#page=11). Their construction is a sufficient example. We know of no requirement to use eight. No claim of priority, apparatus feasibility or experimental exclusion follows.

## One rectangle

Measure lengths in short sides $h$, times in $h/c$. Use a common inertial lab frame. A station event may be anywhere within $9/50$ of its scheduled time. Positions and receiver deadlines here are exact.

~~~text
first assignment                          second assignment

ABC receiver (0,4)                                     (6,4) ABC receiver
      B (0,1) ------------------ A (6,1)    A (0,1) -------- B (6,1)
      C (0,0) ------------------ D (6,0)    D (0,0) -------- C (6,0)
BCD receiver (0,-3)                                   (6,-3) BCD receiver
~~~

Schedule A and D at zero. The late schedules range from $7/5$ to $14/5$. Use both ends of this interval to check that either late order is available. The receivers refer to possible records at time 7 in the four-event comparison. The [game](readout.md#convert-the-witness-into-a-win) actually samples ABD or ACD. It never requires the experimenter to see both late answers on a trial.

**Earlier and later.** Write $u,v$ for the components of the preferred frame velocity along the long and short sides in units of $c$. The relevant time ordering is that of $t-ux-vy$, with the same positive Lorentz factor removed. Choose the first assignment for $u\ge0$. Every late event follows either early event by at least

$$
7/5-2(9/50)+6u-|v|\ \ge\ 1/25.
$$

B and C have the same $x$. Assigning them opposite ends of the late interval gives either order with at least the same margin. The normal velocity component drops out. Reflection replaces $u$ by $-u$ in the second assignment. Run both without knowing the sign. This requires a fixed preferred inertial frame over both series and a fixed lab orientation in that frame. A terrestrial proposal must account for rotation and motion over its actual run.

**Receiving three records.** For ABC the latest possible arrivals at $(0,4)$ along direct light paths are

$$
9/50+\sqrt{45},\qquad 14/5+9/50+3,\qquad 14/5+9/50+4.
$$

All are below 7. The earliest arrival from D is $\sqrt{52}-9/50>7$. Reflection about the horizontal midline gives the BCD receiver. These bounds hold throughout the interval, including the hypothetical times of equal preferred-frame time. Straight-line light travel establishes geometric possibility. The tightest spare time for a real arrival is only $h/(50c)$. Station delays, routing, clock errors, input choice and record formation must fit the appropriate budgets.

**Why exchange ends?** For a *fixed* assignment and fixed events, requiring B to follow A in every inertial frame puts B in A’s causal future. Every point receiving B then lies in A’s causal future too. That contradicts the BCD receiver condition. Thus two suffice and one cannot work for this particular all-frame ordering requirement. This argument leaves open other tests with different premises.

## What the proof leaves to experiment

* The equations give a range of times containing both preferred-frame orderings. They do not identify separated B and C events for a particular unknown speed. To use the skipped-station protocol, the two observed triples must represent one common hypothetical experiment with isolated late stations. See [Bancal et al., Appendices D–E](https://arxiv.org/pdf/1110.3795#page=9). Assume no advance information about the omitted measurement and justify transport of each retained marginal to the relevant timing. A device that changes its answers with local storage time can invalidate pooling. The geometry supplies no such invariance.
* Keep all settings free and preserve the [conditional score bound](readout.md#convert-the-witness-into-a-win) given the previous history. Under the null at least one assignment is covered. Require **both** to reject, so the false positive rate is at most that of the covered test. At the 92% visibility, 99% efficiency target, 24,115 wins in 30,000 trials per assignment gives size at most 4.895% and joint power at least 81.31%. The latter uses a union bound on the two miss probabilities assuming independent target trials within each series. Separate matched performance is required at both ends.
* All [power and rate comparisons](rate.md) are conditional. The long side costs six times the short separation, the sites need role switching and there are two possible receiver locations at each end. The square can still be preferable on a lossy network. The targets concern a class of finite-speed completions, leaving the ontology of a preferred present undecided.

## Checks that can fail

Rational comparisons of squared intervals give a minimum signed margin of $401/2500$ in squared units. Direct checks of 256 station-to-receiver intervals at the time corners and 40,970 sampled boost checks agree. Keeping only the first orientation failed 11,771 of the sampled negative-side checks. Those counts describe the grid, with no assumed distribution of frames. Holding receiver times fixed, width five lets the omitted record arrive too early and width seven delays a needed record. At a timing allowance of $1/5$ the strict receipt test fails at equality. These are controls on this schedule.

~~~sh
python3 -m unittest repo.publication.diligence.papers.test_rectangle
python3 -m repo.publication.diligence.papers.rectangle
~~~
