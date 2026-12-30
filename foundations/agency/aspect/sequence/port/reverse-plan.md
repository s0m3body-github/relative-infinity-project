# Can the direction of the same schedule determine whether identification is possible?

After the equal-load study, use the same two emitters and the same reader. Pick one of four phases uniformly. Give it the same slots in opposite chronological order in the two designs. No feedback modifications in the first n observations, adapt freely during the bridge, and only ordinary readout afterwards. Use n ordinary reports at the end for the simple reader. Every report has one return. Recording receipt itself grants no access to the emitter state.

Set D=2n. In the forward design, start with 1, 2, 4 and 8 times D consecutive opportunities for labels 0 through 3. Pad to 8D opportunities per phase or, as a second design, 12D. Read backwards, the padding repeats one of these words D times.

* For the short design use 012 repeated four times then 01010.
* For the long design use 012 repeated eight times then 013 twice and 033.

Predict a forward success tending to one for a single majority latch and reverse success tending to one half even for arbitrary adaptive readers. Check the marginal chance, exact load, gaps and every autocorrelation lag within each run. These preserve timing summaries averaged over origins. They do not preserve which specific early slots receive together.

Challenge the prediction on every phase at n = 1, 3, 5, 9, 15, 25. For the reverse order, grant a more powerful observer the delivery schedule, emitted reports, actual returns, arbitrary adaptation within the bridge, and an unlimited ordinary continuation. Lower-bound common histories by coupling conditional on the fixed type. Check against every policy on small schedules and against the fixed majority policy on the main schedule. Repeat the arithmetic at a second precision. Include an adverse control giving the experimenter repeated access to the first write of a newly initialized emitter. The single-preparation restriction matters.

**First run.** The short schedule reached exactly D for each phase. We incorrectly expected the same equality for the longer schedule. The last two symbols of its reverse padding are both 3. In forward order they extend the final burst by two, so phase 3 reaches D+2. The lower bound D still applies. Keep the inputs and expected accuracies unchanged, check all exact phase maxima, and independently propagate the decision and coupling bounds backwards.
