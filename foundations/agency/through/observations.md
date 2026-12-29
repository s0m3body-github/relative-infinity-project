# Can we see the proposed quantity in human records?

[Study](README.md) · [Plan](protocol.md) · [First reduction](throughscreen.json) · [Linkage audit](throughaudit.json) · [Optical control](throughoptics.json)

**The records below do not identify a fraction of genuinely open events.** One can compare a possible sign of reciprocal interaction with reports of experience, and separately ask how strongly a known physical stimulus affects a response. Neither archive supplies both a tagged endogenous quantum alternative and the path by which it returns. These checks constrain ways of looking for that path.

**Retrospective sensitivity.** For the 20-person state comparison, 15 signs in one direction reach the two-sided 5% threshold. Achieving 80% power requires about **79.88%** of independent untied people to share a direction. The tentative within-sedation links give only one or two such people, too few to reject even at complete agreement. See the [power calculation and limits of the score](../validation/README.md). Protocol timestamps provide no evidence of blindness on their own.

## A paired screen before awakening

[Bajwa and colleagues](https://doi.org/10.1038/s41598-025-12695-z) reported 24 experiences, 5 explicit reports of none and 23 uninformative awakenings during propofol sedation. Their complexity scores differed between waking and sedation. They did not establish reliable separation by reported experience within sedation. See also the [earlier threshold check](../reports.md). We used the raw recordings for a different, exploratory comparison. Report categories measure what could be recalled and communicated. They supply neither a calibrated level of consciousness nor grounds for assigning zero experience to an unresponsive person.

**Data and attribution.** Imad J. Bajwa, Andre S. Nilsen, René Skukies, Arnfinn Aamodt, Gernot Ernst, Johan F. Storm and Bjørn E. Juel. [OpenNeuro ds005620, release 1.0.0](https://doi.org/10.18112/openneuro.ds005620.v1.0.0). The [archive README](https://github.com/OpenNeuroDatasets/ds005620/blob/1.0.0/README.txt) specifies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), while the JSON metadata says CC0. We give attribution and describe the transformations here. Public outputs contain aggregate results, the source index and reproduction code. The underlying EEG windows stay in the source archive and the computational input store.

### What the score tests

We asked whether recent changes in one scalp lead predict the direction of change in another beyond that lead's own recent history. The [fixed protocol](protocol.md) specified F3−F4 and P3−P4, seconds 35–55 and no visual selection. Fit a binary predictor on one half and score on the other, then reverse roles. The baseline uses the last two signs of the target lead. The augmented forecast adds the last sign of the other lead. Add one half-count to each outcome within each history. For each direction calculate

$$
g=\operatorname{mean}\log_2\frac{P_{\rm augmented}(y)}{P_{\rm own}(y)},
\qquad s=\min_{\rm directions}(g-g_{\rm shifted}).
$$

The shift rotates the other lead forward by one quarter of a half, rounded down in samples. Signs come from differences of adjacent 20 ms bipolar averages. The 40 ms version was fixed as a sensitivity check. The units are bits of prediction gain per scored sign. Scores can be negative. The two time scales have different physical durations per sign.

This is a finite held-out prediction score related to [Schreiber's information transfer measure](https://doi.org/10.1103/PhysRevLett.85.461). It cannot distinguish reciprocal neural signals from common input, sensor mixing, eye movements, muscle activity, finite-band filtering or other [connectivity pitfalls](https://doi.org/10.3389/fnsys.2015.00175). The shift is a control for temporal alignment. It cannot remove all common drivers. No independent component cleaning or clinical validation was attempted.

**Counterexample.** Two separate outputs receive the same deterministic upstream pairs. First emit $(u,v)$ and next $(v,u)$ from two delay lines, with no connection between the outputs. The [test tape](screen.py) uses parity of the bit counts of $i$ and $\lfloor i/3\rfloor$. It produced **+0.13605** bits per sign even after the shift correction. Actual conditional openness and reciprocal causal influence are both zero. This falsifies using s by itself to count unfiltered quantum events.

### State comparison

All twenty included participants had waking eyes-closed (EC), eyes-open (EO) and valid pre-awakening data. We averaged available recordings within person and state, giving each person one vote. The 51 pre-awakening recordings (sed2) correspond to one fewer file than the 52 attempted awakenings. The earlier sedation control (sed) supplied 52 usable recordings after one short file and one flat channel. Controls and pre-awakening files do not always have matching run sets.

| Contrast | Positive differences | Median difference | Two-sided sign p |
|---|---:|---:|---:|
| EC minus pre-awakening, 20 ms primary | 14/20 | +0.003068 | 0.1153 |
| EC minus earlier sedation, 20 ms | 13/20 | +0.004140 | 0.2632 |
| EC minus pre-awakening, 40 ms | 12/20 | +0.003906 | 0.5034 |
| EO minus EC, 20 ms | 5/20 | −0.004179 | 0.0414 |
| EO minus EC, 40 ms | 4/20 | −0.013822 | 0.0118 |

Use the exact binomial sign tail under independent equiprobable signs, excluding exact ties. These are exploratory unadjusted tails across several contrasts. The primary ordering is uncertain. Even the two waking conditions shifted the score. Univariate sign entropy was higher in EC than before awakening for 10/20 participants at 20 ms. The two raw directions gave 9/20 and 17/20. We retained the minimum of the two adjusted gains as planned.

### Experience comparison and missing records

**No verified trial key.** The [authors' plotting code](https://github.com/SugarLab/Anesthesia_PCI_Cont/blob/c3181cffdad638b88c0be249e6fbc692c2b8a01c/Anesthesia%20script%20scores/Plots/CZ_average_PSD_experience_vs_no.py) has five filenames in a list for a no-experience plot and 23 in a commented comparison list. We conditionally interpret the latter as positive reports. The study supplement's [Fig. S3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12460656/#Sec16) shows trajectories without a full subject/run key. The filenames refer to processed sed files. Extending labels to sed2 assumes corresponding run numbers identify the same awakening. We never code an unlisted run as a report of none.

| Conditional linkage at 20 ms | Positive / negative labels | People contributing both | Within-person positive differences | Pooled pair ranking |
|---|---:|---:|---:|---:|
| Same usable run sets | 20 / 4 | 1 | 1/1 | 0.5875 |
| Same original run sets and attempt counts | 22 / 5 | 2 | 2/2 | 0.5818 |

The first linkage dropped a valid pre-awakening comparison because a lead was flat in the **earlier control**. The [subsequent audit](audit-plan.md) checked run sets before quality exclusions, still requiring complete usable sed2 data. Both linkages happen to retain 17 participants, with different membership. For the second, the two differences were +0.000975 and +0.007398 (sign p = 0.5). At 40 ms one was negative and one positive. Pooled ranking is the fraction of all positive–negative pairs in order with half credit for ties. It includes comparisons between people and gives repeated recordings extra weight.

Even assuming the script is otherwise correct, one positive report is missing. In the audited linkage we tried it in each of 20 unassigned positions, also allowing it outside the eligible set. The 20 ms paired median ranges from −0.000155 to +0.004186. The sign itself is unresolved. The [second implementation](audit.py) rebuilt the changes from the exact integer values of the binary32 fields in 144 distinct windows and rescored forecasts per sample. The largest numerical discrepancy in directional gains was $3.82\times10^{-16}$. This checks arithmetic, leaving the linkage and selection uncertainty intact.

## A separate test at the input

[Tinsley et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4960318/) report mean timing accuracy $0.516\pm0.010$ (SEM, $p=0.0545$) in 2,420 selected single-photon events from 30,767 trials. See [the methodological challenge](https://arxiv.org/abs/1707.09341). The interval was chosen **pseudorandomly**. The photon source and the timing assignment answer different physical questions.

Suppose two intervals are equally likely and the observer has a stable mixture of four deterministic responses independent of the assignment. Let i and r be the fractions that follow and reverse the timing respectively. The others always pick one interval. Accuracy is $p=(1+i-r)/2$. The fraction that would change answer under a timing swap satisfies

$$
 |2p-1|\le i+r\le1 .
$$

Treating the reported mean as an exact hypothetical probability, [two response laws](throughoptics.json) both give 51.6% in each interval. One follows the timing 3.2% of the time and otherwise uses balanced constants. The other follows it 51.6% and reverses it 48.4% of the time. The latter responds to the timing on **every** trial. Their visible symmetric channels carry about 0.000739 bits of mutual information each. At chance the allowed interval is zero to one. The published uncertainty readily accommodates chance. The 3.2% endpoint depends on treating the central value as exact. A defensible lower confidence limit here can be zero. No trial-level reanalysis, tagged internal quantum decision or closed return has been established here.

The priority for an empirical replication is an independent, complete report key and enough within-person transitions to ask a report question. A controlled source and path intervention would still be needed to ask the separate transmission question.
