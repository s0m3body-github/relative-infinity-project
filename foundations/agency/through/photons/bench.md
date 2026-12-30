# Can a new optical reading change a later action?

[Earlier light measurements](README.md) · [Log reader](bench.py) · [Counterexamples](test_bench.py) · [What openness means](../../aspect/individual.md)

**Bench proposal. No hardware run or animal experiment has taken place.** A tabletop feedback loop can establish how often changing a sensor input would change the next physical output. It cannot certify that the universe had no prior answer. It also cannot realize the [four separated stations](../../../../repo/publication/diligence/papers/tolerance.md).

## Start with no participants

A reader acquires two binary candidates in separate exposures inside an opaque box. A hidden fair selector chooses one after both exposures close. Only the chosen bit crosses to the controller, at a fixed deadline. The controller drives one of two enclosed indicator lights. A separate light sensor writes the observed side to a latch. After clearing the incoming bit and the first driver, the latch alone controls the next action, selecting which input window the apparatus samples next. Log that switch electrically. Use a separate recorder for the exposure triggers, selection, output, latch and final switch.

Freeze four groups of 1,024 trials before collecting results. Interleave them in concealed random order. Keep the acquisition electronics active on every trial, including unused exposures. Use a separate, independently prepared selector per trial. Never give the controller the selector, the unused value, timestamps or a mode label. Implement controls by switching physical inputs.

| Group | Input candidates | Action and return | Expected signed score with independent fair bits and ideal copying |
|---|---|---|---:|
| Live | Both acquired after the start pulse | Chosen side, actual return | 1/2 |
| Stored | Unused pairs on a tape captured before the run | Same wiring | 1/2 |
| Filter | Live | Replace the chosen side by an independent tape bit before driving | 0 |
| Cut | Live | Drive normally, substitute a matched independent bit at the latch input | 0 |

All four final switches can be 50/50. In the cut group the outward action should still score $1/2$. Add a deliberate bypass straight from the cue to the final switch. It can counterfeit the live score even with a severed return. Check the physical path, compare the latch and final switch, and vary their delay before interpreting any result. Identical ordinary data from the live and stored groups are an expected limitation of the experiment.

## What one observed action can establish

Let the candidates be $x_0,x_1$, the selected cue $z$ and the final side $Y$. Fix the apparatus, history and other influences at selection. Assume only the cue can carry information about the selector to the output. Write $Y(0),Y(1)$ for responses to the two possible cue values. Score

$$
S=1_{\{x_0\ne x_1\}}(2\,1_{\{Y=z\}}-1).
$$

Averaging over the independent selector gives $1_{\{x_0\ne x_1\}}[Y(1)-Y(0)]$. Its absolute value is exactly the indicator that selecting the other candidate would have changed the outcome. Opposite effects can cancel in the mean. With stochastic responses the same argument applies to conditional response probabilities and bounds the disagreement in any coupling of the two potential responses.

The log reader reports a simultaneous 99% lower confidence bound per group on the average of these conditional disagreement probabilities,

$$
\left[|\bar S|-\sqrt{2\log(8/0.01)/1024}\right]_+ .
$$

Condition on the past and candidates before each fresh fair selection. The centered score is a martingale difference of conditional range at most two. Apply Hoeffding's exponential bound for both signs and add the four error probabilities. This covers the four final scores at fixed sample size. Outward scores are diagnostics. At exactly $1/2$ the lower bound exceeds 35%. A zero bound cannot establish that an input was ignored. The interpretation concerns a switch between the two available readings. Calling it a redraw of photon noise would additionally require independent draws under the same physical preparation.

## Cost and acquisition gates

Proposed spending limits in euros, assuming an existing computer, tools and unpaid assembly. These are allowances, with no purchases authorized or made.

| Item | Cap |
|---|---:|
| [Raspberry Pi host](https://www.welectron.com/Raspberry-Pi-5-4-GB-Official-Black-Kit), storage, power and cables | 300 |
| [Global shutter camera](https://www.welectron.com/Official-Raspberry-Pi-Global-Shutter-Camera), [lens](https://www.welectron.com/Official-Raspberry-Pi-6mm-Wide-Angle-Lens-CS-Mount), diffuse source and opaque box | 200 |
| [Trigger and controller boards](https://www.welectron.com/Raspberry-Pi-Pico-2), two sensors, latch and switches | 200 |
| Independent timing capture, wiring and mounting | 300 |
| Shipping, tax differences and spares | 200 |
| **Maximum proposed bench spend** | **1,200** |

First use an ordinary stored pattern and check that the filter, cut and bypass are detectable. Before buying optics, confirm local stock, the [external trigger requirements](https://www.raspberrypi.com/documentation/accessories/global-shutter-camera.html) and the recorder's timing resolution. Verify exposure timing independently of software arrival. Require a common tick scale and timing margins wider than the measured uncertainty. Reject stale, duplicated, reordered or missing frames. A CSV cannot certify the clock, independence or physical isolation.

For optical runs freeze two pairs of equal-area regions in raw images, exposure and gain on calibration frames. The previous switch selects the pair to use in both candidate images, starting with pair zero. Preserve both pairs on the stored tape. Use one if the left sum exceeds the right, zero otherwise, counting ties. Keep the raw frames. Measure dark noise, saturation, intensity dependence, shared illumination drift, repeat correlations and the tie rate before the main run. [Sanguinetti et al.](https://arxiv.org/abs/1405.0435) describe the distinction between shot noise and technical noise. A working loop can pass with entirely classical noise. No claim of certified quantum randomness follows here.

Use this header, integer ticks and binary readings. Number trials consecutively from one. The stored rows refer to pre-run exposure pairs consumed in chronological order. The other rows refer to the current pair. The `sensed` field is the latch input after any substitution. The final field comes from the actual switch. Keep all trials and report any failed acquisition separately. An incomplete run cannot earn the stated bound.

~~~csv
trial,mode,start,a_open,a_close,b_open,b_close,select_time,action_time,return_time,end,xa,xb,selector,cue,action,sensed,final
~~~

~~~sh
python3 -S -m unittest foundations.agency.through.photons.test_bench
python3 -S -m foundations.agency.through.photons.bench build/bench.csv
~~~

The tests use a balanced deterministic fixture to check arithmetic and deliberately inject a bypass. Its known sequence is unsuitable for statistical inference. No physical data accompany the reader.

## When would buying the parts help?

The [second-probe simulation](../../aspect/perspective.md#what-happened-on-stored-inputs) already shows that stored inputs can buy useful evidence. Start there. A physical extension could connect a second indicator to an imitation and let it see the next pulse either before or after it must commit its own output. Require an independent time record and a separate load. Preserve the same outward indicators while swapping which connection actually drives that load. If the question is solely why anybody feels like a subject, this bench supplies no distinguishing observation. The additional wiring and load have no cost estimate yet.

## Could ordinary pet videos help?

A separate, zero-purchase observation can ask whether a cat's next movement tracks the consequence of its previous one. Use existing footage of voluntary play with a familiar toy. Mark a paw contact, the direction the toy actually moved, and the next paw direction or no further contact within a preset interval. Keep stops and misses. Mark who initiated play, as [owner reports of fetching](https://pmc.ncbi.nlm.nih.gov/articles/PMC10721921/) suggest that sessions can differ by initiator.

Compare predictions using only pre-contact motion with predictions that also use the toy's subsequent path. Evaluate on whole later sessions withheld from fitting. Shuffle toy paths between similar earlier movements within each cat as a control. Report each cat separately and retain the shared household as a limitation. An improvement would show predictive information in the return path. Common causes, ordinary tracking and mechanical momentum remain possible. Passive footage cannot use the randomized bound above or rank subjects by consciousness. No animal needs access to the apparatus.
