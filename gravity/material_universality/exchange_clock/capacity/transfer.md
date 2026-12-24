# Which finite records survive an observer change, a weak field or a reversal?

**18 December 2026.** The [previous study](results.md) found an accurate reversible crossing that depended on coordinates, a moving clock that gave a negative redshift response and a measured caesium return well below the forward-calibrated prediction. Keep these adverse examples. The new studies change the assumptions separately and preserve signed predictions. They do not change the registered simulator laws.

[Results for the eight evaluations, with eight follow-up studies](followup.md). The combined review has completed.

## Receipt and collection guide

The node scheduler holds eight studies with 3,205 numerical jobs, eight evaluations and one final comparison. Use [the manifest](transfer.json) for exact revisions, study IDs, pilot IDs and evaluation IDs. No pilot enters the statistics. All calculations, tests and reductions run on Brain, D1 or D2 via the shared API.

| Study | Numerical jobs | Automatic evaluation |
| --- | ---: | --- |
| [coupled](coupled.py) | [384](https://scheduler.invalid/?study=fca3730ed9514bcab9ece84a615abb51#studies) | `1ab36c09bcc34bb5b239994fed21a89d` |
| [area](area.py) | [384](https://scheduler.invalid/?study=9e42e17e558b449e8414418dee71c4e2#studies) | `7c74073a70ae4cfc9723d8524473c6b3` |
| [header](header.py) | [384](https://scheduler.invalid/?study=47e9eb8fec9541c28bf5ada5759bc909#studies) | `27a39e7b89034a458a4e6c8cb133dc83` |
| [ledger](ledger.py) | [432](https://scheduler.invalid/?study=429fb56ce43f4a64a32a2509ef4a8c07#studies) | `a2faecad98d24085b1447b4c8a593897` |
| [potential](potential.py) | [432](https://scheduler.invalid/?study=1d87395827c244049e3b65e4940e1bc9#studies) | `2702007bb664451597f1534552e93821` |
| [perturb](perturb.py) | [432](https://scheduler.invalid/?study=d33ba557f93d47c4a76ffdbf48547cef#studies) | `f641f5385f9b494faff0215e175863e8` |
| [splitphase](splitphase.py) | [432](https://scheduler.invalid/?study=50899832c3fd4b499732e7cca8561d18#studies) | `184014ec610549cead9e0d4e3aa7237f` |
| [tagloss](tagloss.py) | [325](https://scheduler.invalid/?study=85225edd912d4ae1b567bd8e7fa63cf1#studies) | `bc8f0235645e48e182cc481e98873546` |

The [combined review](adjudicate.py) is `b29786b824724865a29c5a26169ab241` on revision `89c008c8c901c1a692dbd9ca28070b33f586eb26`. It checks every parent ID, revision, receipt and numerical job count. The [small-grid rehearsal](rehearse.py) on the same revision passed all 14 tests and replayed all eight reductions on Brain under `3b0eb36c63444ac58f4c25c1a653c21b`. An earlier pilot `ec0a612b03e24cc1a37e05b9c3268957` at `f152fe66078d27d29d8aab2027a0b461c7860ef0` caught a missing rest-phase argument in the extracted impulse readout. It was corrected before the perturb study. Previously dispatched studies use their own pinned versions.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client status b29786b824724865a29c5a26169ab241
python3 -S -m rip_queue.client fetch b29786b824724865a29c5a26169ab241
jq -r '.studies[].score' gravity/material_universality/exchange_clock/capacity/transfer.json |
while read -r receipt
do
    python3 -S -m rip_queue.client fetch "$receipt"
done
```

Fetch completed receipts only. Inspect `files["review.json"].data.studies` in the combined report and `files["readings.json"].data` for individual evaluations under `build/brain-compute/results`. The [dashboard](https://scheduler.invalid/#studies) remains available while the session is suspended.

## 1. One field rule, both labels and both observers

Keep the previous pulses, three wave parameters, A, B and A minus B, and both signed apertures. Retain the square of the average and the average of the square at each exit. For each of 64 fresh meshes per group use four versions of the same experiment. These are the original, the transposed channels $(R,L)\mapsto(L,-R)$, a passive coordinate change and both transformations together. One of $h=1/2,2,3/4,4/3$ applies per mesh in balanced order with $u'=hu,v'=v/h$. Hold the reference apparatus fixed physically and transform back for scoring. A passive test cannot establish the [active beam law](beam.md).

Both flux amplitudes acquire a factor $1/\sqrt h$. Encode the scalar signal as $P=R/\sqrt{\Delta v}$ and its derivative partner as $Q=K\sqrt{\Delta u}L$. Supply each ray's role by one bit removed from its amplitude. When the channels exchange, the role travels with the ray. The role lets either orientation execute the same canonical gate. Cancellation of the boost factors is **by construction** in these branches. We simplify the transformed gains before rounding and exercise the old direct and left-first controls with untransformed numerical units. The supplied geometry, field preparation and temporary arithmetic remain additional assumptions.

Put $A=\Delta u\,\Delta v$ and let $m$ be the wave parameter. In stored coordinates the exact crossing is three shears with

$$
p=m/(4K),\qquad q=mKA/[2(1+m^2 A/16)].
$$

Update $P$ by adding $pQ$, then $Q$ by subtracting $qP$, then repeat the first shear with the new donor. The diagonal of the direct rotation is $d=1-pq$ and its off-diagonals are $p(1+d)$ and $-q$. This follows from multiplying the shears. Use the same input word, scale and geometry for each direct and paired version. Round the two outside increments by $[z]$ and $[2z]-[z]$ on their respective donors. Reverse the order on rewind. The middle increment uses nearest-even rounding.

* **Coupled** uses fixed $K=4$, the total derivative-ray count divided by eight, or $K=1/(8\Delta u)$ in apparatus coordinates. The last two require extra calibration. In the marked case recovering the original spacing from the transformed spacing requires a reference length.
* **Area** uses $K=8$ and either the original area or a supplied area rounded to 20 or 26 binary fractional bits. The tagged gate needs no individual lengths after preparation. Keep zero-area roundings as adverse results. The source and receiver still use the lengths.
* **Header** chooses the gain from the area of the first crossing on the derivative ray. Use the largest supported level no larger than $1/(12\sqrt{A_0})$, clipped to the level range. Two bits select 4, 16, 64 or 256. Three select powers of two from 2 through 256. Reserve the code space on both rays even though the scalar ray needs no gain code. An externally supplied three-bit code is an unpaid diagnostic. The first area and later crossing areas are still supplied.

At each precision choose among paid reversible encodings using the worst group RMS on the coarse grids of 64 and 128 intervals and offsets 0, 2/16 and 5/16. Exclude wraps in either direction, imperfect rewind, any completely unchanged preparation or any change to either signed or squared reading across the transformation checks. Check the coarse offset 8/16 and all 256 and 512 grids separately. Look at the matched direct comparison, full-field change, absolute error, flux, superposition and paired differences before ranking a rule. The original signed readings and power means are stored alongside the worst transformed diagnostics. A measured stationary preparation would require a different inactivity test.

## 2. A resting clock alone can hide a failure

Use the [previous ring protocol](overnight.md#transferring-one-rule-to-clocks-and-detectors) with 512 sites, 128 ticks, nine phase origins and two levels separated by $1/256$. Retain the opposite gradients, the flat launch and both signs of motion. Also lift moving clocks at fixed wave number. Use both signed shifts at each of three rest phases, three work assignments and four potential amplitudes, $2^{-6},2^{-12},2^{-18},2^{-22}$. The field is prescribed. For each level write $\delta=W(a)\Phi$.

In **ledger** and **perturb**, the original mixing angle becomes $a+\delta$. In **potential** and **splitphase** the mixing angle remains $a$ and both components acquire the scalar phase $e^{-i\delta}$. At rest the positive-frequency phase is identical. In motion it is respectively $\arccos[\cos(a+\delta)\cos k]$ or $\arccos[\cos a\cos k]+\delta$. The two predictions test whether a measured change in clock rate would distinguish these laws. Each unrounded reference uses its own positive-frequency preparation. We have no laboratory measurement at the numerical settings of this test.

**Phase counter.** Write $\psi_t(j)=e^{-it\delta_j}\chi_t(j)$. At a crossing the positive part of $\chi$ rotates by $-a$ and its opposite by $a+2\delta$ for mixing work, or $a$ for scalar work. Transfer from $j$ to $l$ adds phase $(t+1)(\delta_l-\delta_j)$. Use reversible integer lifting for the two circular components. A 24-, 36- or 48-bit cyclic counter per site is shared by the four real amplitudes and costs 6, 9 or 12 bits per amplitude. With static input the code computes the accumulated integer phase directly. The original amplitudes are reconstructed at each read. A free 48-bit counter is a control. The finite counter approximates the angle, while the trigonometric coefficient calculation is still supplied.

**Separate response.** Write $\psi=X+\beta Y$. At each site mix the carrier to $X'=C(a)X$. Let $B$ be the full local gate including potential. Update $Y'=BY+(B-C(a))X/\beta$ before the identical spatial shifts. This exact identity retains all orders of the applied potential. The difference is evaluated stably using $\cos\delta-1=-2\sin^2(\delta/2)$. The receiver only reads the reconstructed sum. Both fields propagate locally and the translation of $Y$ uses the mixed carrier as donor. The initial carrier is prepared from the zero-field input to the same mode, an extra preparation assumption. Divide each original word between carrier and response equally or shift three bits either way. Compare fixed $\beta=1/64$ with $\beta$ equal to the known amplitude of the drive. The latter is external gain calibration. Giving both fields the full word each is an unpaid diagnostic.

[Automatic review](adjudicate.py) screens each study and precision on rest phases 0.05 and 0.15 and the two strongest potentials. Minimize the maximum absolute error in resting lift, moving lift and normalized fall across all phase origins and work laws. Exclude unpaid controls, invalid or wrapped readings, nonpositive responses and norm errors above 0.01. Reserve rest phase 0.30 and both weaker fields. A transfer flag additionally requires at most 0.01 absolute error for all three quantities throughout. This is a numerical target. Inspect first impulse, asymmetry, motion, phase sensitivity and norm separately. Do not select again at the weaker fields.

## 3. What can spoil the measured caesium return?

Use the [recorded histograms, widths and spin projections](../../../../foundations/local_dynamics/motion_phase/README.md) with their original interpretation. The central 4B bin, $0.421319\pm0.027597$, includes background. The separately inferred refocused fraction near 30% has a different definition. Keep the earlier [fixed loss failure](results.md#measured-caesium-reversal-remains-unexplained).

The [Karski et al. supplement, pp. 5–6](https://arxiv.org/pdf/0907.1565) gives a 19 µs ramp, less than 3% excitation probability, 60 kHz maximum Rabi frequency, a $3\pi/2$ coin, approximately 0.8 ms coherence time without shifting and 96% combined step fidelity. At maximum drive an exponential spin loss over the ramp plus the pulse would be roughly 0.03861. This is a timing sensitivity case. We cannot infer a unique dephasing probability from the fidelity or the excitation limit. [Alberti et al., section 4](https://arxiv.org/pdf/1409.6145) motivate separate spin and spatial channels. Their later apparatus settings and fitted efficiencies are not transferred to the 2009 run.

An independent check of a specific explanation is possible. Suppose each of the twelve operations has at most 4% probability of leaving the perfect sequence, any fault-free sequence returns to the centre, and localization is perfect. The union bound gives a central probability of at least 0.52, even for correlated faults. Independent faults give at least 0.61271. Both exceed 0.476513, the upper edge using two reported statistical errors. Taking only 3% excitation faults raises the union lower bound to 0.64. This excludes the stated rare-fault interpretation under the detector assumptions. A fidelity is not generally a probability of a catastrophic failure. Coherent errors, continuous dephasing, extra operations and localization errors require their own treatments. No measurement was dropped.

The [new calculation](tagloss.py) traces out distinct orthogonal spin and site records with independent probabilities per step. Vary the spin channel, the site channel and a signed coherent rotation offset. The forward histogram 1D chooses parameters in one comparison. Early widths through step 12 choose them separately in another. Keep all numerical ties. Forecast 1E, 1G, later widths, all 42 spin probabilities and 13 reversed bins. In the reverse sequence the coherent offset either reverses with the coin or keeps its laboratory sign. Records are deposited before or after each inverse step. No inverse result sets a parameter. Under the adjoint protocol the overlap with the original pure state equals the forward purity and bounds the site return from below. This tests each simulation independently. The grid comparisons remain retrospective and the statistical bars do not provide full experimental covariance.
