# Can a return be distinguished from propagation or drive errors?

[Completed diagonal lattice comparison](transverse/README.md) · [Path comparison](paths.json) · [Wait comparison](waits.json) · [All transfer predictions](reserved.json)

## Final status

All 1,254 scheduler entries completed on Brain (720), D1 (263) and D2 (271). The original interim checks below remain for comparison. At 128 sites per cell, the pre-minus-post 2.5 ms pause changes the final lowest-band fraction by −0.02655 / −0.02656 and the image by +0.002995 / +0.002996 cells (local / wave). At 5 ms the respective signs reverse to +0.04898 / +0.04900 and −0.001976 / −0.001977. At both speeds the central transfer remains negative. Each of these signs agrees across 64, 96 and 128 sites. The pre-pause normalized map distances reach 0.000063 and 0.000083. The pause distinguishes the order of events in both models. It gives no robust solver-specific signal.

The fixed-angle store produces a phase-sensitive image but fails both 50 ms transfers at every resolution. Eight-phase averaging leaves the original three misses at nominal resolution. The [transverse comparison](transverse/README.md#completed-comparison) replaces the assumed extra store with a degree of freedom in the optical apparatus and retains the original results.

## Original protocol

19 December 2026 · [Scheduler](https://scheduler.invalid/#studies) · [Run ledger](node-status.csv) · [Prior 343 jobs](../tube/README.md#completed-comparison)

The two propagators already passed the same eight of eleven optical readings. We reuse the [speed curve](../tube/curve.json), [50 ms controls](../tube/slopes.json), [unconfined refinement](../fig4-spacing.json) and [input audit](../tube/audit.json). The new question is which changes in the **recorded events** survive the same preparation, detector and numerical refinement. These are interim numerical results. The interruption, phase tag and staggered pulses are proposed controls, with no corresponding new measurements.

## Comparing the one-cycle maps

[Propagation and detection](maps.py) · [Paired reductions](compare.py) · [First two periods](first.json) · [Path controls](controls.json) · [Offset and reversal](diagnostics.json)

The local displacement and return can be written in rotating quadratures as ψ(m+1) = ψ(m−1) − 2iδ H(m)ψ(m). A stationary mode on the selected branch advances through arcsin(δE) per step. The wave solver uses symmetric split evolution. The branch choice at launch matters. Both take the same trapped thermal preparation with equal numbers of 10- and 20-atom tubes and the same lattice. Compare the output columns weighted by square roots of the initial occupations, after removing one common phase. The normalized Hilbert–Schmidt distance tests this occupied subspace. It leaves other inputs and the second recurrence branch untested.

| Period, pause before crossing | 32 sites per cell | Half steps | Quarter steps |
|---|---:|---:|---:|
| 2.5 ms | 0.022963 | 0.005741 | 0.001442 |
| 5 ms | 0.036551 | 0.009120 | 0.002278 |

The roughly fourfold decrease per halving is evidence of time discretization error. At 2.5 ms a uniform +10 recoil energy shift changes the pre-pause local image by +0.001318, +0.000329 and +0.000083 cells on those grids. The wave change is below 10⁻⁸ cells. The tight mirrored image cancels to within 10⁻⁸ cells in the local test. Reversing the path including the order of the pause gives −0.84366 and −0.84383 cells respectively. Reversing the protocol starts from the original cloud, so it need not undo the final state.

Each arm winds once. Hold for 0.25 ms at phase fraction 0.20 or 0.30 on opposite sides of the first crossing at 0.25. We also test 0.75 ms holds. Twenty ramp segments plus the hold record elapsed time and phase. Segment 5 compares equal phase at **different elapsed times**. Segment 7 and later have equal elapsed time. The signed central transfer comes from the right-half change, splitting the central site equally. Directly integrated local currents check the two central cuts. A separate sum counts crossings of all cell boundaries. The local conserved density is Re(ψ previous* × ψ current). The imaged density averages the two positive intensities. Both camera images use the same blur and fit. The band readout projects onto the two lowest instantaneous bands of the corresponding lattice with the trap removed for readout only.

**Pre minus post at 2.5 ms**, ordered local / wave. Band and central entries are fractions, camera entries are in cells.

| Sites and sample | Lowest band | Central transfer | Camera |
|---|---:|---:|---:|
| 32 tight, segment 7 | −0.000209 / −0.000211 | −0.000442 / −0.000442 | −0.004101 / −0.004098 |
| 48, segment 7 | −0.000336 / −0.000344 | −0.000480 / −0.000480 | −0.004387 / −0.004384 |
| 32 tight, endpoint | +0.00413 / +0.00416 | −0.000639 / −0.000648 | −0.002046 / −0.002059 |
| 48, endpoint | −0.01356 / −0.01385 | −0.000558 / −0.000572 | +0.000342 / +0.000344 |

The early negative central transfer is common to both solvers. At the endpoint the lowest-band and camera signs reverse with grid choice. Keep the 48-site tighter step and 64, 96 and 128 sites in the decision. There is no established dynamical separation.

## Interruption and a neighbouring store

[Contact rule](store.py) · [Energy and momentum](balance.py) · [Protocol and scoring](environment.py) · [Short scan](fast.json) · [Reserved 5 ms reading](diagnostics.json)

An initially empty mode beside each site can hold amplitude without propagating. Both dynamics use the same rotation by π/12 at fractions 0.20 and 0.70 and the inverse rotation at 0.30 and 0.80, without a reset. The store energy is fixed at the midpoint of the two lowest nominal zero-momentum band energies at 0.25 on 96 sites. The angle is an assumed benchmark. Both populations enter the camera. Stop at 0.25 and apply a phase to the stored mode alone just before the wait. The full comparison includes 0, π and ±π/2 tags and two speeds.

[Nakajima et al., Methods B](https://arxiv.org/pdf/1507.02223#page=5) report short-term phase stability of 0.007π. We use that scale for an alternative drive perturbation, 0.007π sin²(πf) sin(2πt/ms + θ), for phase fraction f. Four evenly spaced phases and four interlaced phases check the average. The 1 kHz frequency and envelope are assumptions. The stability figure alone supplies neither a spectrum nor a bound on every transient. The phase-only model has zero response to a perfectly isolated store tag by construction. A real test would need a sham pulse and a drive monitor to exclude optical cross-talk.

**Camera displacement with π tag minus no tag**, 2.5 ms ramp, 20 sites, cells per cycle.

| Wait (ms) | Local and store | Wave and store |
|---|---:|---:|
| 0.10 | −0.03949 | −0.03903 |
| 0.25 | +0.01628 | +0.01530 |
| 0.50 | +0.06263 | +0.06108 |
| 1.00 | −0.03192 | −0.03250 |

The [48-site comparison](tagcheck.json) retains the first two signs. At 0.10 ms the contrast is −0.02285 / −0.02275 cells, at 0.25 ms +0.02524 / +0.02520. The change in population returned at the first inverse rotation also changes sign, from −0.01242 / −0.01235 to +0.01809 / +0.01808. The untagged first inverse rotation leaves **more** population stored at all four coarse waits. Phase sensitivity alone does not establish net recovery.

At 0.10 ms the 20-site contrast exceeds the span of four untagged noise phases. At 48 sites that span rises to 0.04140 / 0.04127 cells and exceeds the tag magnitude. It is a sampled range, not a statistical error. A drive phase drifting between exposures could mask the signal. Pair the tag with a sham at **identical drive phase**. Even an isolated tag response would also occur under conventional propagation with this store.

The energy ledger includes the moving optical potential, store energy and contact work. Momentum includes the store's lattice momentum and impulses from the trap, lattice, walls and pulses. The sources take the opposite exchanges. Contact work is inferred from the energy jump, and the apparatus has no microscopic simulation. The first pilot 50b33fc sampled impulses too sparsely. [Corrected pilot](contact-balance.json) 2d3ede7 and production integrate impulses per update. In the short scan the largest absolute momentum residual is below 3.2 × 10⁻¹² in ℏ/d units. Local work residuals are below 1.2 × 10⁻¹² recoil energies. The split wave calculation reaches 0.0118 recoil energies, which requires a separate refinement check.

One parameter set covers [nine two-cycle endpoints](https://arxiv.org/pdf/1507.02223#page=4) and [two six-cycle slopes at 50 ms](https://arxiv.org/pdf/1507.02223#page=3) with lattice depths (20, 30) and (0, 40). The previously seen 5 ms and both 50 ms values were excluded from tuning. None of the eleven measurements sets the contact angle. Against the 5 ms plot reading 0.560 ± 0.110 cells per cycle, the 32-site half-step store predictions are 0.80880 and 0.81004. Residuals are +2.256 and +2.267 plotted errors. Both miss the two-error window. Check both slower slopes and the phase averages before judging transfer.

The [eight-phase average](tagcheck.json) at nominal resolution gives 0.96715 / 0.96635 cells per cycle at 5 ms, compared with bare 0.96265 / 0.96093 and store 0.80740 / 0.81165. The chosen phase disturbance moves the predictions slightly further from the observation. This tests one waveform. The store moves them closer while still missing the criterion.

## Two simultaneously driven channels

[Wu et al., Fig. 4d](https://doi.org/10.1038/s41567-026-03466-2) · [Separate calibrations and covariance](../../../../../../../quantum/energy_exchange/simultaneous_drives/README.md) · [Model](competition.py) · [Predictions and sensitivity](contact-summary.json) · [Priority replay](contact-clock-check.json)

Q2 and Q4 induce oppositely signed phases on Q3. The data supply separate calibrations and a joint **sum**. We interpolate the single-drive readings in squared amplitude. Equal rectangular operations in two slots overlap by 0, 1/2 or 1. Reversing the stagger order is identical under these memoryless laws. Write p and q for solo phases, f for overlap, L = (A₂ A₄ / 0.30²)² and multiply each solo phase by (1−f) + f/(1 + α L cᵢ). Common cost is 1. Own cost is twice the channel's absolute solo response divided by |p| + |q|. Cross cost exchanges the two weights. These weights are explicit assumptions about how each channel feels the local load.

At amplitudes 0.30 and 0.30 with an illustrative α = 0.02 the following predictions compare simultaneous with staggered delivery. The prospective ratio is log[(joint₂/p)/(joint₄/q)]. It requires separate channel readout.

| Cost | Total change (mrad per gate) | Log ratio |
|---|---:|---:|
| Common | −2.981 | 0 |
| Own | −5.874 | +0.02796 |
| Cross | −0.029 | −0.02796 |

Separately fit α in [0, 1] on joint amplitudes 0.05, 0.10 and 0.15. Common and cross reach 1, own reaches 0.872. At 0.20, 0.25 and 0.30 the RMS errors are 46.354, 10.704 and 65.103 mrad per gate respectively. Ordinary addition gives 2.685, the smooth power fit 3.518 and a fitted fourth-order mixed drive term 42.934. The simplest addition has the smallest held-out errors but still gives χ² = 39.58 over seven joint readings. Resampling reuses the same uncertain singles across predictions. Assumed within-block correlations 0, 0.5 and 0.9 test sensitivity. The staggered and channel-resolved effects remain unmeasured.

The independent Yb⁺ E3/Cs drift test remains a standard-only pass in both preparations. In 10⁻¹⁷/year, observed −3.1 ± 3.4, fixed constants 0, original galaxy-calibrated oscillator −45.445. Signed residuals are +0.91 and −12.45 standard errors. No spin coefficient was transferred to this clock.

## Collection

[Study IDs and exact revisions](jobs.json) · [Pilots](pilots.json) · [Interim reductions](interim.json) · [Dependent comparisons](joins.json) · [Comparison code](joined.py) · [Node snapshot](node-status.csv)

The 1,254 entries include twelve studies with their reductions, five pilots including the superseded one, two interim diagnostics and three automatic comparisons. The CSV gives the per-run fetch time, revision, identifier, host, status and parameters. A dash means unassigned. Counts are scheduler jobs, not independent observations. Study grids live under `rip_queue/studies/contact-*.json` at their pinned revisions. Inputs include the [plot bars](../two.py), [transfer protocol](../tube/transfer.py) and [spin data](../../../../../../../quantum/energy_exchange/simultaneous_drives/data/phase_per_gate.csv). Each score records the input packet hashes. The three comparisons verify parent identities, revisions and receipts before joining.

From the project root, refresh scheduler metadata and fetch completed reductions without running physics on the controller.

```sh
p=foundations/local_dynamics/motion_phase/connected_pump/links/circulation/probes
python3 -S -m foundations.local_dynamics.motion_phase.connected_pump.links.circulation.probes.workers
for id in $(jq -r '.studies[].score' "$p/jobs.json") $(jq -r '.[].id' "$p/joins.json" "$p/interim.json")
do
    python3 -S -m rip_queue.client status "$id" > "build/brain-compute/$id-status.json"
    if jq -e '.run.status=="completed"' "build/brain-compute/$id-status.json" >/dev/null
    then
        python3 -S -m rip_queue.client fetch "$id"
    fi
done
```

Read `build/brain-compute/results/ID.json` for the paths, waits and reserved comparisons. Keep signed differences and all missed readings. Treat a solver gap that collapses under refinement as numerical. Any new measured claim needs a detector uncertainty and independent control of the applied phase.
