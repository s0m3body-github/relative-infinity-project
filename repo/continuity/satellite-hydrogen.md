# Hydrogen predictions from Brain D1 and D2

The four larger atomic models all admit the same fitted interaction at 54.4 eV. It changes the energy of the difference between the second and third radial states in selected spin channels and adds a quadrupole term. Its four strengths are 1.96631805, 1.98974967, 1.93820349 and 1.94102933 Hartree. The singlet S sector is suppressed. Direct solutions put the 90° orbital ratios at 1.56555, 1.50393, 1.60856 and 1.54332 on the 34-orbital, 36-orbital, angular and radial targets. All are inside the measured 1.49–1.71 interval. The same coefficients fit all six selected Williams readings on all four targets. The worst residual is 0.99722 of its printed width. The 12-orbital control misses the six-way intersection, and the four larger targets retain only 26–27 of the 38 reference-passing Williams readings. A different four-parameter law allowing radial conversion had a best sampled and refined common residual of 1.02717 widths. [Joint calibration](https://scheduler.invalid/api/runs/94bf3dd405d04213a4099e5f3dbe57be/evidence) · [34-orbital direct solve](https://scheduler.invalid/api/runs/8f3d3041615c4d279c4e2077a2442e62/evidence) · [Measured scores on other beams and targets](https://scheduler.invalid/api/runs/76e6674062d8415e9dc328356d7e8332/evidence) · [Bounded conversion fit](https://scheduler.invalid/api/runs/459633753a1c4c3ab542595bb7b97fef/evidence)

## What survives withholding the 90° reading?

D1 used five Williams readings at four angles. The two 100° measurements, the 20° method-2 2s yield, and the 30° and 140° ratios set a common fit on the 34- and 36-orbital models. These models reuse the same experimental readings. The training score was the worst signed residual in units of its side-specific width, taken in absolute value. D2 used only the original 25 helium-normalized excitation readings at 100 eV on the 34-orbital target. Its score was the mean squared residual in the original asymmetric widths. Both searches were designed after Williams’s published 90° result was known. No 90° datum entered either training objective.

Each machine tried four spin-conserving interactions with operator caps of 1, 2, 4 and 8 Hartree. Sixteen scrambled Sobol sequences per family and cap each provided 131,072 draws. The sequences are shared between the two protocols and scaled across caps. The 67,108,864 trial evaluations are correlated computations. Each shard refined the best training candidate, and selection within and across families used only the training score. D1 refinement stopped penalizing a reading once it entered its band. This can leave many near-tied fits at the band edges. All finalists were scored on all 27 completed detector packets. Forty-eV records without measurements contain forecasts only. [Code and scoring rules](../../rip_queue/satellite_hydrogen.py) · [Input run IDs and checksums](../../build/brain-compute/satellites/inputs/manifest.json)

Both searches selected the radial conversion with a 4-Hartree cap, with different coefficients. The D1 training score was 0.999997 widths. D2’s was 0.118717 mean squared widths. The constant-strength predictions at the held 90° reading were as follows. [Verified results, coefficients and file digests](../../build/brain-compute/satellites/held-results.json)

| How the coefficients were selected | 34 orbitals | 36 orbitals | Angular extension | Radial extension |
| --- | ---: | ---: | ---: | ---: |
| Brain, including the 90° reading | 1.566 | 1.504 | 1.609 | 1.543 |
| D1, five other Williams readings | 1.304 | 1.394 | 1.353 | 1.276 |
| D2, separate 100 eV beam | 1.169 | 1.100 | 1.195 | 1.157 |

The D2 hypothesis in which the strengths scale with incident speed also undershoots, giving 1.162 and 1.095 on the 34- and 36-orbital targets. Kingston’s published reference is 1.59. [Williams readings and printed reference](../../quantum/electron_current/collision_light/response/material_channels/data/williams1981_ratios.csv)

## Do the five controls determine which way the prediction moves?

D1 searched for low and high mean 90° ratios on the 34- and 36-orbital targets while requiring every training prediction to remain inside its published band. With the operator norm capped at 2 Hartree it found two examples. A radial conversion gives 1.443 and 1.339. An energy cost on the radial difference gives 1.744 and 1.715. The first pair lies below the 1.49–1.71 interval and the second lies above it. The closest training reading is inside its band by 0.0000865 and 0.01274 of its applicable width, respectively. D2 replayed all ten training comparisons and all four held predictions from their coefficients. These two examples establish that the five controls alone leave the direction of the 90° error undetermined within the tested family of laws. [Exact coefficients, margins and search receipts](satellite-hydrogen-runs.json)

D2 explored the same angular objective while allowing its 100 eV training loss to rise by 1% relative to its selected fit. This was a chosen sensitivity test. Only two of 512 fits returned a verified feasible point, both from the same starting shard. Both examples still predict low ratios. This search supplies no global upper bound. Each machine retained infeasible attempts and optimizer status codes. The replay uses the archived detector and its finite-target assumptions. [Profile code](../../rip_queue/satellite_profile.py) · [Both search summaries](satellite-hydrogen-runs.json)

## Completed campaign and comparisons with the other measurements

Of the 1,793 Brain attempts in the campaign manifest, 1,775 completed successfully. Nine direct solutions for the unrestricted joint matrix at J = 1 exceeded the pre-existing open-channel amplitude tolerance of 10⁻⁷. Their nine dependent scores therefore have no verified result. The separate spin-selective radial-difference fit passed its direct checks on the four larger targets. Both satellite end-to-end scores reproduced byte for byte from the saved receipts. [Campaign manifest](matrix-exchange-runs.json) · [Unrestricted direct check](https://scheduler.invalid/api/runs/132b948fdb384edd91f4c1213a9eaad3) · [Spin-selective direct check](https://scheduler.invalid/api/runs/8f3d3041615c4d279c4e2077a2442e62/evidence)

Among the 38 Williams readings that the printed references explain, the directly verified spin-selective fit falls below the same ten intervals on all four larger targets. They are the summed excitation at 10°, 70° and 80°, absolute 2p excitation at 10°, 30° and 90°, and the 2s/2p ratio at 40°, 60°, 70° and 80°. At 90° the fit recovers the orbital ratio yet gives only 0.002510–0.002737 Bohr²/sr in 2p. The printed band is 0.00300–0.00412 and the reference gives 0.00409. At 60° the ratio is 0.524–0.570 against 0.790–0.984, with the printed reference at 0.893. The absolute yield and angular shape give distinct targets for a successor. [34 orbitals](https://scheduler.invalid/api/runs/8f3d3041615c4d279c4e2077a2442e62/evidence) · [36 orbitals](https://scheduler.invalid/api/runs/d54ae6730619409d9d7aa7045c67554d/evidence) · [Angular extension](https://scheduler.invalid/api/runs/3528e09e940d4c929c916ba15d85d9ba/evidence) · [Radial extension](https://scheduler.invalid/api/runs/68840420a9344c708b40ccbaf977df01/evidence)

D1 replayed the two 2-Hartree examples above on every archived detector with measurements. Each candidate kept its original coefficients at every energy. On both the 34- and 36-orbital targets, the radial-difference example that overshoots at 90° passes 28 of 30 reference-passing readings at 16.5 eV. Radial conversion, which undershoots at 90°, passes 20 of 30 on each target. Both keep all 28 reserved 50 eV controls on both targets. At 54 eV the radial-difference example passes 7 of 11 on each target, while radial conversion passes 10 on 34 orbitals and 7 on 36. These are scores for two specific parameter choices; the measurements were already published, and the targets reuse the same data. To reproduce, use the two `profile.two_hartree_examples` in the D1 receipt, the `Detector.predict` method and the original `intervals(rows)` bounds; count rows whose reference and predicted value both fall in the band. Exclude unmeasured 40 eV forecasts. [Parameters](satellite-hydrogen-runs.json) · [Signed readings, references, bands and both predictions](../../build/brain-compute/satellites/two-witness-transfer.json)

## Reproduction on the two machines

The two persistent services each use 28 single-threaded workers with a 48 GiB service-wide memory cap and reduced scheduling weight. D1 and D2 hold independent checkpoint files across restarts. The primary Brain queue continues scheduling its own recipes. The completed satellite archives live on Brain under `/var/lib/rip/satellite-results/245e60055184293d64898c94a459e077e35b75019ddf3c614b1aaa82e024485e/`. The digest identifies the source bundle, the input packets and their manifest. Both machines used CPython 3.12.16 and the project’s hash-locked NumPy, SciPy and CVXOPT wheels.

Run these commands from the project root. With the supplied release files, `status`, `collect` and `archive` operate directly on an existing campaign. To stage a fresh campaign use the checkout and re-create the input packets first. [Deployment and retrieval](../../ansible/satellite-hydrogen.sh)

```sh
python3 -m rip_queue.satellite_inputs
for node in brain-d1 brain-d2; do
    bash ansible/satellite-hydrogen.sh bootstrap "$node"
    bash ansible/satellite-hydrogen.sh stage "$node"
    bash ansible/satellite-hydrogen.sh deploy "$node"
done
# After all 256 shards on each machine have finished
for node in brain-d1 brain-d2; do
    bash ansible/satellite-hydrogen.sh profile "$node"
done
# After each host has saved profile-summary.json
for node in brain-d1 brain-d2; do
    bash ansible/satellite-hydrogen.sh collect "$node"
    bash ansible/satellite-hydrogen.sh archive "$node"
done
python3 -m rip_queue.satellite_score
```
