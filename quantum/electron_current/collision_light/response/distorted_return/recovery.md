# Hydrogen collision recovery after the 6 December interruption

The workspace restarted at 20:13 UTC. The kernel recorded a global out-of-memory event during overlapping collision jobs and killed a Python process with 7.57 GiB of anonymous resident memory. The two original launch schedules could request up to 30 solver workers in aggregate. The exact killed Python process cannot be assigned to an individual angular momentum from the kernel log. Some jobs finished after the first memory failures. The 34-orbital workers covering angular momenta 5–32 and 33–112 both reached their logged ends.

This record describes the files at the restart. The [completed study](README.md) records the subsequent calculations.

## Collision checkpoints

Each incident energy needs angular momenta 0 through 112. The audit regenerated the channel list from the target configuration, read every saved complex column, checked the coupling dimensions and radial phases, and recomputed singlet and triplet flux. All 1,192 files passed. The largest flux defect was 4.12 × 10⁻⁷ on the 36-orbital target. The solver's original ceiling is 2 × 10⁻⁶. The missing entries have no recorded prediction. [File hashes, missing angular momenta and numerical checks](../../../../../build/hydrogen-distorted-return/recovery-inventory.json)

| Target and scheduled energies | Valid / planned | What can be reused |
| --- | ---: | --- |
| 12 orbitals, five experimental energies | 565 / 565 | All five sets are complete. |
| 34 orbitals, five experimental energies | 563 / 565 | 57, 107, 147 and 197 eV are complete. At 77 eV, 111 files survived. Only J = 3 and 4 are missing. |
| 34 orbitals, beam-width checks | 27 / 226 | 55.4 eV has J = 0–20 and 23. At 58.6 eV, J = 0–4 survived. |
| 36 orbitals, five experimental energies | 37 / 565 | 57 eV has J = 0–16. Each other energy has J = 0–4. |

For the nine complete energy sets the inventory gives the spin-dependent ionization flux already present in the incident collision columns. These control values sum the open positive-energy target states through angular momentum 112, before the added material exchange, high-angular-momentum completion or beam averaging. A five-energy score for the primary distorted-return rule still needs the two missing incident sectors and the ionization detector reduction. The angular matrix comparison in the [research protocol](protocol.md) also remains open.

## Completed detector calculations

All 35 historical detector files exist, covering eight energies on each of the 12-, 34- and 36-orbital targets, plus eleven field and mesh controls on the primary target. Their 35 eigensystem archives contain every expected angular momentum and spin. Reading every compressed member verifies its checksum. Their largest orthonormality defect is 5.56 × 10⁻¹⁵. All four calibrations reproduce their 25 training inputs and their saved objective from the individual signed residuals.

The primary calculation keeps all 28 reserved 50 eV measurements inside their original two-error bands. At 54.4 eV and 100°, the nominal summed excitation is **0.00430798 Bohr²/sr**. Even assigning singlet and triplet separate strengths anywhere in the specified interval gives an upper enclosure of **0.00451953**. Williams measured **0.00601 ± 0.00059** with a printed two-standard-deviation width. The published coupled-channel optical calculation gives **0.00553**. The saved model therefore has a counterexample at this setting. An independent validation of its distorted radial waves remains part of the unfinished study. The 16.5 eV magnetic readings retain 14 of 21 inside one bar and 21 of 21 inside two. Wang's reference gives 17 and 21 respectively. [Saved enclosures](data/bounds.json) · [Experimental comparisons and references](../separated_pair/README.md)

The 38 complex-amplitude rows for each of the two published channel sets survived. The five spin measurements have two reductions using overlapping runs. At 57 eV, for example, the reversed-field result is 0.233 ± 0.013 and the combined result is 0.236 ± 0.021. The 1990 central-energy comparison uses the reversed-field values. Table V footnote e applies to the 107 eV reversed-field value. Keep the combined asymmetric errors and the 3.2 eV beam FWHM with the source record. [Complex amplitudes](data/bray1992-table2.csv) · [Spin measurements](data/fletcher-spin.csv) · [Fletcher et al., Table V](https://digitalcommons.unl.edu/physicsgay/12/) · [Bray et al., Table II](https://doi.org/10.1103/PhysRevA.41.5916) · [Bray and Stelbovics, Table II](https://doi.org/10.1103/PhysRevA.46.6995)

The post-restart suite passed all 922 unit tests. Both preparations reproduced the canonical hashes of all 258 registered reports and the complete previous parity registers, including the 52 open entries in each. The new ionization work has no registered score. [Verified replays](../../../../../build/hydrogen-distorted-return/recovery-replay.json)

## Reproduction and restart

The commands audit the files present when run and list missing sectors at 77 eV. The current audit writes `current-inventory.json`. The dated inventory and recovery archive preserve the 1,192-sector snapshot. Larger eigensystem caches are fingerprinted in the inventory.

```sh
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 prlimit --as=2147483648 -- \
  build/hydrogen-collision-response/env/bin/python -m quantum.electron_current.collision_light.response.distorted_return.recovery
python3 -S -m quantum.electron_current.collision_light.response.distorted_return.resume 34 77 --list
```

The serial restart subsequently filled the two primary gaps. It verifies saved checkpoints, waits for the shared solver reservation and applies a 12 GiB address-space limit. The earlier schedules and their logs remain available. [Dated recovery archive](../../../../../build/hydrogen-distorted-return/recovered-checkpoints.tar.gz) · [Completed study](README.md)
