# Reproduction record for the balance and the withheld phase

23 December 2026 · [Findings](README.md) · [Earlier tungsten runs](../runs.md) · [Shared scheduler](../../../../../../../../ansible/README.md#queue-a-whole-study)

Collected the preceding reduction `777cb41fe8c94554a6845974deb261a5` at `72fcbd3e75c2048af6f371c0d1f3278492a623ef`. Its returned summary matched the archived file byte for byte. The shared scheduler ran the 279 new jobs including dependent reductions on Brain, D1 and D2. All eight studies finished. A completed job can report a failed comparison.

| Study | Jobs | Private revision | Study ID | Reduction | Evidence |
|---|---:|---|---|---|---|
| world-exterior | 36 | `455554021a94879ed7a0ba936bfbbf7d1f513a8a` | `30173f74e9e54a33a43c5159b50f2d0a` | `14ec4e7406af413584f96288cb87fea6` | [exterior_results](exterior_results.json) |
| world-tu | 83 | `5eb68923bf4b7f7227ac69c3b908f092c701e75a` | `0955f1884d2e456e9813678f6c376cd9` | `673ec3da0c7644139c842d3cdc72519b` | [tu_results](tu_results.json) |
| j0651-debug-regression | 6 | `5eb68923bf4b7f7227ac69c3b908f092c701e75a` | `60cd5448f51c4405b82212367c76b94c` | `a5f94a093b99434b825e258eb5a53177` | [regression](regression.json) |
| world-periods | 7 | `45247981325abc71c389b1cbde146d971ec38085` | `ba07fa6752b040c9832a5ca072eb8fc4` | `089eb113b8a24c3e9ef420107155e592` | [tables_results](tables_results.json) |
| world-curvature | 30 | `482c656514d83d5514569f3cc103318820ea291a` | `c40827aff0244359a6e86e2e5cc92edd` | `0dd12c53f2e948558fab8318770fa235` | [bound_results](bound_results.json) |
| world-switch | 23 | `4ad5bc77db32a63b5adabee5f90264e2293774a2` | `a43db1b52c0c40ef824f9314993b60c3` | `1df916aff07f438794e7ff7bf436b727` | [switch_results](switch_results.json) |
| world-assembly | 58 | `bee98a922ca6e20e380e7a8718b0b7c427f7952a` | `5267a6ea76e04c1abe8eae1501d4341b` | `b3e28635c06340d4a1476fb754daa266` | [assembly_results](assembly_results.json) |
| world-mounted | 36 | `6139e0795e347856ed0389f855f11557e0f9324b` | `3ee3eb0160d04d948a7d4806a2e5e5c4` | `b9caba5ebcc44f5e83a6e4a2314c14b6` | [mounted_results](mounted_results.json) |

## Tests and adverse results

* The exterior study repeated 34 rotor and pendulum checks, 17 clock checks, eight timing checks, 19 phase checks, three tungsten checks and 11 local checks. The four exterior tests also passed.
* Job `65e51c3c0f3c4c839c00881a9b7ecc4d` failed the original assumption about reduction of the 54 printed periods. Keep the tests flag on world-tu. The later world-periods tests independently checked both discrepancies, the labels in the plots and the published strength conversion. All five torsion and three period tests passed at that revision. See [the reduction check](tables.md).
* All four curvature, four switching and three assembly tests passed. The first assembly comparison missed the 0.001 ppm refinement condition in all fourteen geometries. Its flagged reduction stays in the archive. The mounted study reuses the order-eight results, repeats the condition at higher order and extends the inequality to the mounted volume. Both additional tests passed and the reduction has no flags.
* The registered regression uses the existing general replay recipe named for J0651. It passed 980 unit tests. Both ideal and stage-survival recorded 9,284 observations in 261 cases, with 132 shared passes, 33 reference-only passes, 83 shared failures and 13 candidate-only passes. Both parity ledgers retain 52 open entries. The four measurement and parity jobs report discrepancies as expected. None of the subsequent diagnostic runs changed the scored simulator, its errors or its inputs.

## Collect existing evidence

Run at the project root. Each summary retains the input job IDs and hashes. The study commands also list individual verdicts and nodes. The fetch commands save the scheduler envelopes in `build/brain-compute/results/`. The archived JSON files contain the corresponding summary data.

```sh
python3 -S -m rip_queue.client studies 30173f74e9e54a33a43c5159b50f2d0a --json
python3 -S -m rip_queue.client fetch 14ec4e7406af413584f96288cb87fea6
python3 -S -m rip_queue.client studies 0955f1884d2e456e9813678f6c376cd9 --json
python3 -S -m rip_queue.client fetch 673ec3da0c7644139c842d3cdc72519b
python3 -S -m rip_queue.client studies 60cd5448f51c4405b82212367c76b94c --json
python3 -S -m rip_queue.client fetch a5f94a093b99434b825e258eb5a53177
python3 -S -m rip_queue.client studies ba07fa6752b040c9832a5ca072eb8fc4 --json
python3 -S -m rip_queue.client fetch 089eb113b8a24c3e9ef420107155e592
python3 -S -m rip_queue.client studies c40827aff0244359a6e86e2e5cc92edd --json
python3 -S -m rip_queue.client fetch 0dd12c53f2e948558fab8318770fa235
python3 -S -m rip_queue.client studies a43db1b52c0c40ef824f9314993b60c3 --json
python3 -S -m rip_queue.client fetch 1df916aff07f438794e7ff7bf436b727
python3 -S -m rip_queue.client studies 5267a6ea76e04c1abe8eae1501d4341b --json
python3 -S -m rip_queue.client fetch b3e28635c06340d4a1476fb754daa266
python3 -S -m rip_queue.client studies 3ee3eb0160d04d948a7d4806a2e5e5c4 --json
python3 -S -m rip_queue.client fetch b9caba5ebcc44f5e83a6e4a2314c14b6
```

## Repeat a study if its inputs need verification

Use the relevant pinned command below. Later studies read selected earlier receipts already committed at their own revisions. The first torsion command deliberately reproduces the original failed assumption.

```sh
python3 -S -m rip_queue.client start world-exterior --revision 455554021a94879ed7a0ba936bfbbf7d1f513a8a
python3 -S -m rip_queue.client start world-tu --revision 5eb68923bf4b7f7227ac69c3b908f092c701e75a
python3 -S -m rip_queue.client start j0651-debug-regression --revision 5eb68923bf4b7f7227ac69c3b908f092c701e75a
python3 -S -m rip_queue.client start world-periods --revision 45247981325abc71c389b1cbde146d971ec38085
python3 -S -m rip_queue.client start world-curvature --revision 482c656514d83d5514569f3cc103318820ea291a
python3 -S -m rip_queue.client start world-switch --revision 4ad5bc77db32a63b5adabee5f90264e2293774a2
python3 -S -m rip_queue.client start world-assembly --revision bee98a922ca6e20e380e7a8718b0b7c427f7952a
python3 -S -m rip_queue.client start world-mounted --revision 6139e0795e347856ed0389f855f11557e0f9324b
```
