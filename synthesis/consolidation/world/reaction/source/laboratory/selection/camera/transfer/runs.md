# Node handoff for transfer, phase spread and return selection

23 December 2026 · [Findings](README.md) · [Earlier camera study](../runs.md) · [Scheduler](../../../../../../../../../ansible/README.md#queue-a-whole-study)

Collected the completed camera study `39f727402d5d4a5e9c568b636a2f2f4d` at `4928501c28f0813899054c2e4c991039df986b38` and verified its reduction `2cc4c6e0ac724d7e894312ddc60be981` first. The controller extracted the two raw strips from the PDF. All numerical work, including the image measurements, tests and reductions, ran through the shared scheduler on Brain, D1 and D2. Each archived JSON contains the summary from a verified fetch. The inputs fields record the parent job IDs and digests. All follow-ups have been collected.

| Study or recipe | Private revision | Study ID | Reduction | Evidence |
|---|---|---|---|---|
| world-split | `9d486f58b1b7939b0f6e1ea00c3fcab30abcd010` | `2a04e860025746e3a5a315a95b2b5822` | `bb0ac780af4440e3abde979340ad5e11` | blocked by one parent |
| j0651-debug-regression | `9d486f58b1b7939b0f6e1ea00c3fcab30abcd010` | `c9f22a4b2e6848a78ed0066bfd1e5ca4` | `bcecaa3591c84c4e8c69c4d1fb410db1` | [regression](regression.json) |
| world-split-score | `35fa939214b0b58f24dd6465b6f223cb7a8d7dd7` | standalone | `68628507675b47b785358c8b672a0f82` | [split_results](split_results.json) |
| world-ladder | `b042d1680dd5264347a18afa0fc66bf66b3ac382` | `4dd0be0b75134bb4b599a59b1e5f8f1f` | `4b08a9cc630141fda0662640eeda5529` | [ladder_results](ladder_results.json) |
| world-ladder-accuracy | `edaa22ecc1d7504f92c502a5b2be17b1c7c9562d` | `3b8d59f4d68d4162817829a18c6dc898` | `c0044362f1004cacab2e73b4d7ff1c79` | [accuracy_results](accuracy_results.json) |
| world-smooth-light | `a575086025f2b122e6dcbd75f50fd44fecca55ed` | `244d4f75d6764d8db69b62edd5c1d581` | `f945dd77f3354ea7811ecd4c5d8b7371` | [smooth_results](smooth_results.json) |
| world-return-correlation | `6674cbd36374ba1149cc081fc3bfafd26bc7d982` | standalone | `de78b1ad2db54bde91225fb776877ae0` | [return_results](return_results.json) |
| world-return-association | `d4102d72dfb9a1115fdaeb201162746e588e31ce` | standalone | `0db5ce9d48c24decaecfc257d3751ef3` | [association_results](association_results.json) |

## Completion and diagnostics

* The first split study completed 39 parents. Job `00b09418017d4dd6ab6dc1663513e0be` lost the broad peak at fractional height 0.15 under the darkest threshold, deepest floor placement and one-pixel subtraction. The original reduction was blocked. The new reader records unresolved rows individually, fits the remaining samples and requires at least 90% coverage and a resolved half height. Only this one sample was unresolved. At the second revision the replacement was `8f0260a12979408aa5008d9b49bcfbf7` and the six-test group was `95c2850210464c5181461dddb79f1ebd`. The updated reduction retained the other 38 parents, including the clock, timing and phase controls. It checked the source digests, exact grid and revision groups.
* The six registered jobs replayed the simulator. The tests passed 976 of 976. Both preparations retain 260 cases, 8,926 readings and 55 open priority targets. Scientific discrepancies remain. Later revisions change the separate research, documentation and scheduler templates only.
* The 149 ladder jobs completed. Four calibration and test jobs fed 144 independent velocity blocks, followed by a reduction. The original 512-slice doublet check failed at ±1 mm/s. Its maximum probability difference was 1.44048 × 10⁻⁵ against 4 × 10⁻⁶. The original comparison retains that flag. Its physical calculations used 1,024 and 2,048 slices.
* All 56 accuracy jobs completed. The revised tests preserve the failed 512-slice comparison and check both outputs at 2,048 slices under the same criterion. All six tests passed. The independent continuous DOP853 integration assessed 54 pulse settings at four resolutions. At 2,048 slices the maximum difference between two-state methods was 9.003 × 10⁻⁷. The largest probability error against direct integration was 4.551 × 10⁻⁷. The maximum amplitude error was 6.81 × 10⁻⁵ for the longer selector. The selector enters these calculations through its probability. This audit gives no general phase accuracy guarantee for a different interferometer.
* The smooth optical comparison completed 98 jobs including four tests, 48 examples at two quadrature orders and a reduction. The largest fractional contrast change was below 6.34 × 10⁻¹².
* The two standalone return reductions reused all 144 original velocity blocks. Each checked the recorded hashes and passed three tests. The original count replay agreed to 3.34 × 10⁻¹⁶. The second reduction recovered the recorded moments to 4.45 × 10⁻¹⁶. Changing integration resolution moved the bound on normalized counts for normal velocity correlations by less than 0.000004 and the opposite-quantile factor by less than 0.00050. These are sample refinement checks.

## Collection

From the repository root, fetch a completed job and read `.files["summary.json"].data` in `build/brain-compute/results/JOB.json`. Check the status of the blocked comparison separately.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 2a04e860025746e3a5a315a95b2b5822 --json
python3 -S -m rip_queue.client status bb0ac780af4440e3abde979340ad5e11
python3 -S -m rip_queue.client studies c9f22a4b2e6848a78ed0066bfd1e5ca4 --json
python3 -S -m rip_queue.client fetch bcecaa3591c84c4e8c69c4d1fb410db1
python3 -S -m rip_queue.client fetch 68628507675b47b785358c8b672a0f82
python3 -S -m rip_queue.client studies 4dd0be0b75134bb4b599a59b1e5f8f1f --json
python3 -S -m rip_queue.client fetch 4b08a9cc630141fda0662640eeda5529
python3 -S -m rip_queue.client studies 3b8d59f4d68d4162817829a18c6dc898 --json
python3 -S -m rip_queue.client fetch c0044362f1004cacab2e73b4d7ff1c79
python3 -S -m rip_queue.client studies 244d4f75d6764d8db69b62edd5c1d581 --json
python3 -S -m rip_queue.client fetch f945dd77f3354ea7811ecd4c5d8b7371
python3 -S -m rip_queue.client fetch de78b1ad2db54bde91225fb776877ae0
python3 -S -m rip_queue.client fetch 0db5ce9d48c24decaecfc257d3751ef3
~~~

## Reproduction on the shared queue

[Source extraction](protocol.md) gives the raw input commands. Check existing studies before starting new work. The corrected split and ladder templates can each run as a single study. The accuracy study audits the archived original ladder comparison, including the failed low-resolution test. Its pulse implementation is unchanged. The earlier ladder revision in the table reproduces the original failure.

~~~sh
python3 -S -m rip_queue.client start world-split --revision 35fa939214b0b58f24dd6465b6f223cb7a8d7dd7
python3 -S -m rip_queue.client start j0651-debug-regression --revision 9d486f58b1b7939b0f6e1ea00c3fcab30abcd010
python3 -S -m rip_queue.client start world-ladder --revision edaa22ecc1d7504f92c502a5b2be17b1c7c9562d
python3 -S -m rip_queue.client start world-ladder-accuracy --revision edaa22ecc1d7504f92c502a5b2be17b1c7c9562d
python3 -S -m rip_queue.client start world-smooth-light --revision a575086025f2b122e6dcbd75f50fd44fecca55ed
~~~

The historical split recovery reused the following dependencies.

~~~sh
mkdir -p build/one-rule/transfer
python3 -S -m rip_queue.client studies 2a04e860025746e3a5a315a95b2b5822 --json > build/one-rule/2a04e860025746e3a5a315a95b2b5822.json
set -e
NEWREV=35fa939214b0b58f24dd6465b6f223cb7a8d7dd7
for part in ink_48_130_15 tests
do
    python3 -S -m rip_queue.client submit world-split-run --revision "$NEWREV" --param part=$part | tee build/one-rule/transfer/$part.json
done
python3 -S -m rip_queue.client submit world-split-score --revision "$NEWREV" \
    $(jq -r '.stages[0].jobs[] | select(.parameters.part!="tests" and .parameters.part!="ink_48_130_15") | "--after " + .id' build/one-rule/2a04e860025746e3a5a315a95b2b5822.json) \
    $(jq -r '"--after " + .id' build/one-rule/transfer/{ink_48_130_15,tests}.json) | tee build/one-rule/transfer/reduced.json
~~~

To reproduce the last two reductions use the original ladder parents. The reductions explicitly check these archived hashes.

~~~sh
mkdir -p build/one-rule
python3 -S -m rip_queue.client studies 4dd0be0b75134bb4b599a59b1e5f8f1f --json > build/one-rule/4dd0be0b75134bb4b599a59b1e5f8f1f.json
python3 -S -m rip_queue.client submit world-return-correlation --revision "6674cbd36374ba1149cc081fc3bfafd26bc7d982" $(jq -r '.stages[1].jobs[].id | "--after " + .' build/one-rule/4dd0be0b75134bb4b599a59b1e5f8f1f.json)
python3 -S -m rip_queue.client submit world-return-association --revision "d4102d72dfb9a1115fdaeb201162746e588e31ce" $(jq -r '.stages[1].jobs[].id | "--after " + .' build/one-rule/4dd0be0b75134bb4b599a59b1e5f8f1f.json)
~~~
