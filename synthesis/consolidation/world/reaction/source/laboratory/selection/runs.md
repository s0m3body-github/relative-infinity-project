# Node handoff for the atom selection tests

23 December 2026 · [Findings](README.md) · [Earlier laboratory batches](../runs.md) · [Shared scheduler](../../../../../../../ansible/README.md#queue-a-whole-study)

Collected the earlier measurements and the centred-width study before submission. The calculations ran through the shared scheduler on Brain, D1 and D2. Each JSON archive below is the summary.json data returned by a verified scheduler fetch. The inputs fields record the parent job IDs and their digests. The main measurement and parity suites still use the registered models.

| Study | Private revision | Study ID | Comparison job | Record |
|---|---|---|---|---|
| world-selection | `b09443b87a6b281d18910bb5ae244b0d3365bf84` | `d40dc138ea4149d5a4ea09ea4f686571` | `644854f74a404c09a03feff734f8886e` | [bounds_results](bounds_results.json) |
| world-pulse-selection | `2ecff902d123ad4cd694c9bdc1779c61355d54d3` | `3821ea46a4cc44a3b80b8d663912988a` | `47763c8ccc7348afa52b833d438ebd2a` | blocked by eight parents |
| j0651-debug-regression | `2ecff902d123ad4cd694c9bdc1779c61355d54d3` | `4b089487e20a4658888253c4c86ec2f0` | `1fd16f62c960476d949df427808916e8` | [regression](regression.json) |
| world-pulse-recheck | `753afc5b425a5cb822b5a6776853af9ffb61d644` | `e7dfbb9c051a4aa7944505288bd612bf` | `2fd0ed4d5ae043d5a659bbd4bf96e898` | [pulse_results](pulse_results.json) |
| world-pulse-count | `2cfd6bd724fd450e259ce04911755da7e01ec497` | `1ccc9820f5a348bdbd849e954dc5e7ce` | `f939c51b99c94f18a45e3c3637febb7b` | [count_results](count_results.json) |
| world-pulse-refine | `9d29fc58d7b9c1127543a48ab088a67acb94c203` | `76c77f0ee8fd468296b345a5ec2ec04a` | `ddfa2e6e9bc64d3c8c924b066cc5f8f3` | [refine_results](refine_results.json) |

## Completion and recovery

* All 197 velocity-bound jobs completed, including the 8 local checks, 8 Stanford timing checks, 17 clock and exchange checks, six original phase cases and the path-population case. The archive retains the exact earlier drift, surveyed reference, rear-bisector and population controls.
* The original pulse study completed 149 parents. Eight biased preparations with ideal braking failed when the first-pulse inversion could not reach a reported population. Their first reduction was blocked. The new nine-job study repeated only those eight preparations and the expanded six-test group. The corrected comparison job shown on the recheck row was submitted separately with 148 unchanged parents and the nine new ones. It verifies source digests, grid membership, one revision per group and unique settings. It retained every failed population target. The exchange checks and memory plus three-cloud checks passed. The full pulse template at 753afc5 can run all inputs at one revision.
* The six standard regression jobs finished. The 976 unit tests passed, with 260 cases, 8,926 readings and 55 open parity targets in each preparation. The measurement and parity jobs record the pre-existing gaps. This regression ran on the registered simulator at 2ecff90. The later edits affect only the separate research study, its scheduler templates and documentation.
* All 62 count jobs finished. The original 0.0960 µs change exceeded the 0.08 µs resolution criterion and the record retains that flag. The 92-job comparison separated pulse and velocity resolution and checked the original figure reconstruction. It passed without changing the criterion. All physical discrepancies remain visible. There is no outstanding job.

## Collect existing evidence

From the repository root, issue the status and fetch commands below. Each completed comparison writes build/brain-compute/results/JOB.json. Read its .files["summary.json"].data member.

~~~sh
python3 -S -m rip_queue.client studies d40dc138ea4149d5a4ea09ea4f686571 --json
python3 -S -m rip_queue.client fetch 644854f74a404c09a03feff734f8886e
python3 -S -m rip_queue.client studies 3821ea46a4cc44a3b80b8d663912988a --json
python3 -S -m rip_queue.client studies 4b089487e20a4658888253c4c86ec2f0 --json
python3 -S -m rip_queue.client fetch 1fd16f62c960476d949df427808916e8
python3 -S -m rip_queue.client studies e7dfbb9c051a4aa7944505288bd612bf --json
python3 -S -m rip_queue.client fetch 2fd0ed4d5ae043d5a659bbd4bf96e898
python3 -S -m rip_queue.client studies 1ccc9820f5a348bdbd849e954dc5e7ce --json
python3 -S -m rip_queue.client fetch f939c51b99c94f18a45e3c3637febb7b
python3 -S -m rip_queue.client studies 76c77f0ee8fd468296b345a5ec2ec04a --json
python3 -S -m rip_queue.client fetch ddfa2e6e9bc64d3c8c924b066cc5f8f3
~~~

## Reproduction

Check for existing submissions first. Launch only where new calculations are warranted. Each study except the historical recheck includes its own dependent reduction.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start world-selection --revision b09443b87a6b281d18910bb5ae244b0d3365bf84
python3 -S -m rip_queue.client start world-pulse-selection --revision 753afc5b425a5cb822b5a6776853af9ffb61d644
python3 -S -m rip_queue.client start j0651-debug-regression --revision 2ecff902d123ad4cd694c9bdc1779c61355d54d3
python3 -S -m rip_queue.client start world-pulse-count --revision 2cfd6bd724fd450e259ce04911755da7e01ec497
python3 -S -m rip_queue.client start world-pulse-refine --revision 9d29fc58d7b9c1127543a48ab088a67acb94c203
~~~

The historical recheck used the following dependency list. For a fresh replay of the pulse test the single revised study above is sufficient.

~~~sh
mkdir -p build/one-rule
python3 -S -m rip_queue.client studies 3821ea46a4cc44a3b80b8d663912988a --json > build/one-rule/3821ea46a4cc44a3b80b8d663912988a.json
python3 -S -m rip_queue.client studies e7dfbb9c051a4aa7944505288bd612bf --json > build/one-rule/e7dfbb9c051a4aa7944505288bd612bf.json
python3 -S -m rip_queue.client submit world-pulse-selection-score --revision "753afc5b425a5cb822b5a6776853af9ffb61d644" \
  $(jq -r '.stages[0].jobs[] | select(.status=="completed" and .parameters.part!="tests") | "--after " + .id' build/one-rule/3821ea46a4cc44a3b80b8d663912988a.json) \
  $(jq -r '.stages[0].jobs[] | "--after " + .id' build/one-rule/e7dfbb9c051a4aa7944505288bd612bf.json)
~~~

The controller inspected the archived articles and prepared the vector coordinates. [Source provenance](extraction.md) gives the page, file checksum, raw scales and transforms. The nodes converted the raw coordinates, performed all numerical tests, predictions and reductions, and compared the two registered preparations. The public release is unchanged.
