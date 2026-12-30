# Tests, controls and reproduction

[Study](README.md) · [Proof](math.md) · [Access change](switching.md) · [Recordings](opto.md) · [Dependencies](inventory.json)

## Issued comparisons

On 30 December 2026 UTC the team recorded the [matched controller predictions](protocol.md) at working revision 3c744e3b5b before implementing the gate, word and meter studies. The [archive plan](opto-plan.md) at ae325bffbe preceded scoring spike latencies. The paper's interpretation, directory metadata and relevant export code were already known. The [switching challenge](switch-plan.md) at a4c624d0d1 followed the fixed-command results and preceded the switched trials. The separate-frequency interval, independent spike recount and balancing checks are additional analyses. These working revisions record internal chronology. The public edition includes the exact assessed inputs and hashes for reproduction. There was no independent data holdout.

| Evidence | Worker revision | Jobs | Scope |
|---|---|---:|---|
| [Single contact](relaycut.json) | e71e1c83c1 | 10 | 3,072 contacts, delays to 68 ticks round trip |
| [Whole histories](relayword.json) | e71e1c83c1 | 9 | 8,736 orientation and gate combinations, alphabet sizes 2 through 8 |
| [One pointer](relaymeter.json) | e71e1c83c1 | 18 | 512 three-contact triples, nine retention values |
| [Mouse archive](relayopto.json) | b052ba9d79 | 13 | All 11 session folders with the four stimulation conditions |
| [Changing commands](relayswitch.json) | 2eb6488504 | 12 | 584 triples, latch and replacement controls, ordinary channels through four contacts |
| [Replay and extra checks](relayverify.json) | d30225ea38 | 18 | 52 arms and 19 tests repeated, 250 optimization endpoints and 106 timing contrasts |

All 80 jobs completed. No final reduction flagged an implementation inconsistency. The longer-delay prediction failed in the [mouse comparison](opto.md). There is no calibration against a measure of consciousness. These studies add no reference passes to the simulator.

* [Single contact](cut_study.py) includes all unary return tables, local truth tables, the early blank record, hidden common sign, independent replay and both orientations. Of 128 tested cases per delay, 16 give a sufficient return, 16 cancellation, 48 local changes and 48 no change.
* [Pairs](word_study.py) compare all 16 ordered command pairs and enumerate all 1,024 adaptive second commands at two deadlines. At three deadlines both groups give 432 of 1,008 at each deadline, yet 336 versus zero at all three. A separate unconstrained linear program over two distributions of triples imposes equal pair tables. The largest equality residual is below $2.3\times10^{-16}$. The exact bound follows from counting equalities. The separate-frequency check in [verification](verify_study.py) solves both endpoints on the quarter grid with zero reported discrepancy.
* [Meter](meter_study.py) uses 64 mask pairs at three contacts. Tying the masks gives 56 wrong expectations among 512 triples. Independent replacement gives both two-contact groups a mean of $1/16$. At half retention per gap the difference is $1/12$, compared with $1/6$ in the [switched experiment](switch_study.py).
* [Spike scores](opto_study.py) use aligned event times. The additional [balanced recount](balanced.py) uses rational histogram overlap and a separate bin search. This remains a same-team check on the same exported records.

## Replay outside the project queue

From the repository root with Python 3.12, NumPy and SciPy installed, run the four mathematical studies with

~~~sh
python3 -m foundations.agency.through.relay.reproduce
~~~

For the recording comparison download the [processed v1 archive](https://doi.org/10.6084/m9.figshare.28440311.v1), file 52456058, to the path below. The [preparation](prepare.py) checks the deposited file checksum and rebuilds the [session index](sessions.json) and [input manifest](../../../../rip_queue/datasets/agency-rebound.sha256). It reads plain numeric arrays and CSV labels, keeps the original spike latencies from −500 to 400 ms and trial IDs, and never loads pickled objects. It expects a little-endian machine. The compressed file digest can depend on the compression library. Each session also carries an uncompressed digest. Preserve the issued manifest when replaying.

~~~sh
mkdir -p build/agency-relay
curl -fL https://ndownloader.figshare.com/files/52456058 -o build/agency-relay/tmpOptoSharing.zip
python3 -m foundations.agency.through.relay.prepare
python3 -m foundations.agency.through.relay.reproduce opto
python3 -m foundations.agency.through.relay.reproduce verify
~~~

The final command includes the model replays, the recordings, the separate-frequency optimization and the additional trial controls. [Replay](reproduce.py) compares all recorded results and audits after checking source hashes. Floating-point comparisons use an absolute tolerance of $10^{-14}$. Exact counts and rational strings must match. A different solver can return different small residuals. Record them before drawing any scientific conclusion.
