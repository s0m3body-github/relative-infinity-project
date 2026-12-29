# Evidence and reproduction

[Study](README.md) · [Physical law](proof.md) · [Faults](filters.md) · [Observations](observations.md) · [Dependency inventory](inventory.json)

29 December 2026 UTC. Seven scheduled studies on Brain, D1 and D2. The dependent reductions returned no execution discrepancies. Their checks test arithmetic, coverage and preservation of controls. Scientific uncertainty remains even when those checks pass.

| Study | Jobs including review | Evidence |
|---|---:|---|
| agency-throughreturn | 34 | [All 65,536 gates, six distances, five routes](throughreturn.json) |
| agency-throughtag | 34 | [435,897 mixtures and 512 comparisons of two physical settings](throughtag.json) |
| agency-throughfilter | 34 | [11,968 parameter settings with both endpoints and a fifteen-line word check](throughfilter.json) |
| agency-throughscreen | 22 | [Participant-level analysis with aggregate release](throughscreen.json) |
| agency-throughaudit | 22 | [Independent arithmetic and different linkage rule](throughaudit.json) |
| agency-throughoptics | 8 | [Published timing accuracy and sensitivity examples](throughoptics.json) |
| agency-throughreplay | 7 | [Source hashes, 142 trial arms and 32 test executions](throughreplay.json) |

The [first registration](https://github.com/s0m3body-github/relative-infinity-project/commit/974ed755) preceded trial scoring. The paper's aggregate findings, a previous threshold analysis and the limitations of the plotting lists were known. The [binary calibration](https://github.com/s0m3body-github/relative-infinity-project/commit/ced64283) followed the first circuit examples. The [vote bounds](https://github.com/s0m3body-github/relative-infinity-project/commit/07ef18c4) preceded that enumeration. The [linkage audit](audit-plan.md) and [optical example](optics.json) are retrospective. None is a new human experiment.

### Controls and limitations

* The replicated initial branches include the previous aligned-gate tests and the prior opposite-report threshold checks. The archived results distinguish the number of predictions changed by flipping B's switch from the number of test pairs for which the two task cells contain different values. Only the former checks remote influence.
* An unrestricted hidden wire can counterfeit all four commanded frequencies. A refreshed hidden state can make a paired test useless. The high-error extrapolation of the moment construction yields a negative mass. Keep these cases.
* The initial byte request for a short earlier recording returned HTTP 416. The downloader now checks its object length and keeps the failed window in the index. It does not choose another segment. A second earlier file contains a flat channel. The [audit](throughaudit.json) independently reconstructs all sign streams and directional gains and preserves the earlier reduction. Both implementations share source and report metadata. Reproduction on the same recordings supplies no new participants.
* The optical check includes chance and shifts by one and two reported standard errors. It uses no reconstructed trial counts. The reported uncertainty has no role in the structural proof. There is no empirical credit towards a new law of physics.

### External reproduction

Use Python 3.11 or later from the repository root. No third-party packages are needed for these studies. The portable runner checks source hashes, reruns the tests and component arms, recomputes reductions and compares the issued results (absolute tolerance $10^{-14}$ on floating values). The final replay receipt records those operations. In the scheduled replay the part named *tests* executes the entire first study.

~~~sh
python3 -S -m foundations.agency.through.reproduce return tag filter optics
~~~

To include the human archive, use a fresh build directory. The [data preparation](prepare.py) retrieves the versioned file list, original headers, anonymous inclusion information and plotting script. It requests about 3.8 GB of byte ranges from the public S3 mirror. Only the four original, de-interleaved channels are retained for each full window. The [index](files.json) pins header, script, participant and window SHA-256 values. The [scheduler manifest](../../../rip_queue/datasets/agency-eeg.sha256) must match. The S3 path is unversioned, so a change can interrupt reproduction even if the filename stays the same. No EEG binary or per-person score table is redistributed here.

~~~sh
python3 -S -m foundations.agency.through.prepare
python3 -S -m foundations.agency.through.reproduce screen audit
~~~

The [paired screen](screen.py) and [second implementation](audit.py) operate on the same 144 full windows. The second uses integer IEEE-754 fields in units of $2^{-149}$. It scores each held-out observation separately. The public evidence excludes private job receipts and individual EEG result rows. The [input archive and attribution](observations.md) and the [reader](reproduce.py) suffice to reconstruct the comparison. The printed input names concatenate task and run number. For example, sed2 denotes sed run 2 and sed22 denotes sed2 run 2 in the index. The unabridged archive path is authoritative.
