# Evidence and reproduction

[Study](README.md) · [Assumptions](inventory.json) · [Combined replay](imprintcheck.json)

### Public predictions on 29 December 2026 UTC

1. [Two contacts and counting](https://github.com/s0m3body-github/relative-infinity-project/commit/a2d533436c2c9d5d29a7ee11b8478588103adf88) before the new comparisons. The earlier sign audit was known.
2. [Restricted meters](https://github.com/s0m3body-github/relative-infinity-project/commit/daeef55d042300c36a502b51fd74291c3819acaf) after the first single-gate checks, before the inaccessible-reference runs.
3. [Serial prediction](https://github.com/s0m3body-github/relative-infinity-project/commit/91c25355d204e1070e795e12ec728d32848bc9bf) after the accessible-pointer calculation. The high-dimensional bound and the blind channel argument are analytical extensions.
4. [Partial access](https://github.com/s0m3body-github/relative-infinity-project/commit/785d88284fedbe0dc2eecab7348e1b1e309b62ed) after seeing the paired apparatus and submitting the isolated one, before scoring partial access. The count-failure bound extends the original zero-failure argument.

### Evidence

The six final reductions cover 533 completed jobs across three nodes. The replay matched all 1,109 comparisons and 75 unit tests in 20 studies at the original tolerance. Earlier attempts are recorded separately below.

| Data | Worker revision | Completed jobs | Scope |
|---|---|---:|---|
| [One operation](imprintslot.json) | 85121db4bb | 51 | 49 settings, 18,816 controller branches and 28,032 split tests |
| [Paired inputs](imprintmeter.json) | 296d7fbdd2 | 65 | 63 comparisons, 24 full amplitude runs and 1,248 signed meter checks |
| [Isolated references](imprinthidden.json) | d5b484fef3 | 113 | 111 comparisons, 6,897,300 word pairs and 128 dual bounds |
| [Serial](imprintserial.json) | 7e46a690b2 | 41 | 39 sizes, 174,762 explicit histories, order, noise and angle controls |
| [Partial access](imprintpartial.json) | 296d7fbdd2 | 49 | 400 configurations and 117 challenges to the sector restriction |
| [Replay](imprintcheck.json) | 50d0e91493 | 214 | Five current studies, [six controller studies](../keeper/runs.md) and [nine paired-reader studies](../twins/runs.md) |

Worker revisions identify the computations. The public edition at this page contains their final sources, recipes and evidence. Each archived reduction includes input file digests, the checks and the data partitions. The combined replay stores its verification summary in place of duplicate partitions.

### Failed attempts and repairs

* At 195960afab the zero-access case passed an empty visible register to a routine that also compared two shifted vectors. Python's negative-zero slice selected an empty second vector. The trial workers failed and the study could not reduce. The test job recorded the failure. Revision 2a278c3fa0 represents the empty visible factor as one, with a specific regression at n = 8. The general scoring routine also accepts zero sites in the final edition.
* In the first combined replay e24e1a41ba, 19 studies matched. The paired meter's floor failed the absolute $10^{-14}$ replay check for n = 2,048 and b = 512. The initial paired run ed28ecd973 and replay gave flat-pointer floors 0.0009756097563240473 and 0.0009756097566651079. Both used $1-n(1-c)/2$ where c was a near-unit dot product. The subtraction and multiplication amplified rounding. The exact flat result is $1/1025$.
* For zero-padded normalized amplitudes, $2(1-c)=\sum_j(a_j-a_{j-1})^2$. The new implementation sums these squares directly with accurate summation, giving 0.0009756097560975618. Both flat and sine floors now have closed-form regression tests. The two studies using that source were rerun, then the combined replay. The threshold and the replay tolerance stayed fixed.

### Numerical limits

Fractions and integer counts represent the classical path weights, Hamming volumes and dual certificates. Coherent simulations, operator distances, entropy estimates, tail weights and reported probabilities use floating point. The largest checked discrepancy in the ordered meter was below $2.4\times10^{-13}$ between methods, distinct from comparing the same methods across machines. For very small probabilities use the analytical ratios and saved logarithms. An absolute replay tolerance cannot certify relative precision there. Numerical cases challenge the proofs without establishing them for arbitrary n.

The large runs use finite recurrences. They do not instantiate thousands of qubits. The small runs propagate the amplitudes or enumerate words. Seeded control circuits test inequalities. No step requires a claim about whether nature supplies genuine random numbers.

### Reproduce

From the repository root at this edition with Python, NumPy and SciPy installed, run

~~~sh
python3 -m foundations.agency.through.imprint.reproduce
~~~

Append **slot meter hidden serial partial** to restrict the run to the new work or choose a single name. The [driver](reproduce.py) verifies source SHA-256, reconstructs every requested partition, runs the tests, rejects missing coverage and compares results and reviews with the archives. Project workers use the [scheduled replay](../../../../rip_queue/studies/agency-imprintcheck.json). This is an internal replay. Independent mathematical review, literature assessment and a physical realization remain open.
