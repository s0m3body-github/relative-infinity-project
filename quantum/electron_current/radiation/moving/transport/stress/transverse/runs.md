# Tests of binding, stress and stability

[Main findings](README.md) · [Planar derivation](scalar.md) · [Fermion derivation](coulomb.md) · [Numerical evidence](evidence.json) · [Portable review](../../../../../../../simulator/lab/transverse-review.json)

## What was known before each calculation?

The review supplied the lattice and continuum targets and suggested fermions, independent pressure and a sign test. The [first protocol](protocol.md) was [published](https://github.com/s0m3body-github/relative-infinity-project/commit/26d67235e40afe4afec8c2be2ebcdea2465ed381) on 26 December 2026 at 02:50:14 UTC. [Receipt](forecast-push.json). The positive Coulomb forward values were known from the literature. Regression tests preceded the implementations. OpenAI Codex prepared the extensions and checks. This is a computational investigation within stated models. Specialist review, empirical tests and a microscopic derivation remain open.

**The first comparison failed.** The [first record](discrepancy.json) retains the input hashes, test traceback and all eighteen radial grids, including the six flagged fine grids. The equal-mass result at $z=0.25$ was $+2.62041$ from the numerical state and $-89.36475$ using our transcription of Eq. 33. At zero transfer the reference comes separately from Eq. 41. The disagreement motivated the [amendment](challenge.md), [published](https://github.com/s0m3body-github/relative-infinity-project/commit/0a03f558205325e5d97710944ddd40971aaebd4e) at 02:54:46 UTC. [Receipt](amend-push.json). The original points helped construct the alternative formula. Nine new mass and transfer combinations tested it prospectively.

| Study | Research revision | Study ID | Dependent reduction | Jobs |
| --- | --- | --- | --- | ---: |
| First comparison | `bb0e388b` | `dbdf7f29060b4f93b43b8fb354cd0da2` | `6018b545f154413c82374174ca96054b` | 41 |
| Repetition and challenge | `30ee0dd5` | `c8bf4757b1c04c2084660385bcd6e508` | `e1afb6c9aa67409583d00202519835ca` | 47 |
| Architecture and measurement review | `966b6401` | `a842b9016538434c98af4e12a89d499f` | `e767aa9608fb493faa9888c8bf91ff3e` | 11 |

All three studies ran across Brain, D1 and D2. Counts include dependent reductions. Only the first two studies perform the new physical integrations. The second returned 46 parent records, including a job with 19 passing tests, and no new flags. The check of the printed formula now requires that its discrepancy remain visible. Successful verification of this record does not resolve that discrepancy.

## Reading the evidence

* **One spatial dimension.** Under `results.reference` the scaled dispersion error at pitch $1/16$ is $-5.12804545\times10^{-5}$, tending to $-4.96480768\times10^{-5}$. The extra rest root is $E^2=-9.41689\times10^8$. Its slope and the physical slope have opposite signs. The minimal zero is $2.5995169017778$. The [table](../README.md#the-direct-experiment) separates the recalculated continuum from the earlier ring spectra. The [failed filter control](../../records/README.md) and [missed volume and pitch criteria](../records/README.md) stand.
* **Two spatial dimensions.** The maximum mismatch among the tensor identities at six transfers fell from $1.04\times10^{-12}$ or less at order 16 to $4.45\times10^{-15}$ or less at order 32. The leg sum in the longitudinal channel is $-0.196578$ before the contact. At $Q=0$ improving only one leg gives $D=-0.117759$ or $-4.087843$ on the unmodified pole model. Improving both gives $+1.205602$.
* **Pressure resolution.** We used 96 and 192 nodes in both the radial and transform integrals, $Q\sigma\le12$ and $\sigma=24$. At six widths even the finer minimal moment is $-5.411066$ against $-5.411204$. The integral can look balanced before the second moment converges. At the registered twelve widths all four finer integrals have magnitude below $4\times10^{-17}$, all four moment differences are below $4\times10^{-12}$, and the profiles contain both signs. Omitting the binding stress gives $-0.100295$ or $-0.101308$ in the integrated pressure.
* **Three spatial dimensions.** At equal mass in a box of 36 Bohr radii, 256 intervals per radius give $\mathcal E=-0.99999619$. The matter trace is $+0.99998665$, the field trace $-0.99999237$, and the raw sum $-0.00000572$. The moment gives $D(0)=3.00000572$. Allowing the specified density improvement gives $-4.99999428$. Over the original comparisons the largest minimal D change on exchanging masses was below $1.6\times10^{-14}$ and on enlarging the box below $1.3\times10^{-12}$. The species-specific improvement breaks exchange of the masses alone.

### Additional Coulomb tests

The [independent standard-library implementation](../../../../../../../simulator/lab/transverse.py) recomputes the angular mean by extrapolated midpoint sums. It checks all 33 fine radial comparisons, including both box sizes when available. The largest absolute D discrepancy from the radial grid is below $10^{-5}$ against the $0.002$ tolerance. For the nine additional points the candidate expression and differentiated trace agree within $1.3\times10^{-14}$. These are observed floating-point discrepancies, without rigorous roundoff enclosures.

| First mass fraction | $z$ | Radial solution | Printed convention | Candidate |
| ---: | ---: | ---: | ---: | ---: |
| 0.1 | 0.5 | 7.839563 | −36.794665 | 7.839564 |
| 0.1 | 1.5 | 4.398485 | 3.770866 | 4.398495 |
| 0.1 | 3.5 | 2.037982 | 2.221928 | 2.037988 |
| 0.3 | 0.5 | 2.867213 | −16.298098 | 2.867211 |
| 0.3 | 1.5 | 1.524289 | 1.335184 | 1.524292 |
| 0.3 | 3.5 | 0.456561 | 0.571594 | 0.456564 |
| 0.5 | 0.5 | 2.267810 | −13.841116 | 2.267808 |
| 0.5 | 1.5 | 1.158847 | 1.024393 | 1.158849 |
| 0.5 | 3.5 | 0.222462 | 0.329053 | 0.222465 |

At equal mass and $z=0.001$, the printed convention gives $-7{,}989{,}719.46$ and the analytic trace gives $2.99842941$. See `audit.small` for all three small-transfer checks. The [derivation](coulomb.md#open-question-about-eq-33) states the specific factor to challenge. Source fingerprints identify the copies inspected.

| Source | SHA-256 |
| --- | --- |
| [Freese, journal PDF](https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevD.111.034047/fulltext) | `8db5f4bd71b206526ce98efe9c371ce9b3ea34f86861ac0870f17c464c713d2e` |
| [Preprint](https://arxiv.org/pdf/2412.09664) | `1daa957f1e10383b7ae7f0dbda32bbef4023d64507796bbe76dad5e2dbf0aa34` |

## Reproduce from a public checkout

With Python 3.12 the first two commands check the archives and replace the scalar improvement while holding each pole model fixed. The [review](../../../../../../../simulator/lab/review.md) also records a full replay of both historical preparations. No additional measured case was scored.

```sh
python3 -S -m simulator.lab verify transverse-stress.v1
python3 -S -m simulator.lab intervene minimal-scalar-stress.v4 --replace-with improved-scalar-stress.v4
```

For fresh integrations use the [ring environment](../records/README.md#reproduce-from-the-public-checkout) with NumPy and SciPy. The project cluster runs [the study](../../../../../../../rip_queue/studies/transverse-stress.json) and its reduction through the shared scheduler. An external reviewer can use the trial functions directly from the repository root.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 - <<'PY'
from quantum.electron_current.radiation.moving.transport.stress.transverse import study
rows = {key: study.evaluate(key) for key in study.PARTS}
audit = study.review(rows)
flags = {key: row["flags"] for key, row in rows.items() if row["flags"]}
print(flags, audit, rows["pair-5-36-256"]["points"][1])
if flags or audit["flags"]:
    raise SystemExit(1)
PY
```
