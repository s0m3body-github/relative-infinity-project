# Evidence for binding transport

[Overview](../README.md) · [Derivation](../derivation.md) · [Reproduction commands](../README.md#try-the-test)

The three forecasts were published in sequence on 25 December 2026. Each later forecast used the earlier findings. The supplied two-law grid was known before all three. The new predictions concern the coefficients of numerical errors, the stability of a specific dynamics and the changes of a scalar current between frames. All are mathematical checks.

| Public forecast and GitHub push time, UTC | Prior information | Reviewed evidence |
|---|---|---|
| [First forecast](https://github.com/s0m3body-github/relative-infinity-project/blob/c068e6fd47ad3c5affc51b25ee21672b0a040f19/quantum/electron_current/radiation/moving/transport-protocol.md) · [23:26:00](../../transport-push.json) | [Supplied note](../reference/RI_binding_note.pdf), [code](../reference/RI_binding_check.py) and [120 cases](../reference/RI_binding_grid.csv) | [Motion, three probes, charge](transport.json) · all registered comparisons passed |
| [Stability forecast](https://github.com/s0m3body-github/relative-infinity-project/blob/3485635f4e4da4a65773dd2c6acdfba315a29a75/quantum/electron_current/radiation/moving/transport/stability-protocol.md) · [23:33:17](../stability-push.json) | Positive temporal coefficient and the positive-branch result | [Additional pole and spatial alternative](stability.json) · one failed control |
| [Two-frame forecast](https://github.com/s0m3body-github/relative-infinity-project/blob/f4afc037b95063bd0372a60e3203499b42e24861/quantum/electron_current/radiation/moving/transport/transfer.md) · [23:37:10](../transfer-push.json) | The extra filter-only test failed at $Q=0.5$ | [Five new cases and one retrospective check](frame.json) · 36 comparisons passed |

Each JSON file contains `sources` with input digests, `inputs` with parent packet digests, `results` keyed by comparison, `audit` with aggregate checks and `flags` with adverse outcomes. The full replay verifies source digests and rechecks the decisions. Last-bit identity across platforms is unnecessary for these tolerances.

## What to inspect

* **Original comparison.** The supplied checker was run unchanged. Its centered grid of 512 points per inverse pitch had previously failed the 0.4% binding slope screen at $P=0.35$ as documented on page 6 of the note. The checker uses 1,024 there. We retained that history. A separate [panel calculation](../model.py) of the 120 cases differed from the supplied data by at most $6.88\times10^{-14}$ in energy or any of the three rates. Over 240 moving states, 720 normalized responses from explicit perturbations agreed with the derivatives within $1.86\times10^{-10}$. See `replay`, `grid-0-1-4` and `audit.grid` in [transport.json](transport.json).
* **Small residuals.** The [decimal solver](../precision.py) uses 52-digit arithmetic, a direct solve for the shell shift and Gauss–Legendre panels at orders 32 and 48. At $P=1$ the fourth-order energy and binding slopes were $-0.00007208602$ and $0.0027628502$ against $-0.00007207437$ and $0.0027627375$. At $P=0.35$ they were $-0.00007207366$ and $0.0027627077$. The last step was $1/128$ to $1/256$. Inspect `four-low`, `four-high`, `six-low`, `six-high`, `equal` and `charge`. The first score converts deviations to binary floats, so some refinement differences there round to zero. The levels retain decimal strings.
* **Charge and stability.** At $h=1/4,Q=0.5$ from rest, leaving out the spatial correction's current gave a contracted residual $5.16\times10^{-8}$ against $-3.32\times10^{-16}$ with that current. The [replacement](../stability.py) was checked at 1,950 zero-energy sample points. Its minimum rest margin was 1.91857 and the minimum zone-edge coupling was 0.17227 or larger. Its 180 normalized response checks agreed within $1.53\times10^{-10}$. Its largest contracted residual was $3.72\times10^{-16}$ in 40 readings. At pitch $1/64$ the largest form factor difference from the numerical reference was $9.09\times10^{-15}$ or less. That comparison is near the precision of the reference. The small-error conclusions use decimal quadrature.
* **Preserved failure.** In [stability.json](stability.json), `results.charge.fine.tests.filter` records 0.44410 of the original spatial-only scale against the executable tolerance of 0.02. The written zero forecast covered `hop`, which passed. The hypothesis introduced after seeing this miss is tested separately in [frame.json](frame.json). None of the earlier decisions were rescored.
* **Withheld transfers.** In the [two-frame calculation](../transfer.py), `fixed` inserts continuum energies, `filter` solves the filtered pole and `hop` includes the spatial hop. The largest error in matching the squared transfer was $5.27\times10^{-33}$. Omitting the antisymmetric term missed the predicted initial-rest coefficient by 20.96%, 2.78%, 11.46%, 1.76% and 4.50% for `higher`, `light-low`, `light-high`, `heavy-low` and `heavy-high` respectively. Each percentage uses the predicted correction as its denominator.

The [simulator replay](regression.json) passed 1,015 tests. At both preparations the 261-case register retained 132 joint passes, 33 project misses against reference passes, 13 converse cases and 83 joint gaps. The scalar exercise adds no empirical vote. The four supplementary microwave comparisons and earlier [ion observations](../../README.md) keep their separate assessments.

## Provenance

The analysis used Python 3.12 with NumPy 1.26.4 and SciPy 1.16.3 on the shared research pool. The IDs below refer to research runs. The public forecasts above are separate GitHub commits. Each row includes the dependent review in its Brain / D1 / D2 totals.

| Study | Research revision | Study ID | Reduction ID | Jobs |
|---|---|---|---|---|
| [emitter-transport](../study.py) | `1e1438283de58da3de6b5f8f132d8b0ee6d68457` | `e489ad1d6dcb499ca186d547a467bc50` | `356dc47852a9405985e041f56a1bda89` | 12 / 13 / 19 |
| [emitter-stability](../stability.py) | `e8c4a8b1f9b0a12b0db42e2b3a426bf938c6fa81` | `f7d4b5d2d984432eb5b5d5f1963c7daf` | `58fb9ba51c22443e999dc3d1852d8c29` | 1 / 8 / 8 |
| [emitter-frame](../transfer.py) | `f523c82fb2ccedcc69139f6c793ed6c23ea140ea` | `4f2d31d05d5444beb145a44e831c1b8b` | `4f531d0a921849218215a2bb53247742` | 4 / 1 / 3 |

The [portable entry point](../__main__.py) ran both published commands on D2 in job `b06e7a8a832c419f8a0f037d6e3d6b36` at `0b5978284698dc87eb33631d50eda13124b963e1`. All 12 study tests passed and the comparison replay returned exactly the original set of flags. These replays check implementations within the project. Independent scientific review remains open.
