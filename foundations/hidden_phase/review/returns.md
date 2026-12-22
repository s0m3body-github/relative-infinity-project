# Which readings cost another label?

22 December 2026 · [Open review](README.md) · [Earlier prediction](prospective.md) · [Twelve starting positions](offset-field.md) · [Replay](returns.py)

At time 2400 a moving detector could use a single prediction for phase indices 14.5234375 and 13.53125 at z = 1.3. At the next scheduled reading, time 2416, their difference reached **2.02906 percentage points**. Even the best common prediction would miss one of them by more than one point. No other sample in their 276-reading record crossed that boundary.

This was one of four errors in a forecast made from the initial spectrum. Three recur on all three grids. One changes with the grid. The distinction matters because a single reading can invalidate a proposed label for the whole history.

![Four pairs of field and pulse histories with a two-point decision line](crossings.svg)

## A moving window on two sides of the matched speed

The [frozen forecast](data/launch-forecast.json) chose 21 new compact preparations and twelve launch positions before propagation. Each observation measures the charge within 12 units of the receiver divided by the total 2.4. The receiver follows the stored speed for phase index 14. Its starting point is the predicted displacement at that index minus the offset z. A zero offset means alignment with the predicted pulse. The receiver starting at the spatial origin has z near 4.86716.

We compared three faster inputs with 18 slower inputs at each position. The protocol deliberately selected close calls. The resulting 648 decisions share inputs and times. The error counts apply to this selected panel. The readings run from 400 through 4800 in steps of 16. The allowed error is one percentage point per prediction. A pair needs separate labels if any difference exceeds two points.

| Prediction | Largest absolute reading error, pp | Missed distinctions | Spurious distinctions |
|---|---:|---:|---:|
| Each input’s own pulse shape, velocity and shift | 0.62883 | 4 | 0 |
| Common shape and shift, each input’s own velocity | 2.18779 | 5 | 4 |

The full forecast improved both prespecified scores. The smallest opposite-side difference over pairs, taking the maximum over time for each pair, was 0.86298 points at alignment and 10.17310 at the origin. Among these twelve positions the smallest occurred at z = 0.5, with 0.70624 points. Only one of the four misses belongs to the 18 pairs at their own selection positions. [All signed errors and selected comparisons](data/launch-score.json)

## The four missed distinctions

The entries are absolute peak differences in **percentage points**. Phase indices multiply π/16. The last column counts readings over the two-point limit on the fine mesh.

| Phase indices | z | Forecast | Coarse | Medium | Fine | Peak time | Readings over |
|---|---:|---:|---:|---:|---:|---:|---:|
| 14.5234375, 13.53125 | 1.30 | 1.69338 | 2.00617 | 2.02537 | 2.02906 | 2416 | 1 |
| 14.7109375, 13.4765625 | 0.75 | 1.81660 | 2.02052 | 2.04216 | 2.04633 | 2208 | 3 |
| 14.9140625, 13.3515625 | 0.92 | 1.91674 | 2.24874 | 2.22666 | 2.22238 | 2432 | 9 |
| 14.9140625, 13.390625 | 0.75 | 1.77666 | 1.97512 | 1.99704 | 2.00129 | 1984 | 1 |

**All four field differences were below threshold at the forecast’s own peak time.** At the actual field peaks the two signed errors reinforced one another. The first three margins exceed twice the largest medium-to-fine change of an individual reading. The last margin is only 0.00129 point. The largest change on varying space alone exceeded the combined mesh change in a separate six-input control. Refinement can involve cancellation.

Here and below, the sensitivity scales describe these numerical records. They give no error guarantee for the continuum equation. The nonlinear solver imposes reflection symmetry. See the independent two-field check below.

The [post hoc sampling checks](data/crossings.json) repeat both predictions and readings on subsets. Either choice of every second reading leaves three of the four misses. Averaging over five consecutive readings leaves one, but changes three field decisions. Each such change defines a different instrument. The original score stays fixed.

## From pair decisions to a message for every input

A label must work for all members of its group. We require every pair in the group to stay within two points at each reading. The midpoint between the extrema then supplies a common prediction. [Exact graph colouring](chromatic.py) minimizes the number of labels for the recorded floating-point data. This includes pairs travelling on the same side of the reference speed.

| Offset z | 0 | 0.25 | 0.5 | 0.75 | 0.92 | 1 | 1.3 | 1.6 | 2 | Origin | −1 | −2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Forecast | 14 | 15 | 13 | 16 | 14 | 13 | 13 | 16 | 16 | 16 | 16 | 15 |
| Field | 14 | 15 | 13 | 16 | 15 | 13 | 14 | 16 | 16 | 16 | 16 | 16 |

**One new distinction changes the message at z = −2.** An [additional audit](data/all-pairs.json) compared all 210 pairs at each of the twelve positions. The forecast and field disagreed on five edges in total. The fifth pair has indices 13.53125 and 13.546875. Both pulses are slower than the receiver. Its predicted peak was 1.98812 points at 2560. The field reached 2.02793 at 2608. This single change raised the count from 15 to 16. It falls outside the original 648 decisions.

At z = 0.75 the two missed distinctions together leave the count at 16. A change to which inputs may share a prediction can leave the number of labels unchanged. All twelve fine counts stayed fixed under the corresponding medium-to-fine sensitivity check. All twelve fit in four bits. The linear readings for the same schedules need only one label.

## The earlier 45-input comparison

The [five-deadline protocol](prospective.md) tested two overlapping panels. The geometric 19 and uniform 33 share seven inputs. The earlier text says five. The input formula and solver already used all 45 distinct preparations. The histories here use five scheduled observations through laboratory time 6400, each with a reporting deadline of 1.11 times its time plus 12.

| Cumulative Thirring labels at one-point tolerance | 400 | 800 | 1600 | 3200 | 6400 |
|---|---:|---:|---:|---:|---:|
| Uniform, moving from the origin | 1 | 4 | 14 | 24 | 28 |
| Uniform, distributed array | 10 | 16 | 26 | 32 | 33 |
| Geometric, moving from the origin | 1 | 2 | 4 | 4 | 6 |
| Geometric, distributed array | 5 | 5 | 6 | 8 | 9 |

The stationary nonlinear receiver and all the linear views took one label throughout these two sampled histories. All three meshes agree on the primary counts. At 6400 the uniform moving count has a sensitivity range of 28–29 using the largest medium-to-fine change for that history. [Counts for both laws, three grids and three tolerances](data/panel-counts.json)

At 6400 the [corrected pole conversion](norming.md) gave lower local relative field error than each alternative on **all 45 inputs**. The worst errors were 1.224% for the correction, 25.499% for the old conversion, 12.115% without the phase at spectral zero and 35.946% without the radiation factor. Both complex channels enter the norm within six units of the predicted centre. No phase, position or amplitude was adjusted. The intensity labels never use this phase information. [Field residuals and controls](data/panel-score.json)

## The independent solver caught an error at the grid boundary

The sensitive pair at 14.8125 and 14.875 stayed within two points through 1600 on five additional mesh choices. Its finest Fourier-integrated difference was 1.98727 points. **Four reflection checks failed** in the independent two-component solver. Both inputs at 800 and 1600 exceeded the original field threshold of 10⁻⁸. The earlier simulation evolved a single component and imposed reflection on the other. [Original failed checks](data/sensitive-score.json)

An even periodic grid represents the two ends of the interval with one sample. Increasing the domain separates those two physical locations. Ordinary zero padding leaves the old value on the left and zero on the right. A reflection-symmetric field can therefore acquire an asymmetry before the next time step. Splitting the old amplitude equally between both ends with weight 1/√2 preserves the squared norm and commutes with reflection. Dropping that sample also preserves symmetry and loses its charge.

For index 14.8125 at eight cells per unit, the first expansion alone changed the maximum reflection defect from 1.06 × 10⁻¹¹ to 3.48 × 10⁻⁸. The split left it at 1.06 × 10⁻¹¹.

| Treatment at eight cells per unit | Largest defect at observation times | Largest change in aperture fraction from the fixed grid |
|---|---:|---:|
| Original left endpoint | 1.44 × 10⁻⁸ | 2.46 × 10⁻¹⁰ |
| Right endpoint | 1.44 × 10⁻⁸ | 2.82 × 10⁻¹⁰ |
| Split | 6.64 × 10⁻¹¹ | 2.71 × 10⁻¹⁰ |
| Drop | 6.64 × 10⁻¹¹ | 2.46 × 10⁻¹⁰ |
| Final grid throughout | 7.72 × 10⁻¹¹ | 0 |

All 16 flags across both grid densities occurred with one-sided padding. The pair remained compatible under every treatment. The test isolates a numerical error in the field while leaving the original decision intact. We kept both the old results and the 28–29 sensitivity range. [Twenty runs](data/padding.json) · [Grid controls](data/boundary.json) · [Boundary test](padding.py)

## Reproduce the comparisons

Use a checkout of this review directory with Python 3.10 or later, NumPy, SciPy with cumulative Simpson integration, and Numba. Run these commands from this directory. They read the archived numerical records and require no network access.

~~~sh
python3 returns.py > replay.json
python3 all_pairs.py > pairs.json
python3 crossing_figure.py > figure.svg
~~~

[140 panel runs](data/panel-readings.json.gz) · [69 launch runs](data/launch-readings.json.gz) · [10 pair controls](data/sensitive-readings.json.gz) · [Graph audit](all_pairs.py) · [Chart code](crossing_figure.py)

Decompress each archive as JSON. The first two use keys of the form input-level with zero-based indices. Levels 0, 1 and 2 have space and time densities (4,8), (6,12) and (8,16). Level 3 holds the selected (6,16) controls. For the panel use the order in [compact_field.py](compact_field.py). For the launch comparison use the forecast’s phase list. Each launch record has rows indexed by time and columns by offset. In the original false-negative and false-positive lists the second coordinate counts from the first slower input. Add three to recover its absolute list index. The post hoc tables use absolute indices. The ten pair records identify their own inputs and meshes.

The [replay](returns.py) returns the partitions, clique witnesses and sensitivity ranges along with the numerical scores. A clique can be smaller than the exact minimum. In that case the [solver](chromatic.py) checks smaller colour budgets by exhaustive search. The graph result is exact for the stored numbers. The continuum limit and the [analytical scattering argument](uniform.md) require separate review.

## Next comparison

The [four-pair protocol](transient.md) uses readings every half unit and separates the interference of the predicted pulse with the remaining field from the squared magnitude of that remainder. A [separate follow-up](sided.md) checks the two slower inputs. Both selections are retrospective. Neither can replace the original score.
