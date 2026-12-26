# Compact contour audit

**26 December 2026** · [Arb count, continuous speed derivative and field propagation](balls/README.md). Martin Hajduch is the author of the mathematical proposals credited to a colleague in the original working notes. The historical protocol and the released archive retain their original wording.

22 December 2026 · Mathematical review package for the three-packet massive Thirring problem

Read the four-page **Compact-Contour-Certificate.pdf** first. Section 1 fixes the Jost coefficient, the sign convention and the phase factorization. Section 2 proves the exclusion for large absolute rapidity and the entire edge at spectral angle π. Sections 3 and 4 give the normalization, integration, arithmetic and interpolation estimates. The left edge at angle zero is covered by the integer cells. The ten-page **Compact-Packet-Proof.pdf** adds the aperture reduction and the observer results. The short **Relative-Infinity-Reply.pdf** gives the research conclusions and the new moving-window question.

## Run the checks

Extract the ZIP and open a terminal in the folder containing this file. The portable programs use only Python 3.10 or later and its standard library. The default check needs no network or other project files. Leave the source and data files unedited because the verifier checks the generator's byte hash.

```sh
python3 verify.py
python3 endpoints.py --check endpoints.csv
python3 precision.py
python3 cells.py --check cells.csv
```

The first command regenerates **1,659** distinct spectral nodes by integer column recurrences, verifies both normalization inequalities and the scalar error budgets, checks the four-corner separation for every phase and contour segment, and counts winding on the positive imaginary ray. It prints JSON and raises an error on failure. Expect a verified result, 1,659 regenerated nodes and winding counts 2, 1, 1, 1 in the order below. The full command took about two minutes on the replay host.

The second command is the shorter proof recommended by Hajduch. It uses just **two cosines** on each edge. The 1,659 rows of **endpoints.csv** give the four exact projected corner values and residual bound. The negative real ray gives the same winding at both extremes and the four minimum margins agree to the last stored integer with the original subdivided table. This check is independent of the generation of the nodes. The third command verifies the printed transfer estimates and exact linear label thresholds. The fourth compares the historical subdivided CSV byte for byte with the separating coordinates reconstructed from the stored nodes.

For an abbreviated check or a fresh copy of the exact table use

```sh
python3 verify.py --quick
python3 cells.py --write regenerated.csv
```

Quick mode trusts the supplied transfer values. The cell exporter accepts a gzip-compressed CSV for checking as well. If the CSV is absent from a lightweight copy, the write command creates it.

## Where to start an independent audit

The most constrained cell is **j13, edge 68**. Its spectral segment goes from (0.245, 0.073) to (0.244, 0.073), with cosine between −0.832 and −0.831. The separating coordinate is minus the real part. Its four corners have minimum 0.002609623598517337794125600. After subtracting 0.001 the guaranteed lower bound is 0.001609623598517337794125600.

| Contour | Rows | Tightest edge | Coordinate | Lower bound after allowance, rounded down |
|---|---:|---:|---:|---:|
| axis | 166,251 | 701 | −Im | 0.19524294 |
| branch | 51,340 | 46 | +Re | 0.00647284 |
| j13 | 106 | 68 | −Re | 0.00160962 |
| j15 | 112 | 14 | +Re | 0.00175816 |

The **217,809** rows include a closing chord for each cosine interval on the axis. The chord joins the endpoints of the computed path in the right half-plane. It is a homotopy used for winding. The actual three other sides are bounded analytically in Section 2. The chord entries record the endpoint margin only.

* **cells.csv** gives zero-based directed edge numbers. Divide all columns ending in `_milli` by 1,000. The last three fields are exact decimals at scale 10⁻²⁷. Preserve them as strings or exact decimals when importing. The projection is the signed coordinate positive at all four corners. Its last column bounds that coordinate after allowance.
* **contours.json** stores each node as a pair of integer coordinates followed by two complex coefficients A and B. Each complex number is a pair of integers scaled by 10²⁴. At a phase column m, compute the two components of 1,000 A + m B from these integers and divide by 10²⁷. The normalized determinant is affine in the cosine, so there is no separate angular interpolation remainder. **cells.json** gives full-precision minima and the SHA-256 digest of the uncompressed CSV.
* **contours.py** is the original project generator. Its orchestration imports require the project. **verify.py** reads those source bytes for provenance and regenerates the values without importing the project. **audit.json** records the rational inequality and opposite-ray audit. **replay.json** records the portable replay. Rounded summary values are for display. The inequalities in the verifier use exact integers and fractions.
* **certificate.md** and **aperture.md** are editable proof sources. **review.md** and **curve.json** give the original factorization and numerical branch forecast. The contour count is independent of the exploratory root seeds.
* **precision.json** reports the four-unit prefix errors and both sets of combined bounds on page 4. The verified axis prefix error is below 0.00245 and the small-rectangle prefix error is below 0.000033.

## Scope of verification

The column replay shares the mathematical integration scheme, fixed-point convention and truncation estimates with the generator. An independent audit should check the analytical rotation, the error propagation and the identification with [Saalmann's Definition 2.1](https://arxiv.org/pdf/1807.00623#page=4). The verifier proves its integer comparisons. It does not formally prove the estimates, the scattering theorem, a start time for observable separation or the proposed spectral merger.

The main claim for the full compact interval is a lower bound. Matching upper bounds use smaller preparation families. The moving-receiver result for almost every speed cannot identify a named speed by itself.
