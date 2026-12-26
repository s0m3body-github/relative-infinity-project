# Hajduch’s universe — Hidden Phase

[![An orange and a blue pulse pass through a row of glass detectors beside the Brain workstation.](cover.png)](Hidden-Phase.pdf)

[Illustrated paper](Hidden-Phase.pdf) · [Read the mathematics](paper.md) · [Contour certificate](Contour-Certificate.pdf) · [Run the verifier](#reproduction)

**New for review** · [Can the moving receiver miss its own pulse?](../hidden-phase-review/matched.md) · [The phase that intensity windows cannot see](../hidden-phase-review/complex.md) · [Long-time comparison protocol](../hidden-phase-review/prospective.md)

**[Open review and supporting data](../hidden-phase-review/README.md)** · [Why the history bound improves](../hidden-phase-review/history.md) · [Submit a correction or independent check](https://github.com/s0m3body-github/relative-infinity-project/issues/new?template=hidden-phase.md)

**[Correction to the norming constant](../hidden-phase-review/norming.md)** · The current paper and addendum use the corrected solitary-wave displacement. The original prediction remains in the [numerical comparison](../hidden-phase-review/data/norming.json).

**New addendum for review** · [The cost of resolving a moving pulse](Hidden-Phase-Addendum.pdf) · [Norming correction](../hidden-phase-review/question.md) · [Reproduce the bounds](../hidden-phase-review/README.md#reproduce-the-checks)

**[A second root count and a direct field test](../../../../synthesis/consolidation/returns/pattern/compact/balls/README.md)** · Taylor integration with Arb and 128 Krawczyk enclosures confirm strict speed ordering. A separate solver follows the packets to time 600. [Which estimates would settle uniformity?](../hidden-phase-review/next.md)

The current draft includes the time-adjusted proof in Section 9. The [original 12-page release](https://github.com/s0m3body-github/relative-infinity-project/releases/tag/v2026.12.22) remains available for comparison.

**How many bits must a predictor remember about something the detector cannot see?**

Imagine three separated pulses. Turn the outer two by the same phase. You could put a brightness meter anywhere, make it as wide or narrow as you like and read it at the initial instant. Every preparation would give exactly the same answer.

![Three orange packets above a black optical rail. Conceptual illustration.](orange.png)

The predictor gets one message before the field evolves. After that it can ask for no further information. It knows the equation, the clock and the positions of the detectors. Each predicted reading must be within one percentage point of the total intensity. Give the predictor a later deadline, and it has to answer for every earlier reading as well.

**[How many particles can produce these readings?](../../../../foundations/process_budget/realization/README.md)** The follow-up asks a different question about the same wave. It tests a finite quantum source and one normalized position measurement. The numerical targets and the conditional horizon bound are separate from the paper's spectral result.

## Four bits forever, or more bits with time?

Start with the same continuously variable phase in the interval from 13π/16 to 15π/16. Under linear Dirac evolution **ten labels fit in four bits and suffice forever**. That is true even if we allow a much more powerful receiver that can coherently recombine distant signals. Ten is exact for that larger measurement class. Ordinary spatial windows might need fewer.

Under the massive Thirring equation, the phase changes how fast a persistent pulse travels. A small speed difference becomes a large displacement. Eventually one preparation puts the pulse inside a window while another puts it far away.

![A blue pulse passes glass windows on a dark optical rail. Conceptual illustration.](blue.png)

An array of windows every 12 spatial units, restricted to a narrow cone, then requires **an unbounded number of bits**. On suitable intervals of preparation phase the minimum grows as log₂ T up to a bounded term. On the full nominated interval the main paper gives a lower bound. The matching upper bound depends on the [uniformity question](../hidden-phase-review/next.md). The accessible part of the array grows with the deadline.

A fixed window, a window moving at a prescribed speed and the array can require three different growth laws. Sections 8–10 of the paper give the precise preparation sets and qualifications on receiver speed. Almost every speed is a different claim from a specific speed chosen in advance.

## Which part should I check first?

[The four-page certificate](certificate.md) isolates the two spectral roots and rules out axial resonances. The main analytical step is in Sections 6–7 of the paper. It passes from the reflectionless two-pole solution in [Saalmann’s Theorem 1.2](https://arxiv.org/pdf/1807.00623#page=3) to a translated aperture profile. The time after which the approximation works can depend on the preparation. A countable family of trial offsets lets the proof use a shared start on a smaller interval.

![Disjoint certified enclosures of the spectral roots at the two endpoint phases.](spectrum.svg)

The separated boxes certify a speed difference. The original argument needs only nonconstancy. The [subsequent derivative proof](../hidden-phase-review/speed.md) and [Arb enclosures](../../../../synthesis/consolidation/returns/pattern/compact/balls/proof.md) also establish strict increase. The scientific figures can be regenerated from the formulas and the contour data. The three cinematic images are illustrations made with OpenAI’s built-in image generator. [Art direction and prompts](artwork.md)

## Reproduction

The [Arb verifier](../../../../synthesis/consolidation/returns/pattern/compact/balls/README.md#reproduction-and-provenance) is a separate route using python-flint. It can reconstruct the transfers from the initial field.

Run these commands from this directory with Python 3.10 or later. They require only the standard library. The full integer replay can take a few minutes.

```sh
python3 verify.py
python3 endpoints.py --check endpoints.csv
python3 precision.py
python3 figures.py
```

* [verify.py](verify.py) reconstructs all 1,659 spectral nodes and checks the normalization and error estimates with integer and rational arithmetic. The shorter command `python3 verify.py --quick` trusts the saved transfer values. The [original generator](contours.py) is included for source comparison and byte verification. Its scheduler imports are unnecessary for all four commands.
* [endpoints.py](endpoints.py) checks only the two extreme cosines on each contour segment. The four projected corners, error and remaining margin are all in [endpoints.csv](endpoints.csv). Divide the integer coordinates marked milli by 1,000. Read the other fields as exact decimal strings. The first entry in each complex pair in [contours.json](contours.json) is real. Both entries use scale 10²⁴.
* Expect windings **2, 1, 1, 1**. The first count uses the closing chord in the right half-plane. The physical tails use the analytic estimate in Section 2 of the certificate. The tightest lower bound after error is 0.001609623598517337794125600 on j13, edge 68. The [endpoint check](endpoints.json) matches every original minimum using a different winding ray.
* [precision.py](precision.py) checks 149 labels on the circle, 10 on the interval, both prefix errors and both sets of printed curvature bounds. [figures.py](figures.py) checks the two SVGs. [Full replay record](replay.json) · [Precision record](precision.json)

## Scope and credit

This research draft reports a computer-assisted mathematical argument. It assumes the field equations and the cited scattering theorem. It does not report a laboratory observation, establish a universal computational limit, or change any measured case in the project register.

**Martin Hajduch**, founder of the Relative Infinity Project and originator of the physical proposal, directs the programme. The Relative Infinity Project is credited for the software. Hajduch also contributed the six mathematical steps listed in the paper, the two-cosine simplification and the correction discussed in the addendum. OpenAI Codex assisted extensively with the mathematics, software, analysis and writing. The paper describes these contributions. Reproducing the arithmetic does not amount to formal proof verification or external peer review.
