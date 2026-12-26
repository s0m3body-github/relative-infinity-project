# Phase information and temporal weighting

**22 December update.** [Interim reply and simultaneous detectors](../../../../repo/publication/drafts/hidden-phase/Reply-on-temporary-indistinguishability.md) · [Results and new scheduler handoff](visibility.md). Collect the original frozen score first. The temporal diagnostic and eight independent binary phases are already queued behind it.

22 December 2026 · [Reply and results](../../../../repo/publication/drafts/hidden-phase/Reply-on-retained-information.md) · [Study assignments](information-jobs.json) · [Earlier prospective protocol](frozen.md) · [Previous study IDs](receivers.md)

**Keep this internal.** The owner wants to wait for the pending numerical results before deciding on publication. All results are simulations. The model, packet geometry, amplitude and decoding rule are assumed known. Count the fixed-length label needed to predict the specified observations. This excludes computation, calibration and shared memory. Distinguish the sampled observation times from every instant in a continuous interval.

## Completed checks

* [Five regressions](test_information.py) passed on D1, run `13370a4539c54d29936255bacdab9406` at `a54f3faf4b766f1f1482a8cc24aa1db71cc6de41`. They cover scalar and vector bounds, continuous linear phase, matched preparation, disjoint transport through time 2 and signed weighted fits.
* [First four phases](first-memory.json) use all 60 returns at separation 12, phase indices 0, 8, 16, 24 and every law and resolution. [Reducer](long_memory.py) `b9c1b66f80b54b9b865b18ced9d0cc0f` at `8cf8cda820ca1c965a1d8892cde435556b7d9384` checked those original IDs. [Phase circle](phase-circle.json) `6542087d5a524ac2a1b5c8abcd28ff97` at `a24c8923825481683fc1ff12d149928820e0cfed` compares the linear responses on the three grids. Use the quadrature identity only for the linear common-phase family.
* [Rational check](circle-margin.json) `d2a34f48280e40c09b89a230d2c9c599` at `67c2f21d237b1f626b5fd1efa77efb0cce26dc02`. The [verifier](circle_margin.py) treats the returned decimal readings as exact inputs. It uses 256 rational half-angle parameters per quadrant including the start, excluding the end, and a 1/256 bound on angular distance to the nearest sample. An explicit packing and partition verify five bits for every listed history containing both 200 and 400 even with 0.05 percentage points of componentwise variation. The maximum fitted response differences versus 1/64 are bounded by 0.03511 and 0.00702 percentage points at 1/16 and 1/32. The allowance is a sensitivity test. There is no certified field-continuum error.
* [Moving projections](projection.json) have no conservation flags. Retain the nonzero phase drift and the finite-aperture dependence. The [bounded spectrum](moving-zeros-bounded.json) flagged 11 of the 96 original settings. These are separate from the two unresolved initial spectra among the twelve prospective cases. Keep both sets in their respective denominators.

The [standalone checker](verify_bits.py) passed on D1 as `6fa931ca226d4e129942e1d3b226658c` at `44ad640c790e16066ab0e13e03f47dae2c93ae37`. Its [output](verified-bits.json) includes a pair that agrees at 200 and separates at 400. See the [short letter](../../../../repo/publication/drafts/hidden-phase/For-my-colleague.md) and [verification guide](check-the-labels.md).

## Active experiments

[Uniform and Hann](weighting.py) study `4494554feefb49b69014ef91878ef897` at `aa57105b8ddb917494e63981422035d45cbe9fa5` replays the original nine-point array. Previous packets contain frequency fits only. The new runs save the complex time series once per law and mesh in each parent’s signals.json as alternating real and imaginary values, u then v at nine offsets. Each time series has 1,201 samples from 400 to 1600. [First results](first-weighting.json) and [score](weighting_score.py). Retain free and opposite frequencies, direct weights on squared errors, squared Hann weights, unweighted residuals, middle and edge sensitivity. The thirteen-point comparison reuses the archived unweighted sums. The colleague explicitly confirms multiplying each by four. Preserve both normalizations.

[Packet study](packet_memory.py) `017423b996854d18b9fedbe337bc9542` at `a19ff09f468b669bac770e1a76eb17aec09d5af1` batches four preparations per worker. The 468 jobs share the existing CPU limits. They cover 1,872 evolutions. Time zero and the early samples test causal separation before overlap. Two packets use only the right-hand side. With three or five packets, phases are shared within each side. Independent sides sample an 8 by 8 grid with the diagonal reused from the 32 common phases. The central detector covers [−12,12] and each flank extends 24 units farther. Each integrated intensity is expressed as a percentage of 2.4. Compare phases within fixed geometry. A geometry change also changes energy and potentially other conserved quantities.

[Bounds](information.py) and [score](memory_score.py) use tolerances of 0.1, 0.5, 1, 2, 5 and 10 percentage points. For a scalar detector, the leftmost uncovered point fixes the next interval and produces a lower witness. For multiple readings, point pairs separated by more than twice the tolerance witness a lower bound. A grouping with sufficiently small coordinate ranges supplies a decoder by midpoints. Report intervals when bounds differ. The mesh-step sensitivity uses the 1/32 to 1/64 change as a hypothetical allowance only. Missing upper bounds mean that the proposed allowance exceeded tolerance. Inspect flags and pre-contact equality before interpreting results.

[Longer histories](long_memory.py) `e120ab83b9724e51a99bd0ba6dc0e663` at `8cf8cda820ca1c965a1d8892cde435556b7d9384` depend on the three original phase reductions and the new packet score. The comparison replays 200 across the shared geometry, then covers central readings through 800. No prospective detector data enter it.

## Collection

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 4494554feefb49b69014ef91878ef897 --json
python3 -S -m rip_queue.client studies 017423b996854d18b9fedbe337bc9542 --json
for id in f26c6b9181544d6483001accf327c486 c282b6fa610c42edbdd1c35fc784ab0f e120ab83b9724e51a99bd0ba6dc0e663 119b0c8eb71b4c208d9066e271f46d9f 4295837c3b074e49993c121480ca811a
do
    python3 -S -m rip_queue.client status "$id"
    # For completed runs use python3 -S -m rip_queue.client fetch "$id"
done
```

Refresh the assignment snapshots on collection. Inspect earlier receiver and Gaussian scores as described in the [preceding handoff](receivers.md). Keep all measurement comparisons separate from these mathematical diagnostics.
