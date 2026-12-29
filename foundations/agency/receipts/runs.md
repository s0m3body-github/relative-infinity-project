# Trials, adverse results and replay

[Overview](README.md) · [Derivation](math.md) · [Resource inventory](inventory.json)

## Issued comparisons

29 December 2026 UTC. First fetched and matched the six [preceding reductions](../preservation/runs.md) byte for byte. The public protocols below preceded their respective new calculations. Later stages used earlier results to choose examples and challenges. The 397 scheduler entries include eight test jobs and eight dependent reductions. Repeated controls and different algorithms here share physical assumptions. They provide no independent laboratory evidence.

| Public registration | Archive | Working pin | Entries | Checks |
|---|---|---|---:|---|
| [Return](https://github.com/s0m3body-github/relative-infinity-project/commit/0257e1473be37f395fd688929f8513d72f52f737) | [receiptpath](receiptpath.json) | 92d17281 | 32 | [30 swaps](protocol.md), raw and compressed forks, singular controls, preset signs, common fault |
| [Remote bit](https://github.com/s0m3body-github/relative-infinity-project/commit/0257e1473be37f395fd688929f8513d72f52f737) | [receiptcode](receiptcode.json) | 9d91a00e | 32 | 64 current-only and 256 memory programs per pair and return law |
| [Use](https://github.com/s0m3body-github/relative-infinity-project/commit/5cbbca2f79b6ad05bff34cbce0e18bb5106f6d43) | [receiptuse](receiptuse.json) | 38f3f051 | 66 | [Decision after a return](use-plan.md), 13,824 settings, independent type tickets and earlier four-slot controls |
| [Cost](https://github.com/s0m3body-github/relative-infinity-project/commit/5cbbca2f79b6ad05bff34cbce0e18bb5106f6d43) | [receiptbody](receiptbody.json) | 848bc961 | 66 | Same grid at two fees with bridge deaths, silence, disconnected receipt and matched debit |
| [Whole prior](https://github.com/s0m3body-github/relative-infinity-project/commit/5c6b143a487f1778bb3bc2f1ffcdb13f91921a9f) | [receiptprice](receiptprice.json) | 8412ebfc | 66 | [Exact intersections](price-plan.md), two determinations of maximum benefit, interpolation of both grids |
| [Protection](https://github.com/s0m3body-github/relative-infinity-project/commit/b2f112e43e2abc45309f09c14fcd072d05b4ec40) | [receiptfront](receiptfront.json) | 9bceacaf | 45 | [43 profitable families](survival-plan.md), all observable leaf actions, survival floor and mixture support |
| [Off peak](https://github.com/s0m3body-github/relative-infinity-project/commit/78c38e207b435843c710eb7135bd95c91312fa5d) | [receiptsides](receiptsides.json) | 70afe62e | 45 | [One-sided limits](sides-plan.md), open witnesses and exclusions, 32 unresolved subintervals |
| [Lottery](https://github.com/s0m3body-github/relative-infinity-project/commit/2fcbd1ea6af7fb423d9314e74c9f19b2909569ff) | [receiptmix](receiptmix.json) | d18df438 | 45 | [Fixed rules](mixture-plan.md), disconnected witness, three fair bits and the 32 common-price checks |

The returned reductions contain no flagged assertions. The scientific limits below remain. Scores and bounds are rational except for displayed decimal conversions.

## Reading the results

**Channel identification.** Keys ijk encode reliable fraction i/8 and persistence j/4 versus k/4. The primary pair is 404. One echo and duplicated returns remain at chance. The full independent fork beats its two parities in 22 of 30 comparisons. Remote parity beats the raw fork in four. In all 30 swaps, allowing the remote to originate a constant suffices to attain the best one-line score. The constant shortcut fails with the return law fixed. Each program lists the first remote gate, the local choice of second input, then the second remote gate. Argument order is negative then positive, with the old sign outermost when stored.

**Later use.** Two-digit keys are starting energy and maintenance. Compare deadline 1, 3 or 5, reliable fraction 1/8 or 1/2, copying disabled or enabled, actual or trusted pilot return, and regime prior in eighths. Of 3,456 decisions per hardware group, the conditional training mark helps 9 without copies and 2 with them under a noisy pilot, 24 and 27 respectively under a trusted pilot. The receipt always changes whether to check in those strict cases. A frozen strategy using disconnected feedback can be worse than ignoring the signal. The earlier f54 check with four slots reproduces the two exact thresholds and the two-match no-copy policy. The present task allows one slot.

**Costs.** On the eighths grid, the one-unit fee leaves 42 and 143 strict receipt gains over matched erasure for noisy and trusted pilot respectively. Only 11 and 31 beat skipping. At three units the corresponding 21 and 84 gains over erasure all lose to skipping. Unfunded attempts remain in the population with zero surviving record. The original pays up to its available supply and the separate remote station prepays two units. No energy is refunded for silence. The time slot, logic and timing of routine probes are supplied externally.

**Prior search.** Of 768 families for each future pilot, 672 can fund one unit and 480 can fund three while keeping positive energy. With the one-unit price the actual sign can help in 11 noisy and 32 trusted families while perfect regime information can help in 11 and 34. Eight of the trusted families have no sampled eighth strictly inside their profitable windows. With the three-unit price, even supplying the regime cannot strictly beat skipping. The archive keeps detailed envelopes for families with a positive oracle value and counts exclusions in every group. A zero station cut is an infimum. No return at all gives no advantage.

**Survival.** Later keys give energy, maintenance, horizon, denominator of p, copy flag and trusted flag, in order. The example 241200 is (2,4), one task round, p=1/2, no copy and an actual noisy pilot. Among the 43 families at the selected peak, survival ranges are strictly lower for 36 and overlap for seven. The ranges include ties. Setting the floor to the *least* protected optimal skipper instead of the most protected admits strict gains in 25 families. Against the most protected equally billed erasure control 14 admit gains. These comparators answer different questions.

**Why check the sides?** At the 43 peak priors the strongest survival floor prevents every strict improvement. Between the knots 29 families admit a verified open window improving both outcomes. The other 14 have complete exclusions. The first subdivision left 32 small intervals of 361201 open on the left of the central tie. This family already had a witness elsewhere. The search skipped unbounded price endpoints. A common finite price of 21/36044 works across the entire remaining left piece by endpoint comparison. Preserve both archives. For positive families the recorded open windows establish existence, with no claim to a maximal window for all possible mixtures.

**Simple implementation.** Of the 29 positive families, seven permit a deterministic member of a selected pair and eight further families admit a mixture using three fair bits at the examined prior. In the other 14 the restricted lottery search found no such weight. The general mixtures are still feasible. No global random-bit lower bound follows. A one-third draw needs a separately supplied randomizer. The three-bit 3/8 rule gives a further explicit witness. All these statistics also admit preset tapes drawn from the corresponding laws.

## Reproduction

In a clean checkout at this issue or within a scheduled job, use standard Python 3.12 from the repository root. This verifies recorded sources and recomputes every trial and reduction. The original scheduler receipt identifiers depend on execution. Use the complete checkout for transitive imports.

~~~python
import hashlib, importlib, json
from pathlib import Path

root = Path("foundations/agency/receipts")
for name, module in (("path", "path"), ("code", "code"), ("use", "use"),
                     ("body", "bridge"), ("price", "price"), ("front", "front"),
                     ("sides", "sides"), ("mix", "lottery")):
    archived = json.loads((root / ("receipt" + name + ".json")).read_text())
    for path, digest in archived["sources"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
    study = importlib.import_module("foundations.agency.receipts." + module + "_study")
    rows = {k: study.evaluate(k) for k in ["tests", *study.PARTS]}
    audit = study.review(rows)
    assert json.loads(json.dumps(rows)) == archived["results"]
    assert json.loads(json.dumps(audit)) == archived["audit"]
    assert not archived["flags"]
    print(name, "matched")
~~~

The study names prefix each archive with agency-. The scheduler requires all trials including the test row before reducing a study. The JSON input maps are provenance digests. The equality checks above operate on scientific rows and audit outputs.
