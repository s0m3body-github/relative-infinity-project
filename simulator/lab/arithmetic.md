# Why did three phase reports differ?

**Changing only the evaluation of the inverse hyperbolic sine reproduced both archived versions of each of the three reports on the same machine.** Both finite-source calculations integrate through the thickness of a mass distribution. They use `asinh` in the [tungsten cylinder](../../gravity/tungsten_phase/action.py) and [Stanford ring](../../foundations/five_dimensional_model/clock_and_fall/ring/timing/trajectories.py). The two tungsten cases share this particular kernel.

The [historical archive](../../synthesis/consolidation/world/relational/observer/isolation-legacy-inputs.json) contains two full report variants for each preparation. The [first field audit](review.md#original-numerical-difference) found changes of at most $7.05\times10^{-11}$ quoted errors in the predicted readings. At Stanford only auxiliary fields differed. The criterion for reproducing an archived report is equality of all normalized bytes, including those auxiliary fields.

## Three diagnostic trials

1. [Process-wide switches](phase-arithmetic.json) changed fused arithmetic availability on a single host. The three-cloud result stayed fixed. The other two cases produced previously unseen hashes. Six sampled Stanford cosines changed under the switch at identical inputs. This is a separate sensitivity. Those variants remain outside the list accepted by the registry.
2. [Trace the integrals](phase-kernel.json). Record the first 1,024 arguments and native function values per trial, regardless of which evaluation supplies the model. Compare the argument sequence before comparing any output. The first differing native values on the same inputs were one floating-point step apart. On these three examples the newer library value agreed with a 70-digit decimal check rounded to binary64. This is a point check. It cannot certify the whole integral or identify a universally superior implementation.
3. [Paired cases and complete reports](phase-replay.json). Launch two clean interpreters on the same worker per case, to avoid cache reuse. Use native `asinh` in one and a [piecewise expression](../../rip_queue/phase_kernel.py) in the other. Then repeat the full measurement register in both preparations with both evaluation rules. All calls retain the original sources, calibration, quadratures and error criteria.

The second trial had four treatments per case distributed over three machines. It missed its requirement to observe both archive variants within each four-run group. All its native full evaluations had landed on one machine. Both single-formula controls also gave other hashes. The third trial addressed this confounding by pairing the two evaluation methods on a single host.

## A fixed-input witness

| Case | First differing call, zero based | Identical argument in hexadecimal | Native case hash | Piecewise case hash |
| --- | ---: | --- | --- | --- |
| Tungsten source | 14 | `-0x1.52b11ad7808a7p+0` | `07ed38d8` | `bf207498` |
| Three clouds | 21 | `-0x1.55d52b4918854p+3` | `238ea62f` | `f0745f5e` |
| Stanford narrow Bragg | 41 | `-0x1.1037dfa5f0270p+6` | `3854b314` | `64eaab64` |

The call indices come from the second trial. The hash prefixes come from the third. The native prefix measurements used glibc 2.39 and 2.43 under Python 3.12.16. The same-host pairs used glibc 2.43. These trials locate an operation sufficient to switch the records without requiring a Python version change.

For $a=|x|$ and $h=\sqrt{1+a^2}$, evaluate the magnitude as $\log(1+a+a^2/(1+h))$ for moderate arguments using `log1p`, or as $\log(2a+1/(a+h))$ for $a>2$, then restore the sign. Return $x$ directly for $a<2^{-28}$. These are two arrangements of $\log(a+h)$ using $h^2-a^2=1$. The trial only covers the finite inputs in these integrals.

## Whole-register control

The [binding checkpoint](../../quantum/electron_current/radiation/moving/transport/records/regression.json) uses the first archive family for ideal preparation and the second for stage survival. It therefore takes **different arithmetic choices** to match those two particular baseline digests. The complete comparison used the same worker, Python 3.12.16 and glibc 2.43 for all four full runs.

| Preparation | Arithmetic | Complete digest prefix | Cases equal to the binding checkpoint | Matches an earlier full report |
| --- | --- | --- | ---: | --- |
| Ideal | Native | `d529d765` | 258/261 | Yes |
| Ideal | Piecewise | `1bdfa0a6` | 261/261 | Yes |
| Stage survival | Native | `d847c001` | 261/261 | Yes |
| Stage survival | Piecewise | `dc2f1079` | 258/261 | Yes |

Only the same three case digests changed. Each preparation kept all 9,284 observations with identical verdicts, sources and decision rules. The two arithmetic conventions are diagnostic alternatives. The production formulas, strict historical comparison and allowed full reports remain unchanged. No precision was discarded. There is no physical reason to select arithmetic based on preparation.

## Reproduce the diagnostic

For independent review in the public simulator environment, run each treatment in its own interpreter to prevent reuse of cached integrals. The helper also accepts a single case ID in place of a preparation and arithmetic pair.

```sh
for trial in ideal--native ideal--split stage-survival--native stage-survival--split; do
    python3 -c 'from rip_queue.phase_replay import run
import sys
r = run(sys.argv[1])
print(sys.argv[1], r["report_sha256"], r["changed_cases"])' "$trial"
done
```

Record the platform and math library. An unrecognized full digest requires review. The [first diagnostic](../../rip_queue/studies/phase-arithmetic.json) used study `bc3009b842d74d88bbedabe9e196a3a3` at `4ce7eca0`, the [fixed-input trial](../../rip_queue/studies/phase-kernel.json) used `86b388cdab43493b9c9adc543db043cb` at `431425c6` and the [paired replay](../../rip_queue/studies/phase-replay.json) used `935e0e4961304d1f9392f40da067ed71` at `6b0ef00b`. The first two studies retain their gap flags. The paired reduction `08e35eaa737c48b0804b6c28683fd77e` reproduced the expected arithmetic variants.
