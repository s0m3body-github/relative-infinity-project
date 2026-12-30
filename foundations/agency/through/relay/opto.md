# Can a second pulse imitate a returning signal?

[Study](README.md) · [Plan before scoring](opto-plan.md) · [Evidence](relayopto.json) · [Reproduction](runs.md)

[Russo et al. (2025), Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12003640/) describe a later rebound after transient inhibition in a thalamic circuit. Their conclusion was known in advance. We ask a narrower question of the [processed mouse data](https://doi.org/10.6084/m9.figshare.28440311.v1). Given that a spike occurred late in a combined trial, which single pulse better predicts **when** it occurred?

## One prediction survives and one fails

Across 32 probes in 11 sessions the four conditions share 8,223 unit entries. All probes contributed at both delays. Every arm contained indices 0 through 119 or 0 through 239. Both combined conditions always had 120 trial IDs. Single-pulse conditions sometimes had 240. These are counts of trial IDs in the export. We cannot audit unexported events.

Positive numbers mean the combined response is closer to the light-only template. Each row is a mouse in the thalamic intervention group.

| Animal | 75 ms | 125 ms | Change |
|---|---:|---:|---:|
| 627041 | +0.0411 | −0.0144 | −0.0554 |
| 670246 | +0.1657 | +0.1393 | −0.0264 |
| 671439 | +0.2393 | +0.1407 | −0.0986 |
| 673553 | +0.1413 | +0.1634 | +0.0221 |
| **Mean** | **+0.1468** | **+0.1073** | **−0.0396** |

The 125 ms prediction holds on average with one opposite animal. We expected a larger advantage at 125 ms. The change goes the other way in three animals. On leaving out each animal in turn, the 125 ms means range from +0.0885 to +0.1478 and the changes from −0.0601 to −0.0199. Cortical intervention also gives positive means (+0.0434 and +0.0203), so this sign alone cannot distinguish the two target groups.

## Comparison

The archive has electrical stimulation alone E, light alone O, and both C with the light beginning 75 or 125 ms after the electrical pulse. The [export code](https://doi.org/10.6084/m9.figshare.28047749.v1) in CreateEvokedUnitsFolder.ipynb keeps the electrical event for a pair, records the rounded onset difference in the condition name and drops the optical row. Single events keep their own onset. The exporter assigns spikes to the nearest retained event in that condition and excludes the final spike in each processed train. We inherit these choices. Timing here uses those exported markers without independent photodiode verification.

For each probe, take the intersection of unit IDs across the four conditions, at matched nominal settings. Keep silent members. Use raw latencies and form histograms pooled across spikes within a probe. For delay $d$ take left-closed bins 10 ms wide on $[d+50,d+210)$ ms in C and E and $[50,210)$ in O. Divide each histogram by its own total. Empty windows have no score. The signed difference is

$$
\Delta_d=\tfrac12\sum_j|C_j-E_j|-\tfrac12\sum_j|C_j-O_j|.
$$

Positive values favor the timing of light alone. Units that fire more contribute more to a probe. Probes contribute equally to a session, sessions equally to an animal and animal IDs equally to a target group. Only probes with both estimates contribute to a contrast. We follow the archive names optoTH and optoCT. These identify the intervention, independently of which units the probes recorded. The [session list](sessions.json) covers four TH and seven CT sessions. Five animal identifiers occur in CT. Three also occur in TH. The article describes four optogenetic mice in its methods. We preserve the extra CT sessions in the deposit without assuming they belong to the paper's analyzed cohort.

## Sensitivity

Compare 5 and 20 ms bins and a shorter 50–150 ms window. For the prestimulus control use $[d-400,d-240)$ for C and E and $[-400,-240)$ for O. For a wrong clock use $[d+50,d+210)$ for all three. The latter discards the true offset for O. Report descriptive subsets where labels exist. MO uses MOp and MOs layers 1, 2/3, 5, 6a and 6b. TH uses the analysis notebook's MO-TH list, AV, CL, MD, PO, RT, VAL, VPL, VPM and VM. A conflicting label excludes a unit from these subsets only.

As an extra diagnostic, split trials by even and odd index. Replace the first distance by $(C_e-E_e)\cdot(C_o-E_o)$ and similarly for the second. Under independent halves with common mean shapes, template sampling noise does not contribute the usual positive within-sample squared error. The two halves may drift. This check is on a different scale. Leave one animal out in turn as a further sensitivity check.

| Thalamic intervention | 75 ms | 125 ms |
|---|---:|---:|
| 5 ms bins | +0.1473 | +0.1063 |
| 20 ms bins | +0.1442 | +0.1119 |
| Shorter window | +0.1965 | +0.1534 |
| Prestimulus | −0.0024 | −0.0020 |
| Wrong clock | −0.0626 | −0.0087 |
| Split-trial cross-product | +0.0184 | +0.0138 |
| Thalamic units in three labeled animals | +0.1869 | +0.1210 |
| Motor cortical units in those same three | −0.0630 | −0.0915 |

The last two rows illustrate what pooling can conceal. At 125 ms all three labeled thalamic subsets favor light, but two motor cortical subsets favor the electrical pulse. The third motor cortical subset favors light (+0.2416). The subsets use different probes, and the fourth animal lacks eligible labels. These rows cannot establish a uniform anatomical separation.

## Recount after seeing the results

[An additional check](balanced.py) uses a separate scalar search for each bin and computes overlap as the sum of the smaller normalized fraction in each bin. The difference in overlap with O versus E equals the original distance contrast. Across 106 probe, subset and delay scores it agrees to $5.56\times10^{-17}$ or better. The two calculations share the exported data, command parsing and anatomical labels.

Balance every condition at 120 trial IDs. Where 240 were available, keep each of four subsets in turn. The [recount](relayverify.json) preserves both the positive mean and the adverse change with delay.

| Which 120 | TH mean at 75 ms | TH mean at 125 ms | Change |
|---|---:|---:|---:|
| First | +0.1416 | +0.0996 | −0.0420 |
| Last | +0.1237 | +0.0951 | −0.0286 |
| Even | +0.1470 | +0.1065 | −0.0405 |
| Odd | +0.1460 | +0.1075 | −0.0385 |

## What the archive can decide

The four TH animals set a strict limit. Even four directions out of four give a minimum one-sided exact sign probability of $1/16$ under independent fair signs. No effect size can meet a 5% threshold with that test. The individual directions, controls and sizes matter more here than a nominal count of spikes.

There is only one matched electrical setting per session. Current changes between animals do not test whether a particular input survives within one circuit. An average shape can match O while individual cells retain a transformed trace of E. A response can also depend jointly on both manipulations. The frequencies and latency distributions supply no matched counterfactuals for the [three-command comparison](math.md).

A useful next record would cross two randomly interleaved electrical labels with the same second pulse and delay in the same preparation. Check that the labels are readable early. Then test late label discrimination on held-out trials, with electrical-only controls, light alone, shuffled labels and a check for direct stimulus artifacts. Preserve trial identity, movement and absolute firing rates. A successful late read would rule out complete loss from that channel. Locating the return path would require an additional selective intervention. None of these measurements identifies a quantum origin.
