# J0651 with a locally measured tidal direction

22 December 2026 · [Protocol and error bound](protocol.md) · [Executable source](source.py) · [Results and signed residuals](result.json) · [Optical checks](optical.json) · [Study IDs and reproduction](../../../../repo/continuity/individual-parity.md#j0651-tidal-direction)

**The original GR example now passes with one quarter stored, one return per star, zero spin and both original stellar profiles.** The change is which direction the contact remembers. The stars need no change of mass, radius, response time or spin to recover this example. The example itself was chosen using timing. This is a retrospective recovery at identical inputs. The optical record does not establish those masses independently.

## Which step caused the missing power?

At masses 0.277 and 0.520 Suns and radii 0.0371 and 0.0142 solar radii, the original material rule returns the primary contribution after 92.848 seconds and the companion contribution after 16.047 seconds. The returning shear retains its old orientation in space. The three terms then deliver only 74.24% of the prompt power. Even at the most favorable point of the earlier Brown enclosure, the old decay magnitude cannot exceed 7.515. The survey requires at least 8.456.

The alternative records shear relative to the **local tidal axis** measured from the companion's differential acceleration. Each contact puts two signed in-plane projections and the remaining axial component on the existing line. The cells exchange those projections. At release the material couples them to the tidal axis it now senses. The signal can return after the original drive has switched off. Reversing the directional coupling makes the discrepancy larger. A rotation of the observer's coordinates leaves every work reading invariant.

On a circular orbit the deformation pattern turns at the orbital frequency, even if the material spins more slowly. In the exact direction limit this rule recovers prompt power algebraically. The nontrivial checks are finite measurement, energy balance, changing signals and the independently fitted optical states. The [exact pulse tests](test_source.py) compare source work at every step with the stored energy change and both outgoing fluxes. The proposed coupling assumes that the material can read this pattern. The work balance leaves open the angular momentum exchanged with that reader, the source of a common reference across the contacts, departures from a spherical self field and the dynamics of spin.

## Same star, same eclipse clock

The [survey](../../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/observations.md) uses 1,340 detections on 539 nights tied to four early groups. The derivative is −8.98671 with acceptance interval [−9.52250, −8.45574] in units of 10⁻¹² s/s. Positive residuals mean too little decay.

| Rule at the inherited masses and zero spin | Derivative | Model minus measurement | Survey |
|---|---:|---:|---|
| Original inertial orientation | −6.63016 | +2.35656 | Miss |
| Earlier change to primary profile 577 | −8.37414 | +0.61257 | Miss |
| Reversed directional coupling | −3.95270 | +5.03401 | Miss |
| Tidal direction, finite instrument | [−8.93092, −8.91825] | [+0.05579, +0.06846] | Pass |
| Prompt GR | −8.93092 | +0.05580 | Pass |

At the inherited masses and radii **every allowed spin feedback** gives a finite prediction inside [−9.47934, −8.91825]. The projected primary speed at 84.4° is 619.523 km/s. The eight later arrivals give χ² of 11.87 to 11.90 at the two zero-spin endpoints, against 15.51. At the same endpoints the eleven adverse eclipses give 28.48 against 19.68. No single derivative passes that eleven-arrival test. The central Brown masses instead give [−8.19901, −7.69043] over the full spin range. Even GR misses there.

The [finite calculation](sensor.py) uses eight potential samples at half a primary radius along each coordinate, with 20 fractional bits in normalized units. A bound for all orientations gives power at least 0.99858225. On 262,144 phases the two mean powers were both 0.99999829. Of 24 spatial and precision combinations, 22 have a uniform bound. At eight bits, moving the samples to one eighth and one sixteenth of the radius left only 64,716 and 2,384 fully readable phases out of 262,144. The unresolved trials are retained. The [interval repair](repair.md) also keeps the two adverse optical examples with total mass above one Sun.

## What happens before the clock is revealed?

The [matched fits](../spin/inertia/diagnostics/matched.json) were sealed using Gemini photometry and the primary velocity before evaluating the eclipse derivative. The [second calculation](optical.md) uses the matched fits' own profile inertias, weights, spins and aperture conventions. The stronger quartic error bound resolves every edge left by the first estimate without changing the assumed instrument. Full fits use all accepted frames. Each fold fits after withholding one of four disjoint groups of orbits. These are repeated analyses of the same observations.

| Optical solutions | Clock | GR passes | Finite direction covers | Both miss |
|---|---|---:|---:|---:|
| 320 full | Survey | 219 | 219 | 101 |
| 320 full | Preliminary 2019 | 94 | 94 | 226 |
| 1,280 fold fits | Survey | 800 | 800 | 480 |
| 1,280 fold fits | Preliminary 2019 | 359 | 359 | 921 |

Two survey fits on fold 3 illustrate why the choice of direction matters. At 90% rotation with a free brightness modulation, fitted relative eclipse delay and the updated spectra, the nominal seven-pixel reduction gives GR −8.46070. The signal carried by the stellar material gives −8.45529, just outside the survey. The finite tidal direction gives [−8.46071, −8.46060]. The centroid-inclusive fit repeats the split. Both have a separate problem with the assumed heat budget at that rotation.

At the preselected 95% spin, nominal Roche geometry and circular delay, the five-pixel Brown fit gives [−7.97095, −7.97085] and seven pixels give [−9.02505, −9.02494]. Only seven pixels reach the survey. Neither reaches the preliminary interval [−9.136, −9.044]. With the updated temperature both pass the necessary heat check. Both fail that check at the older temperature. [Completed optical and injection controls](../spin/inertia/diagnostics/recovery.md)

## Interpretation

The [separate comparison register](coverage.json) verifies the released target list and both preparations. It reports 49 direct whole cases, 13 covered by replacements, 19 direct components and this **one conditional calibration**. The shadow replacement uses the previously tested alternating exterior. The two open decisions in the frozen release remain visible. No assumption of one shared implementation enters this tally. The [private baseline replay](regression.json) has 260 cases, whereas the released edition has 261. All 968 private simulator tests passed. The wider simulator retains discrepancies outside the selected comparison.

## A check away from uniform rotation

The [eccentric pulsar comparison](eccentric-results.md) exercises a current whose magnitude and direction both vary. The two short crossing delays preserve the earlier accepted timing ranges. B1913 and J1757 both exclude the historical long delay even in the tidal frame. The J1757 central distance still gives a shared miss.
