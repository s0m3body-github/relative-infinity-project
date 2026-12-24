# Can a closed cycle produce drift through connections alone?

**Follow-up.** The [full comparison](comparison.json) and [finite local exchange rule](links/README.md) separate a shift within a cell from crossings into the next one. [Finer momentum sampling](links/circulation/README.md#what-survives-finer-sampling) resolves the depth-30 sign disagreement. The [two-cycle speed comparison](links/circulation/README.md#measured-speed-curve) uses the measured centre of mass.

19 December 2026 · [Direct transport](pump.py) · [Second integration](transport.py) · [First measurements and controls](early.json) · [Independent refinements](refined.json)

The experimental controls can return to their starting values while the cloud moves into neighbouring cells. **Which neighbours become connected, and in what order, matters.** The same set of instantaneous energy levels can accompany forward motion, a return near the starting position or backward motion. This gives a concrete test for Hajduch's proposed local dynamics. A scalar indicating the total activity at each instant loses information needed to predict the sign.

![Two methods for predicting displacement with two choices of the short lattice depth](cycles.svg)

The chart shows simulations. The left panel uses the short-lattice depth in the supplement's text, the right uses the caption. Circles and squares overlap when both methods agree. [Figure source](figure.py) · Chart job `60072ac3d7104cf2aedd02bd194f7af4`

## The observation

[Nakajima et al., Nature Physics 12, 296–300 (2016)](https://www.nature.com/articles/nphys3622) used two optical lattices and a cloud of ytterbium-171. The long cell spacing $d$ is 532 nm. The stationary lattice period is half of that. The readout is the change of the centre of mass along the array, obtained by imaging the cloud. The lasers supply a periodic drive. Conservation of probability alone does not imply conservation of the atoms' energy.

[Figure 2 and accompanying text](https://arxiv.org/pdf/1507.02223#page=3) give two fitted displacements per 50 ms cycle in units of $d$. Use the first six cycles. Compare a slope through the origin after initial position subtraction and preserve each intermediate value and the endpoint ratio. The exact experimental regression weights are unknown. Use twice the quoted errors separately as a diagnostic and keep the sign prediction minus measurement. The ideal adiabatic reference is +1 for each.

| Preparation | Observed | Constant slices, 8192 per cycle | Midpoint, 2048 per cycle |
|---|---:|---:|---:|
| Short and long depths 20 and 30 recoil energies | +0.94 ± 0.07 | +1.000001 | +0.999998 |
| Sliding lattice, depths 0 and 40 | +0.94 ± 0.04 | +1.000000 | +1.000004 |

The two positive scores are consistent with both ideal predictions. An estimate of zero for every closed cycle misses both. The numerical differences between methods do not include physical errors from the simplified preparation.

[Figure 3](https://arxiv.org/pdf/1507.02223#page=3) shows the sign reversal and a second pair of paths with matching spectra. We retain these as direction checks, without manufacturing numerical uncertainties from the plotted curves. [Supplement S3 and Figure S6](https://arxiv.org/pdf/1507.02223#page=11) specify a 100 ms cycle. The first quarter advances the phase from zero to $\pi/2$. The next lowers the long lattice depth from 30 to 20 recoil energies. In the third quarter continue to $\pi$ or retrace to zero. Restore the initial depth during the last quarter. The accompanying text says the fixed short depth is 20 and the caption says 30. Both are retained as different input assumptions on one experiment.

| Path | Slow limit | Constant slices | Midpoint |
|---|---:|---:|---:|
| Reverse the simple 50 ms drive | −1 | −1.000001 | −0.999999 |
| Continue at depth 20 | +1 | +1.000027 | +1.000019 |
| Turn back at depth 20 | 0 | +0.000093 | −0.000030 |
| Continue at depth 30 | +1 | +0.976969 | +0.994015 |
| Turn back at depth 30 | 0 | +0.164575 | +0.020104 |

These rows use five cycles and the same slope convention. The 30-depth turn remains numerically unresolved. The coarser slice results in the first packets have larger discrepancies. Keep them to diagnose temporal resolution. The chart and table use the two specific refinements above, with 24 sites and 12 momenta for constant slices and 20 sites and eight momenta for the midpoint. The complete comparison will match common grids.

## Local history and observer

The assumed Hamiltonian is that of noninteracting quantum particles in the optical potential of Eq. 1 of the paper. We use a local finite difference chain with $n$ sites per cell, hopping $J=(n/\pi)^2$ in recoil energies, and local potential

$$
V(x)=-V_S\cos^2(2\pi x)-V_L\cos^2(\pi x-\phi).
$$

The energy unit is $h^2/(8md^2)$ and $x$ is position in cells. Start in the lowest band, uniformly sampling momenta. The representation by a boundary phase $k$ computes the periodic chain. For the two alternative sweeps, the potential profiles during the third quarter are spatial inversions. Inversion and complex conjugation preserve their instantaneous spectrum. The direction in which the occupied states connect across a boundary still changes. No displacement or measured slope is supplied to the propagator.

For each momentum, integrate the signed current $2J\,\mathrm{Im}(e^{ik}\psi_{n-1}^*\psi_0)$ across the boundary in recoil time, then add the change in mean position inside a cell. Average the result over prepared momenta. Reading only the local occupation at the final instant can miss transport by a whole cell. This is the distinction between an internal state returning and a history of passage through specific places.

One solver exponentiates each constant slice and integrates its current analytically. The second uses a unitary implicit midpoint update and checks the probability change against incoming minus outgoing current at every site over each cycle. Both remove a scalar phase common to the cell amplitudes in a given momentum sector. The slow limit independently follows the phase of occupied-state overlaps around the momentum circle. The finite motion uses no winding input. [Reversal, no drive, severed link and continuity tests](test_walk.py)

These calculations use established quantum dynamics. The proposed next simplification is a local exchange rule that derives the same drift and interference with a finite state per connection. To qualify, it must reproduce the direction checks without being handed a winding number. A periodically driven closed path in control space does not establish a microscopic closed trajectory for an individual atom. The later saturation caused by confinement, thermal population, imperfect filling, the real trap and camera response remain outside this model.

## Collection

[Two scheduled studies and pinned reductions](jobs.json) · [Comparison of both solvers](reduction.json) · [All controls](trials.py)

The baseline grid includes three resolution variations, broken and reduced contacts, a mass refinement, and a series of periods for the separate 30/30 speed experiment. Keep the 50 and 100 ms measurements distinct from that series. The speed series is a sensitivity test. Read the matched method differences before using a numerical discrepancy as a physical one.

From the project root, check the four studies and fetch the completed summaries and comparisons. The [material clock alternatives](../../../../gravity/material_universality/exchange_clock/capacity/progression/matter/families/README.md) are a separate test.

```sh
python3 -S -m rip_queue.client studies
mkdir -p build/brain-compute
for path in foundations/local_dynamics/motion_phase/connected_pump gravity/material_universality/exchange_clock/capacity/progression/matter/families; do
  for job in $(jq -r '.studies[].score' "$path/jobs.json") $(jq -r .id "$path/reduction.json"); do
    status="build/brain-compute/$job-status.json"
    python3 -S -m rip_queue.client status "$job" > "$status" || continue
    if jq -e '.run.status=="completed"' "$status" >/dev/null; then
      python3 -S -m rip_queue.client fetch "$job"
    fi
  done
done
```
