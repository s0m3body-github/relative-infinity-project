# Predicting the loaded clock from the boundary and the mass

Fix the rods around a small model region. Start a clock at one end and read it at the other. In the empty region it counts **2.8722813233**. Add a body travelling with it. For the agreed rod geometry, the refined signed-angle model gives the clock reading to within **0.000174** from one number, the added mass. A straight line in mass must miss by at least **0.0015767** somewhere over the same range. The clock first gains time and then loses it. [Finite certificate](results/proof.json)

Write the mass length in boundary units as $\mu=Gm/(c^2 L)$, where $L$ sets the length unit, and put $t=25\mu$. For every $0\le t\le1$ the following two-term correction suffices.

$$
\tau_{\rm short}(t)=\sqrt{33/4}+\frac{t(4-5t)}{400}.
$$

Counts are in the calibrated light-time unit. The coefficients round a quadratic matched to the model at zero, half and full load. All three inputs come from the specified gravity action. Substituting any rational mass needs only arithmetic and the shared empty-clock calibration. The error bound includes every mass between those used in making the approximation. [Mass family](results/family.json) · [Calculation of the uniform error](proof.py)

For a finite stationary clock on the proved mass-band geometry, subdivision contributes at most another $1021h$, where $h$ is the longest proper time segment in either preparation. Taking $h\le8\times10^{-7}$ suffices for **0.001** accuracy across the whole mass interval. The short reader uses rational arithmetic without reconstructing any rods inside the region. Run `python3 -S -m foundations.local_dynamics.free_clock.blocking.readout 0.02` for the half-load case. [Readout](readout.py) · [Finite-mesh conditions](bounds.md#domain-and-finite-roots)

## Which physics supplies the reading?

The outer tip-to-ring squared lengths are 1 and the six ring rods have squared length 8. Four angular sectors surround the timelike path. Its local material exchange counts proper time and supplies the source action $-8\pi\mu\sum\ell$. The curvature uses the oriented signed angles of Lorentzian Regge gravity. The empty clock sets the coefficient of proper four-volume. On each new time subdivision first match that same empty reading and then add the prescribed mass, keeping the coefficient fixed between preparations. Both the time edges and radial edges must satisfy their own equations. [Material law and the failed nonlinear alternative](../../../../repo/publication/2026-12-03-clock-and-gravity.md#a-clock-with-mass-added) · [Equations and boundary action](derivation.md)

| Four-dimensional cells | Clock at full load | Change from empty |
| ---: | ---: | ---: |
| 4 | 2.912806372 | +0.040525048 |
| 8 | 2.892656034 | +0.020374710 |
| 16 | 2.877825793 | +0.005544469 |
| 32 | 2.871950747 | −0.000330576 |
| 128 | 2.869817093 | −0.002464230 |
| 512 | 2.869678222 | −0.002603101 |
| 4,096 | 2.869669085 | −0.002612239 |
| Time-refined boundary calculation | 2.869668940 | −0.002612384 |

![At full mass the positive coarse clock shift crosses zero and settles near minus 0.00261. At the refined calibration the quadratic follows the clock across the mass range.](results/clock.png)

Varying every time edge and radial marker independently on the ring-symmetric geometry reproduces the local transfer calculation through 128 cells, with a maximum count difference of $1.3\times10^{-13}$. Interval arithmetic proves the opposite signs on 16 and 32 cells, including variations that break time-reflection symmetry. The refined calculation encloses the full-load clock in **[2.8696670999, 2.8696714458]**. Its error can also be bounded against the original finite cells. For any stationary mesh on the specified regular branch, let $h$ be the longest proper edge in either clock preparation. For $h\le0.001$ the calibrated full-load count is within $462h$ of the time-refined reading. Thus any two admissible meshes with $h\le10^{-6}$ differ by at most **0.000924**. This conservative guarantee and the much faster numerical convergence in the table have different evidential force. [All refined solves](results/readings.json) · [Independent solves](results/direct.json) · [Hypotheses and error proof](bounds.md)

At one nonzero mass, about **0.0249922**, the same clock reading survives *every* straight subdivision exactly. Here the local radial force vanishes on the inherited geometry, including cuts of unequal duration. Hold the refined empty calibration fixed for this statement. Moving away from this mass generally requires the interior geometry to adjust. [Exact subdivision condition](derivation.md#when-any-straight-subdivision-is-exact)

The boundary matters. Give opposite rod pairs squared lengths 6, 8 and 10. Their mean is still 8. On four cells the same matched empty reading and full mass now give **2.908394007** instead of **2.912806372**. At a common volume coefficient, the two loaded-minus-empty shifts are **0.035716430** and **0.040525048**. This is a finite counterexample to specifying the boundary by its mean alone. The angular sectors in the refined table all retain their original shape. [Independent shape calculation](shape.py) · [Both calibration controls](results/shape.json)

These are predictions for a prescribed region with fixed outer intervals. Their compactness also follows within discrete GR. Transferring the same material clock rule throughout a general evolving region, or obtaining the signed-angle action from the proposed computational exchanges, still needs a physical derivation. The laboratory comparison remains the moved tungsten and falling rubidium clouds. It uses their actual weak-field geometry and has a separate apparatus uncertainty. [Observed phase and residuals](../../../../repo/publication/2026-12-03-clock-and-gravity.md#atoms-near-tungsten)

## Reproduction

Run from the project root. The finite certificates use integers and rational inputs. The direct multivariable solve uses NumPy and SciPy. To draw the figure, use Matplotlib. [Research environment dependencies](../../../../gravity/vacuum_wave/requirements.txt)

~~~sh
python3 -S -m unittest simulator.test_clock_blocking
python3 -S -m foundations.local_dynamics.free_clock.blocking.study
python3 -S -m foundations.local_dynamics.free_clock.blocking.boundary
python3 -S -m foundations.local_dynamics.free_clock.blocking.proof --jobs 4
python3 -S -m foundations.local_dynamics.free_clock.blocking.shape
python3 -m foundations.local_dynamics.free_clock.blocking.direct
python3 -m foundations.local_dynamics.free_clock.blocking.figure build/clock-blocking.png
~~~
