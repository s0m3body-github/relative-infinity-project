# Can motion of the grid conceal the clock defect?

**One pair of ion speeds can hide it. Two different pairs cannot hide it with the same collinear drift.** The conclusion is conditional on a common projected rapidity, ordinary optical propagation and a particular material clock. The two laboratories do not measure their velocity relative to a hypothetical grid. Allowing an independent projected drift for each experiment removes this bound.

[Calculation](drift.py) · [Checks](test_drift.py) · [Numerical results](data/drift.json) · [Study handoff](shared.md)

## Two different experiments with lithium-7 ions

* [Reinhardt et al., Nature Physics 3, 861–864, final page](https://www.nature.com/articles/nphys778) used saturation spectroscopy in Heidelberg. At nominal speeds 0.030 and 0.064 in units of $c$, the geometric means of the parallel and antiparallel frequencies are 546466918577 ± 108 and 546466918493 ± 98 kHz. Take the second divided by the first, subtract one and report parts per billion. With zero assumed error correlation this gives **−0.15371 ± 0.26687 ppb**. The common transition frequency cancels. The paper's inferred rest frequency and test parameter reuse the data. Use the corrected published numbers including the optical and magnetic systematics. The [earlier dissertation, Table 7.6 and subsequent discussion](https://pure.mpg.de/rest/items/item_918569_1/component/file_918568/content) used a different reduction of overlapping observations.
* [Botermann et al., Table I](https://arxiv.org/abs/1409.7951) used two resonances in Darmstadt at about $0.338c$. Keep the [existing frequency reduction](../../../../synthesis/relativity/parity/clocks.py). The ratio fixes the speed class while the square root of the normalized product gives **+1.47448 ± 2.30031 ppb** after subtracting one. The two rest frequencies here are measured calibration inputs. The two experiments need no common fitted optical frequency.

## Passive coordinate changes and physically moving clocks

On the [uniform crossing network](shared.md) let both null spacings be $2T$ in units $c=1$. The time separating adjacent crossings along one ray is $T$. A plane wave at a vertex and its three predecessors in the scalar update give

$$\cos\Omega = \frac{1-t^2}{1+t^2}\cos b = \cos a\cos b,\qquad
t=mT/2,\quad a=2\arctan t.$$

Here $m$ is the wave parameter in inverse seconds, $\Omega$ is phase per $T$, and $b=pcT/\hbar$ is translation phase. A rest-frequency calibration alone would confuse $m$ and the inertial carrier. As in the [finite clock comparison](measurements.md), set $x=m_i c^2T/\hbar=\tan a$ from kinetic curvature. Assign the mass of one lithium ion as this calibration in the grid frame. The controlled boost of the **entire** mesh and both boundaries changes no cell area. Physically changing the beam velocity while the mesh stays fixed is a different test.

For grid rapidity $Y$ of a packet, $\tanh Y=\partial_b\Omega$ gives $\sin b=x\sinh Y$ on the low branch. At fixed momentum the derivative $\partial_a\Omega=\cos b/\cosh Y$ is the rate of an infinitesimal gap relative to its resting gap. With ordinary light wavefront factors the geometric mean cancels the usual velocity factor. For laboratory rapidity $y$ in the grid, a collinear speed pair with laboratory rapidities $y_0,y_1$ therefore gives

$$
D(x,y)=\sqrt{\frac{1-x^2\sinh^2(y+y_1)}{1-x^2\sinh^2(y+y_0)}}-1 .
$$

This assumes the optical calibration and velocity addition of the relativistic baseline, a common weak tag for the transitions, and one projected drift during each set of observations. It leaves out orbital orientation changes, transverse motion, sidereal sampling, recoil corrections to the tag and any grid dependence of the laboratory mass calibration. The calculation is a one-dimensional sensitivity study. A putative objective model would have to predict the laboratory projections.

Each pair has a null at $y=-(y_0+y_1)/2$ for every admissible $x$. Those nulls are **−0.0470483** and **−0.1761294**. At a fixed $y$ the response is monotone in $x$ on $0\le x\le0.1$, $|y|\le0.25$. For each pair invert the first crossing of two quoted errors in the direction of its prediction. For fixed $x>0$, the log of the ratio decreases with $y$ because $\log(1-x^2\sinh^2 Y)$ is strictly concave there. Each allowed interval in $y$ contains its null. Thus the largest shared $x$ occurs when the two limiting edges touch between the nulls, or at the boundary of the permitted drift range. Reverse the second projection for opposite beam directions. Tests independently scan 1,001 drift values per sign.

## Results

The standard prediction of zero gives signed residuals of +0.576 and −0.641 quoted errors, respectively. All intervals below use two errors **per measurement** and are conditional on the approximations above. They are not joint confidence regions.

| Drift assumption | Largest cycle in seconds | Key consequence |
| --- | ---: | --- |
| Both stationary, Heidelberg alone | $6.58987\,10^{-29}$ | Darmstadt would miss by −12.67 quoted errors at this boundary |
| Both stationary, both readings | $2.21484\,10^{-29}$ | Heidelberg prediction −0.07766 ppb, +0.285 errors |
| Equal projections, $\lvert y\rvert\le0.25$ | $3.94340\,10^{-29}$ | $y=-0.119533$, residuals +2 and −2 |
| Opposite projections, same range | $3.60031\,10^{-29}$ | $y=+0.108295$, residuals −2 and −2 |
| Either linked sign, $\lvert y\rvert\le0.0015$ | $2.22472\,10^{-29}$ | Darmstadt limits both |
| Independent projections | No bound in the scan | Both nulls are available at once |

The correlations of the two Heidelberg frequency means and of the two Darmstadt lab lasers were separately varied over −0.5, 0 and +0.5. Each Heidelberg speed was also varied by ±0.0005 to test reporting precision. These 81 combinations describe sensitivity, with no probability attached. The equal-projection boundary varies from $3.1770$ to $4.4855$ in units of $10^{-29}$ seconds. The parameter choices are diagnostic assumptions. The results constrain a physical update carried by the whole ion. They give no evidence that a nonzero cycle or a preferred frame exists.
