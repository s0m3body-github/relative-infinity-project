# Can one material survive more than one observation?

[Results](README.md) · [Calibration inputs](data.json) · [First comparison](radius.json) · [Transfer inputs](held.json) · [Frozen source curves](curves.json)

## Material and observations

Use the [previous cold neutron gas](../../../gravity/compact_binary/strong_fall/support/elastic/README.md) with its unchanged particle mass, two spin states and dimensionless Fermi momentum $x$. The dimensionless number density is $x^3$. A constant contact adds $k_{\rm m}x^6/2$ to both energy density and pressure. Try 24 fixed strengths, including the original seven. A second family uses seven of those strengths below one of eight transition momenta, with one constant slope $s=dp/d\epsilon$ above it. For log chemical potential $h$, set

$$
\epsilon=\epsilon_t+\frac{\epsilon_t+p_t}{1+s}
\left[\exp((1+1/s)(h-h_t))-1\right],\qquad
p=p_t+s(\epsilon-\epsilon_t).
$$

The energy, pressure and chemical potential are continuous. The speed of sound changes abruptly to $\sqrt{s}$, with $s=1/3,1/2,3/4,1$. This is a material hypothesis introduced to test whether a less compressible core could support a heavy star while keeping its lighter counterpart small. It adds parameters, has no microscopic derivation and is shared by the count and GR calculations. No posterior probability follows from counting grid entries.

[Count and areal solvers](material.py) · [Interval logic](radii.py) · [Tests](test_material.py)

Integrate the two count potentials at fixed central $h$ from the centre to zero pressure. Use the areal gradient to recover the mass and independently check the asymptotic lapse derivative. Separately integrate the spherical GR equations in the square root of the fractional enthalpy deficit. Search central depths from 0.008 to 1.35 on two grids, refining sampled maxima. Use the first rising branch for this screen. These searches can miss a branch. Keep a sampled first peak of at least 1.94 solar masses as the earlier plausibility requirement. A solution must also exist at the target radio mass. Test the spherical backgrounds of the central rotating configurations and the J0337 calibration for radial stability with the same material. This does not certify stability under rotation.

Apply [Konstantinou and Morsink, equations 1, 3 and 4 and Table 1](https://arxiv.org/pdf/2206.12515#page=6) at fixed central density and solve for the specified **rotating** mass. Their compactness argument uses solar masses per km. Keep the zero-spin calculation separately at the same target mass. The working screen accepts the correction only for $0.09\le M_*/R_*\le0.21$ in those units, spin below 80% of estimated breakup and nonnegative shifts. This is a chosen sensitivity window. The relation was calibrated on other equations of state. It has no guaranteed bound for these materials. It cannot settle discrepancies of tens of metres.

| Pulsar | Common timing mass in solar units | Spin, Hz | First central radius interval, km | Second central radius interval, km |
|---|---:|---:|---:|---:|
| J0437−4715 | 1.418 ± 0.044 | 173.7 | [10.73–12.31](https://arxiv.org/abs/2407.06789) | [11.82–15.14, model 5](https://arxiv.org/pdf/2512.08790#page=10) |
| J0740+6620 | [2.08 ± 0.07](https://arxiv.org/abs/2104.00880) | 346.532 | [11.61–13.77](https://arxiv.org/abs/2406.14466) | [11.79–15.01, hydrogen](https://arxiv.org/pdf/2406.14467#page=11) |
| J0614−3329, after selection | [1.44 ± 0.07](https://arxiv.org/pdf/2609.00965#page=5) | 318 | [9.43–11.30](https://arxiv.org/abs/2506.14883) | [9.88–12.77](https://arxiv.org/abs/2609.00965) |

These are approximate 68% marginal credible intervals for the equatorial radius. The same pulsar contributes shared photons and timing information to its two analyses. We require both intervals for a common central example. They overlap in every pair. No measurement was dropped or merged. The tests use no joint posterior or correction for the search over alternatives. A result outside a central interval does not establish physical exclusion. The signed distance in the code is zero inside an interval and signed excess beyond the nearer edge otherwise. At J0614 retain both 1.50 and 1.51 as upper mass variants.

## A frozen transfer

Freeze the two material choices selected on the first two pulsars before running the third star and the tidal experiment. Carry seven adverse or neighbouring materials as controls. The 18 bracket tables in [curves.json](curves.json) come from the earlier workers. Every completed comparison retains the source digests. The additional observations were public. This is a retrospective transfer, with no claim of prospective blinding.

Use the [GW170817 low-spin summary](https://arxiv.org/pdf/1805.11579#page=8) for source-frame chirp masses 1.185, 1.186 and 1.187 solar masses, and nine mass ratios between 0.73 and 1. For a ratio $q=m_2/m_1$, $m_1=\mathcal M(1+q)^{1/5}/q^{3/5}$. Use the same material for both components. The two calculations solve for the spherical background and then use the **conventional GR quadrupolar tidal response**. This additional assumption is a material test. Spherical count dynamics alone supplies no quadrupole law.

[Transfer code](transfer.py) · [Reduction](held.py) · [Tests](test_transfer.py)

Use the [second-order and logarithmic derivative forms](https://arxiv.org/pdf/1004.5098#page=2) with the regular central solution. Match the vacuum with [Hinderer's corrected equation 23](https://arxiv.org/pdf/0711.2420#page=1). The density stays continuous at the change of stiffness. For compactness $C=GM/(Rc^2)$ evaluate $\Lambda=2k_2/(3C^5)$ and

$$
\tilde\Lambda=\frac{16}{13}
\frac{(m_1+12m_2)m_1^4\Lambda_1+(m_2+12m_1)m_2^4\Lambda_2}
{(m_1+m_2)^5}.
$$

Preserve both the 90% highest-density interval 70–720 and the central interval 110–800 with median 300. They summarize one analysis. The 27 mass settings are a sensitivity grid over quoted marginal limits. They do not reconstruct the joint posterior and need not all be jointly likely. We use zero-spin equilibrium tides under the low-spin comparison. No waveform or detector likelihood has been refitted.
