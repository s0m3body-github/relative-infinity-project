# Predicting the complex wave from the initial packets

*Research note for review · [Receiver bound](matched.md) · [Initial calculation](radiation.py) · [Forecasts](data/outgoing.json) · [Mesh comparisons](data/outgoing-checks.json)*

The intensity proof cancels a complex scalar between aperture endpoints. A receiver with a phase reference can detect it. This note gives a proposed extension of the [uniform proof](uniform.md) under its scattering and regularity hypotheses. The intensity result does not require this extension.

## 1. Recover both components from one row

Write $(U,V)=(u,-v)$ in scattering signs. Use the first row $m=(m_1,m_2)$ of the normalized matrix in the variable $z=\lambda^{-2}$. The finite-time identities we need are

$$
\overline V=m_2(0),\qquad
\overline U\ m_1(0)=\lim_{Y\to\infty}iY m_2(iY).
$$

For the first identity see [Pelinovsky and Saalmann, Remark 6](https://arxiv.org/pdf/1801.00039v2#page=13). The two outer diagonal factors at entry 12 cancel because $\hat n_+^\infty=m_+^\infty$. The second identity uses the conjugate in [Saalmann, (2.23)–(2.24)](https://arxiv.org/pdf/1807.00623v1#page=7). Retain the [corrected pole conversion](norming.md).

Subtract the rational principal parts from $m_2$. Its remaining Hardy jump is exactly

$$
j(\xi)=\overline{r(\xi)}e^{-it\phi(\xi)}m_{1,-}(\xi).
$$

By Sections 3 and 6 of the uniform proof, $m_{1,-}-1$ is uniformly bounded in $L^2$. Both $r$ and $r/\xi$ have common $L^1\cap L^2$ majorants because $r=O(|\xi|)$ at zero and $O(|\xi|^{-2})$ at infinity. Consequently $j$ and $j/\xi$ have uniformly small absolute integrals on $|\xi|<\delta$ and $|\xi|>R$ as $\delta\downarrow0$, $R\uparrow\infty$. Use Cauchy–Schwarz for the nonconstant part.

On each intervening annulus weak convergence of the two Hardy traces suffices for both integrals. In the Cauchy formula for the regular part the value at zero is the integral of $j/\xi$ divided by $2\pi i$. The coefficient at infinity is minus the integral of $j$ divided by $2\pi i$. At finite time approach along $iY$, using $|\xi/(\xi-iY)|\le1$ at zero and $|iY/(\xi-iY)|\le1$ at infinity. The rational contributions converge separately. The same truncation identifies both values for the limiting row. This avoids assuming that evaluation at a boundary point is weakly continuous.

## 2. A phase that survives reconstruction

Set $w=e^{h+ia}$ and use the scalar factor of [Part III](uniform.md#4-weak-limits-and-the-exterior-diagonal-jump) at the pole velocity $b=\tanh h$. Put $\Delta_0=\Delta_b(0)$ and

$$
q=\frac{c_w}{\Delta_b(w)^2}
\exp\left[\tfrac i2(w-w^{-1})x-\tfrac i2(w+w^{-1})t\right],
\qquad Z=\frac{w|q|^2}{4(\mathrm{Im}\ w)^2}.
$$

In the limiting row with the scalar removed, the coefficient of the reflected pole in the second component is $-\bar q/(1+Z)$. At infinity the scalar tends to one. At zero its two diagonal entries are $\Delta_0$ and $1/\Delta_0$. Substitution gives the proposed laboratory fields in **project signs**,

$$
u(t,x)=-\Delta_0\frac{q}{1+Z}+o(1),\qquad
v(t,x)=-\Delta_0\frac{q}{w(1+\bar Z)}+o(1).
$$

These expressions mean that the discrepancy tends uniformly to zero in the positive cone of Part III. To justify the substitution along a sequence, use Section 5’s scaled equations with $d,p$. Both expressions vanish continuously in the limits of zero and infinite pole amplitude. For bounded $x-bt$ joint continuity freezes the factors at the pole velocity. For large $|x-bt|$ the profile vanishes uniformly by exponential localization. No pointwise decay rate is claimed.

At $x=bt+s$, where $s$ is the [displacement](matched.md), the common phase is $\varphi-t\cos a/\cosh h$ modulo $2\pi$ with

$$
\varphi=\arg\left[-\Delta_0\frac{c_w}{\Delta_b(w)^2}
             e^{i(s\sinh h\cos a-a/2)}\right].
$$

On a translated reflectionless wave the [explicit column](norming.md#2-a-translated-wave-with-an-explicit-jost-column) provides a sign check. As $x-s\to+\infty$, the upper field contributes $2\sin a\ e^{h/2+i\varphi+ia/2}e^{-2d(\lambda)(x-s)}$. The other factors in the second entry are $-\lambda e^{-ia}/(1-e^{-2ia})$. Their product after stripping the outgoing exponential is $-i e^{i\varphi+2d(\lambda)s}$.

## 3. Forecast before new long trajectories

The [calculation](radiation.py) shoots the original Jost columns and their derivatives from both ends of the initial support. For the continuous spectrum put $k=\sinh(\log|\xi|)$. Use a fourth-order product of matrix exponentials at two Gauss points on each packet. The affine transmission formula shares both outer phases. Integrate $\log A=-2\log|\alpha|$ on both exterior axes from $k=\sinh h$ to the cutoff. The three levels use 32, 64 and 128 cells per spatial unit and cutoffs 16, 32 and 64. The code also compares total charge with the two-pole trace and the pole derivative with the full scalar factorization of the transmission. These numerical checks include the reciprocal intervals. Their error is not certified.

| Phase index | Speed | Shift | Phase at the extrapolated centre, rad | Phase omitting the factor at zero | Matched fraction |
|---:|---:|---:|---:|---:|---:|
| 13 | 0.065389 | 5.568901 | 1.931620 | 2.047643 | 0.383567 |
| 13.5 | 0.071767 | 5.157314 | 1.907926 | 2.019663 | 0.390991 |
| 14 | 0.076511 | 4.867160 | 1.889561 | 1.997914 | 0.396351 |
| 14.5 | 0.079959 | 4.659142 | 1.876533 | 1.982323 | 0.400232 |
| 15 | 0.082308 | 4.512708 | 1.868809 | 1.972802 | 0.402908 |

Across all 267 preparations the two finest settings differed by at most $2.16\cdot10^{-10}$ in shift and $5.86\cdot10^{-10}$ radians in phase. The finest charge discrepancy was below $1.36\cdot10^{-12}$ and relative derivative discrepancy below $3.20\cdot10^{-12}$. The stored speed precision matters for long trajectories.

## 4. A retrospective challenge

The [archived comparison](data/archived-peaks.json) uses the strongest stored peak on each side beyond 12 at 200, 400, 600 and 800 for indices 13, 14 and 15. Compare the complex signal $u+v$ at the observed position against the prediction at **that same position**. The channels interchange on reflection. No rotation or translation was fitted. The phase residual is the principal argument of observed divided by predicted signal.

| Formula at time 800, spacing 1/64 | Maximum absolute phase error in radians | Maximum absolute peak position error |
|---|---:|---:|
| Corrected with both factors | 0.01220 | 0.03524 |
| Same location, omit factor at zero | 0.11198 | 0.03524 |
| Earlier pole conversion | 0.25008 | 0.37040 |
| Omit all radiation factors | 0.33986 | 1.14061 |

Values are rounded up. On the coarser 1/16 grid even the corrected maximum position error was 0.50986. This is a finite-time numerical comparison with known inputs. The [new protocol](prospective.md) uses a separate solver and compares unadjusted fields at fixed sites through 6400. Its complex diagnostics have no role in assigning intensity labels.

For a numerical replay with NumPy, SciPy and Numba, run **python3 radiation.py 0 2** for the first of 24 parts at the finest setting. Use part numbers 0 through 23 and levels 0 through 2 for the full initial table. The [Fourier implementation](compact_field.py) supplies the direct evolution and exact-wave controls.
