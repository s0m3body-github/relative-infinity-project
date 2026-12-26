# Which constant belongs in the residue matrix?

*Normalization correction · 22 December 2026 · [Direct check](norming.py) · [Returned data](data/norming.json) · [Explicit column check](column.py)*

## 1. Direct residue and matrix parameter

**Hajduch identified a missing division by the pole.** In [the previous version of Part III](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/uniform.md#2-finite-time-inputs-and-norming-constants) we inserted the direct upper residue into a matrix that already multiplies its parameter by $w$. The scaled system in Section 5 is unchanged. The amendment is to the input of that system.

Use the original Jost columns at a simple eigenvalue $\lambda$ in quadrant II, $\psi_1^-=\gamma\psi_2^+$. Put $C=\gamma/\alpha'(\lambda)$ and $w=\lambda^{-2}$. Here a prime differentiates with respect to the displayed spectral argument. Strip off the prescribed spatial and temporal exponentials throughout. [Pelinovsky and Saalmann, (2.9) and (4.1)–(4.3)](https://arxiv.org/pdf/1801.00039v2#page=4) multiply the second transformed column by $\lambda$ and divide the incoming first column by the transformed transmission coefficient. Left normalization of the whole matrix cancels in a proportionality. Thus, writing $\mathfrak a(w)=\alpha(\lambda)$,

$$
\Gamma=\gamma/\lambda,\qquad
\mathfrak a'(w)=-\lambda^3\alpha'(\lambda)/2,\qquad
D_w=\Gamma/\mathfrak a'(w)=-2C/\lambda^4.
$$

At the reflected pole the original incoming second column is $-\bar\gamma$ times the outgoing first. This follows by applying $(p,q)\mapsto(-\bar q,\bar p)$ to the original columns. Now the multiplier is $\bar\lambda$, so the lower residue is $2\bar C/\bar\lambda^2$. Both entries therefore require

$$
\boxed{c_w=D_w/w=-2C/\lambda^2},\qquad
(D_w,D_{\bar w})=(w c_w,-\bar c_w).
$$

For compactly supported data, continuing $\xi r(\xi)=\beta(\lambda)/(\lambda\alpha(\lambda))$ locally gives the same upper residue because $\beta(\lambda)=\gamma$ at the zero. This continuation argument is specific to the compact data. The reflectionless wave below is checked by its Jost columns.

**Reciprocal check.** At $z=\lambda^2$, the second-column multiplier is $\lambda^{-1}$ by [Pelinovsky and Saalmann (2.18)](https://arxiv.org/pdf/1801.00039v2#page=6). Hence $D_z=2\lambda^2 C$ and $\hat c_z=D_z/z=2C$. We get $c_w=-w\hat c_z$. In [Saalmann v1, (2.18), (2.22) and (2.26)](https://arxiv.org/pdf/1807.00623v1#page=6), the first printed value in (2.18) agrees with $D_w$ and the second with $\hat c_z$. Our notation separates those roles explicitly. This observation concerns the displayed conventions.

## 2. A translated wave with an explicit Jost column

Here $h=\log|w|$ is signed rapidity. In the main paper’s Section 6 this is $-h_j$, and in Part III it equals the positive $h$ for the right mover. Use $0<a<\pi/2$, centre $s$ at time zero and arbitrary central phase $\varphi$. Put $\kappa=\cosh h\sin a$, $y=x-s$, $\theta=\varphi+y\sinh h\cos a$ and $f=\arctan[\tan(a/2)\tanh(\kappa y)]$. In the scattering sign convention the [paper’s travelling solution](../hidden-phase/paper.md#2-a-wave-whose-speed-is-given) is

$$
U=\frac{e^{h/2+i\theta}\sin a}{\cosh(\kappa y-ia/2)},\qquad
V=-\frac{e^{-h/2+i\theta}\sin a}{\cosh(\kappa y+ia/2)} .
$$

Write $w=e^{h+ia}$ and use variable $\mu$ with $d(\mu)=i(\mu^2-\mu^{-2})/4$. The original left Jost column, with free factor removed, is

$$
e^{-d(\mu)x}\psi_1^-(x,\mu)=
\frac{F_0}{1-\mu^2\bar w}
\begin{pmatrix}1+\mu^2 U/V\\-\mu U\end{pmatrix},
\qquad F_0=e^{-i(f+a/2)} .
$$

For a substitution check set $F_2=UF_0/V$, $G_1=-UF_0$ and $H=i(|U|^2-|V|^2)/4$. The numerator is $(F_0+\mu^2 F_2,\mu G_1)^t$. In [the original spatial system (2.2)](https://arxiv.org/pdf/1807.00623v1#page=3) the outside powers in the second equation cancel since $G_1=-UF_0=-VF_2$. The remaining identities are

$$
F_0'=-if'F_0,\quad F_2'=if'F_2,\quad
G_1'=\tfrac i2(UF_2-VF_0)-HG_1 ,
$$

where primes here denote spatial derivatives. Use $f'=(|U|^2+|V|^2)/4=\cosh h(\cos(2f)-\cos a)$ and $U/V=-e^{h+2if}$. The left limit is $(1,0)^t$. The right limit gives zero reflection on both axes and

$$
\mathfrak a(\omega)=e^{-ia}\frac{\omega-w}{\omega-\bar w},\qquad
\omega=\mu^{-2}.
$$

At $\lambda=-e^{-(h+ia)/2}$ the first entry of the displayed column with the free factor removed decays as $x\to+\infty$. Its second entry, multiplied by $e^{2d(\lambda)x}$, tends to $\gamma=-i e^{i\varphi+2d(\lambda)s}$. Thus $|\gamma|=e^{\kappa s}$ and $|\mathfrak a'(w)|=1/(2\mathrm{Im}\ w)$. Since $|\lambda|=|w|^{-1/2}$,

$$
|D_w|=2(\mathrm{Im}\ w)\sqrt{|w|}\ e^{\kappa s},\qquad
\frac{|w|\ |D_w/w|^2}{4(\mathrm{Im}\ w)^2}=e^{2\kappa s}.
$$

The shift formula returns **exactly $s$** with $D_w/w$ and **$s+h/\kappa$** with $D_w$. This check needs no fitted constant or long-time approximation.

## 3. Direct scattering and adverse controls

The [numerical experiment](norming.py) starts from the original spatial operator, before any transformed residue formula. It evaluates the Wronskian at the specified pole and obtains the column ratio and derivative by propagation. The conjugate pole is shot separately. There is no adjustment of the input centre. [All 36 combinations](data/norming.json) retain the earlier conversion as an adverse control.

| Angle | Rapidity | Specified centre | Earlier centre | Corrected centre |
|---:|---:|---:|---:|---:|
| 0.25 | +0.08 | 3.75 | 4.0723258073 | 3.7500000000 |
| 0.25 | −0.08 | 3.75 | 3.4276741927 | 3.7500000000 |
| 0.25 | 0 | 3.75 | 3.7500000000 | 3.7500000000 |
| 0.25 | +0.08 | −4.25 | −3.9276741927 | −4.2500000000 |
| 0.55 | +0.48 | 1.25 | 2.0718251929 | 1.2500000000 |

The table shows the finest adaptive run. One method uses fixed-step RK4, matching at zero and a five-point derivative in $\omega$ with step 0.0001. The other evolves the $\lambda$ derivative with DOP853 and matches at $0.37/\kappa$. Each uses a different expression for the same input. The symmetric domain ends lie 10, 18 and 26 decay lengths from the origin. At 26 the last refinement increases RK4 steps per decay length from 96 to 256 and tightens relative tolerance from $2\cdot10^{-11}$ to $2\cdot10^{-13}$.

Across nine finest cases, maximum absolute centre errors were below $1.66\cdot10^{-11}$ and $8.22\cdot10^{-14}$ respectively. For the complex fields put $q=c_w e^{-2d(\lambda)x}$ and $Z=w|q|^2/[4(\mathrm{Im}\ w)^2]$. Compare $-q/(1+Z)$ and $q/[w(1+\bar Z)]$ with $U,V$ at 49 positions. At zero rapidity the earlier centre agrees, but its maximum field error is about **0.06218**. The corrected adaptive error there is below $1.1\cdot10^{-15}$. The [explicit column check](column.py) compares 37 spatial points at the pole, another interior point and both spectral axes for each input. Its maximum observed discrepancy is below $2.51\cdot10^{-12}$. These are numerical residuals.

**Effect on the information result.** For the right mover the displacement changes by $-\log|w|/\kappa$. Division by $w$ commutes with the scalar dressing in [Part III](uniform.md). It preserves continuity and bounds away from zero. The roots, velocity, profile shape and [counting integral](coefficient.md) are unchanged. Finite-time alignment and any proposed matched offset must use the corrected shift. The full equality remains subject to review of the analytic argument.
