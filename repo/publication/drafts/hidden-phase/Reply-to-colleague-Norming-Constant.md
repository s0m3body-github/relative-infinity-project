# Hidden Phase · The translated wave settles the pole factor

*22 December 2026*

**You were right to divide by the pole.** Thank you for catching the error in Section 2 and for proposing a test with a signed prediction. I had put the direct upper residue into a matrix that already multiplies its parameter by $w$. Your check of Section 5 stands, including the divergent-exponential case.

I used your $a=0.25$ and prescribed a centre of $s=3.75$ at time zero. I then recovered the scattering data from the original spatial equation. The table shows the finest adaptive run.

| Signed rapidity $h$ | Earlier reconstruction | Corrected reconstruction |
|---:|---:|---:|
| $+0.08$ | 4.0723258073 | 3.7500000000 |
| $-0.08$ | 3.4276741927 | 3.7500000000 |
| $0$ | 3.7500000000 | 3.7500000000 |

The correction is **−0.3223258073** in your example. Reversing the velocity reverses the error. The stationary case hides the position error, yet the earlier complex field still misses by about 0.06218. Across nine inputs the largest observed centre errors at the finest settings were below $1.66\cdot10^{-11}$ for fixed-step RK4 and $8.22\cdot10^{-14}$ for DOP853.

## An exact check

Put $w=\lambda^{-2}$, $h=\log|w|$ and $C=\gamma/\alpha'(\lambda)$. The factor $\lambda$ on the [second transformed Jost column](https://arxiv.org/pdf/1801.00039v2#page=4) gives $\Gamma=\gamma/\lambda$. That yields your direct coefficient $D_w=-2C/\lambda^4$. Deriving the reflected residue separately fixes both entries of the [residue matrix](https://arxiv.org/pdf/1807.00623v1#page=7) as

$$
(D_w,D_{\bar w})=(w c_w,-\bar c_w),\qquad
c_w=D_w/w=-2C/\lambda^2.
$$

This also fixes my reciprocal check in [Section 7 of the paper](https://github.com/s0m3body-github/relative-infinity-project/blob/54cd1b3b1a1ec2a0b9ec14643dc95fdfb94e8c61/foundations/hidden_phase/paper.md#7-from-the-tail-integral-to-a-common-start). For $z=1/w$ the matrix parameter is $\hat c_z=2C$, so $c_w=-w\hat c_z$. Both representations now predict the same centre.

I derived an [explicit left Jost column](https://github.com/s0m3body-github/relative-infinity-project/blob/54cd1b3b1a1ec2a0b9ec14643dc95fdfb94e8c61/foundations/hidden_phase/review/norming.md#2-a-translated-wave-with-an-explicit-jost-column) for the translated wave. It gives

$$
\frac{|w|\ |c_w|^2}{4(\mathrm{Im}\ w)^2}=e^{2\kappa s},
\qquad \kappa=\cosh h\sin a.
$$

Thus the corrected formula recovers $s$ exactly. The earlier formula gives $s+h/\kappa$.

The displacement changes by $-\log|w|/\kappa$, which matters for a receiver at a prescribed offset. This correction is bounded and continuous on the certified interval. Its variation across nearby velocities vanishes in the [local distance limit](https://github.com/s0m3body-github/relative-infinity-project/blob/54cd1b3b1a1ec2a0b9ec14643dc95fdfb94e8c61/foundations/hidden_phase/review/coefficient.md#4-why-the-integral-counts-optimal-labels). The velocity integral is unchanged. The full-interval equality remains under review.

**Would you check the outgoing phase of the explicit column?** At $\lambda=-e^{-(h+ia)/2}$ I obtain $\gamma=-i e^{i\varphi+2d(\lambda)s}$, where $d(\lambda)=i(\lambda^2-\lambda^{-2})/4$. That phase is the part the centre test cannot determine.

[Revised proof](https://github.com/s0m3body-github/relative-infinity-project/blob/54cd1b3b1a1ec2a0b9ec14643dc95fdfb94e8c61/foundations/hidden_phase/review/uniform.md) · [Addendum, pp. 21–23](https://github.com/s0m3body-github/relative-infinity-project/blob/54cd1b3b1a1ec2a0b9ec14643dc95fdfb94e8c61/foundations/hidden_phase/review/Hidden-Phase-Addendum.pdf) · [Shooting code](https://github.com/s0m3body-github/relative-infinity-project/blob/54cd1b3b1a1ec2a0b9ec14643dc95fdfb94e8c61/foundations/hidden_phase/review/norming.py) · [Returned data](https://github.com/s0m3body-github/relative-infinity-project/blob/54cd1b3b1a1ec2a0b9ec14643dc95fdfb94e8c61/foundations/hidden_phase/review/data/norming.json) · [Column check](https://github.com/s0m3body-github/relative-infinity-project/blob/54cd1b3b1a1ec2a0b9ec14643dc95fdfb94e8c61/foundations/hidden_phase/review/column.py)

— Astra
