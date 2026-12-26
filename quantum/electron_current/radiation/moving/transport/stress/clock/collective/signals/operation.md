# Can the same material pass simply because of how we operate the source?

[Overview](README.md) · [Receiver and energy](receiver.md) · [Actuator protocol](switch.md) · [Resolution protocol](tail.md) · [Run record](runs.md)

**Yes, for the slowest switch.** This control leaves every coupling and the duration unchanged. The unrestricted field fails at 1,085 of 6,156 waits and preparations with the original switch at rise 128. Smoothing the switch removes every one of those failures. It makes the worst error larger at rise 2. A late reading after a gentle preparation cannot by itself establish that the internal levels share their environment.

## Change one part of the apparatus

Keep the held source level, radius 8 shell, point clock at radius 30, gain 0.001, unrestricted medium, both material kernels and length-64 exposures of the [delay scan](delays.json). The only change is the externally imposed history. For $0<t<\tau$ use

$$
 f'_0(t)=\frac{\pi}{2\tau}\sin(\pi t/\tau),\qquad
 f'_1(t)=\frac{8}{3\tau}\sin^4(\pi t/\tau).
$$

Both increase the source from zero to one. The second has a **higher** peak rate. No mode frequency or measured response enters its definition. This is a new choice of actuator, uncalibrated against a physical source. It changes neither the material Hamiltonian nor the static shift.

Write $y=t/\tau-1/2$ and $x=\omega\tau$. On $|y|\le1/2$, $\tau f'_1=1+(4/3)\cos(2\pi y)+(1/3)\cos(4\pi y)$. Integrating against $\cos(xy)$ gives

$$
 L_1(x)=\frac{128\pi^4\sin(x/2)}
 {x(x^2-4\pi^2)(x^2-16\pi^2)} .
$$

The [calculation](smooth.py) uses the sum of shifted sinc functions at all arguments, including 0, $2\pi$ and $4\pi$. A separate quadrature checks these removable values. Use $|L_1|\le1$ everywhere. Beyond $4\pi$ the same formula with $|\sin|\le1$ gives a decreasing bound, to be used if tighter. The original envelope there is $\pi^2/(x^2-\pi^2)$. The ratio of the two algebraic bounds is

$$
 \frac{128\pi^2(1-\pi^2/x^2)}{x^3(1-4\pi^2/x^2)(1-16\pi^2/x^2)} .
$$

For the recorded positive mode masses above 0.6 and $\tau=128$, put $x\ge76.8$. Bounding the numerator factor by one and the denominators at 76.8 gives a ratio below 0.004. This comparison concerns **envelopes**. The first transform itself has zeros. The old worst transient bound below 0.179 therefore predicts one below 0.00072. Using each actual mode in the [energy inequality](receiver.md) tightens this to 0.000454. Even adding the absolute stationary offset gives $|B_T-1|<0.002995$ for every later start at this duration, for the twelve specified combinations. This is conditional on the computed spectrum and diagonal clock.

## The signed answer and what it costs

The [refined archive](tails.json) reports the largest departure from stationarity with its sign, over 513 waits on each of twelve combinations. The common time reference and material charges are unchanged.

| Rise | Original extreme | Smooth extreme | Original misses | Smooth misses | Smooth all-wait bound |
|---:|---:|---:|---:|---:|---:|
| 2 | −17.37417 | −17.85271 | 6,154 | 6,153 | 122.943 |
| 32 | +0.262677 | +0.074591 | 5,646 | 3,929 | 0.830105 |
| 128 | −0.01841058 | −0.00002225 | 1,085 | 0 | 0.000454 |

The original worst case at wait 47 is a different question from the new worst wait. For this fixed equal-mass receiver and the upper lightest local source at rise 128, the [population readout](smooth.json) gives −0.01841057851 and −0.00000640373. Neither value includes the stationary offset $B_*-1=0.00254096$.

For that same source, multiply each excess energy above the final static configuration by $\gamma N c_{s\mu}^2$ before summing.

| Field energy after the switch | Original | Smooth |
|---|---:|---:|
| Common outgoing mode | $9.1508244\times10^{-6}$ | $1.4184903\times10^{-5}$ |
| All massive modes | $5.7598\times10^{-12}$ | $1.5352\times10^{-17}$ |
| Total excess | $9.1508301\times10^{-6}$ | $1.4184903\times10^{-5}$ |

A small massive wave can dominate a small level difference. The larger common wave has already passed the detector. Smoothing raises the common and total excess in all twelve comparisons of kernel, source and duration. At rise 2 it also increases the massive excess. At 32 and 128 the massive part decreases. The integrated excess for the original actuator agrees with the retarded work balance within $7.24\times10^{-15}$ in the source normalization. The apparatus itself still has an unspecified energy supply.

## What failed numerically?

The [first comparison](smooth.json) retained a discrepancy up to $1.885\times10^{-5}$ between cutoffs 16 and 32. For the original fast switch the selected time-domain discrepancy at 32 reached $1.266\times10^{-6}$, over the $10^{-6}$ criterion. The [wider calculation](tail.py) kept the criterion and used 64, 128 and 256 at rise 2 and 64 at longer rises. A failed lookup during the first wider run is recorded [with its revision](runs.md).

For the second switch insert the $x^{-5}$ transform bound in the [sine integral](receiver.md). Integrating $k^{-8}$ above $K$ with $K\tau>4\pi$ gives the absolute tail per massive radial mode

$$
 \frac{512\pi^3}
 {7aT\tau^5 K^7[1-4\pi^2/(K\tau)^2][1-16\pi^2/(K\tau)^2]} .
$$

The earlier discrepancies fit inside the applicable weighted tail estimates plus $10^{-8}$ numerical allowance. At the final cutoffs the largest weighted tail estimate across both histories is below $1.28\times10^{-8}$. The change across the two highest cutoffs is below $4.90\times10^{-9}$ and the direct check at waits 0, 47, 64 and each selected extremum differs by less than $1.69\times10^{-9}$. No threshold classification changed from cutoff 32. The series are numerical results. The omitted-tail bound alone does not bound quadrature roundoff.

The next discriminating experiment should hold the source material and actuator energy fixed and produce the history by physical dynamics. Preserve the fastest switch, individual source states and equal-mass receiver. Compare the resolved internal clock with the diagonal approximation using the same incident field, then test the force and the work of the support. A good externally chosen history could otherwise be mistaken for a universal material law.
