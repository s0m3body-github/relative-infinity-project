# Can we build the moving ion from two constituents?

**Relative Infinity™ · 25 December 2026** · [Point-ion comparison](README.md) · [Frozen test](bound-protocol.md) · [Refinement plan](resolution-protocol.md)

**A simple attractive contact fails even in the low-speed limit.** Its bound pair has the requested rest energy, but too much inertia. The obstruction holds for both spatial laws that passed the earlier clock screens. We then let a coincident pair hop together, fixing the added strength from the missing curvature alone. That repair imposes the intended inertia at rest. It fails to recover the full moving energy or a common clock in this example. The extra motion also carries electric current.

## One pair, two clock responses

Take masses 0.2 and 0.8, rest binding 0.02 and total momentum 1. Use the improved derivative at pitch 1/16. The two clock columns are the normalized responses to changing the masses of the two constituents separately. They refer to the **same moving state** in each row. This is a linear probe of a possible internal splitting. Neither column is a lifetime measured in a laboratory.

| Interaction | Energy | Group speed | Charged clock | Neutral clock | Point clock at that speed |
|---|---:|---:|---:|---:|---:|
| On-site attraction | 1.371191 | 0.662940 | 0.691867 | 0.734697 | 0.748673 |
| With joint hopping | 1.409451 | 0.734513 | 0.738939 | 0.716763 | 0.678595 |

Both interactions have rest energy 0.98. Hopping reverses which clock runs faster. At fixed momentum the energy error changes from −0.028952 to +0.009308. The contact-only rest curvature is 0.952678 against the target $1/0.98$. For the transition from momentum 0 to 1 after the repair, omitting the hopping current leaves a signed continuity residual of −0.023879. Including that current reduces the residual below $10^{-16}$. These results are in row *pair-0-1-4-1* of the [first packet](emitter-bound.json).

The important constraint for a successor is to derive how binding energy moves, how it responds when a constituent changes internally and how it couples to charge. Correct rest energies alone leave all three questions open. This test replaces the ion with a deliberately simple one-dimensional model. It does not exclude other ways to bind matter or contradict the measured lithium or bismuth data.

## Why rest calibration alone fails

Set $m_1+m_2=1$ and fix the binding $B>0$. Use the [same positive bands](derivation.md) in one dimension. The first particle carries unit charge. The other is neutral. Relative momentum $k$ has normalized measure $h\,dk/(2\pi)$ on one zone. At total translation momentum $P$ use

$$
D_P(k)=E_1(P-k)+E_2(k),\qquad
\mathcal H_P=D_P-g(P)|1\rangle\langle1|.
$$

The constant vector represents the particles at the same site. The bound solution below the continuum obeys

$$
w=(D_P-E)^{-1},\qquad \langle w\rangle=1/g(P),\qquad
\psi=w/\sqrt{\langle w^2\rangle}.
$$

Brackets are zone averages. Fix $g(0)$ only from $E(0)=M=1-B$. Hold the interaction fixed as the charged or neutral mass varies infinitesimally. The clock response is $\partial_{m_i}E=\langle\psi^2 m_i/E_i\rangle$. Divide by that constituent's rest response. This is a linear frequency probe for a weak internal mass splitting. It assumes such a splitting and does not model a radiative transition or a detector.

For constant $g$, differentiate the secular equation twice at rest. The first derivative vanishes by parity. With $P$ carried by the charged constituent,

$$
E''(0)=\langle\psi^2(E_1''-2w v_1^2)\rangle.
$$

In the continuous zone we may translate the integration variable periodically and instead split the incoming momentum as $p_1=m_1P-k$, $p_2=m_2P+k$. Thus the same curvature has the alternative expression

$$
E''(0)=\langle\psi^2(m_1^2 E_1''+m_2^2 E_2''-2w(m_1v_1+m_2v_2)^2)\rangle.
$$

Each single-body second derivative is $(C_i^2+K_iK_i''-v_i^2)/E_i\le1/m_i$ for the two concave symbols. The last term in the average is nonpositive. This proves

$$
E''(0)\le1<1/(1-B)=E_{\rm point}''(0).
$$

Rest binding lowers the rest energy. In this example the associated decrease in inertial mass is missing, even before testing the clock. The bound survives arbitrary refinement at fixed binding. It depends on additive positive kinetic energies and an instantaneous momentum-independent contact. Other laws for binding can transport momentum.

## Moving the contact also moves charge

As a controlled extra hypothesis allow a coincident pair to hop together. Define $Z=|\langle\psi_0\rangle|^2$, $a=E''_{\rm constant}(0)$ and

$$
g(P)=g(0)-L[1-\cos(hP)],\qquad L=\frac{1/M-a}{h^2 Z}.
$$

The change in curvature is $Lh^2 Z$ by first-order perturbation theory in $P^2$. This forces the desired rest curvature. It is a calibration, with no free moving observation used. Freeze both constants even when perturbing the masses. A clock obtained by changing the law along with the mass would answer a different question. The velocity acquires a contribution $-g'(P)|\langle\psi_P\rangle|^2$.

Let $F=\langle\psi_{P+q}\psi_P\rangle$. Subtract the initial and final eigenvalue equations after multiplication by the other wave function. With the spectator momentum held fixed,

$$
\begin{aligned}
K(q)J_1 &= \langle\psi_{P+q}\psi_P[E_1(P+q-k)-E_1(P-k)]\rangle,\\
K(q)J_{\rm pair} &=[g(P)-g(P+q)]\langle\psi_{P+q}\rangle\langle\psi_P\rangle,\\
(E(P+q)-E(P))F &= K(q)(J_1+J_{\rm pair}).
\end{aligned}
$$

The extra current follows from the same translation term used to repair inertia. The calculation checks the longitudinal identity on the bound states. It fixes no transverse vertex and supplies no independent measurement of the current. A positive square-root generator is spatially nonlocal, even when its squared symbol has finite range. A microscopic local completion with binding stress, transverse light and a gravitational source remains open.

## Numerical challenge and limits

We set $m_1=0.2,0.5,0.8$, $B=0.005,0.02$, $c=0,1/6$ and pitches from 1/4 to 1/64 by successive halving. For each of these 60 settings we recalibrated the same rest energy on each zone quadrature, then applied the unchanged coefficients at $P=0,0.35,1$. We changed neither the coefficients nor the other constituent's mass in the independent frequency probe. The pitch is in units of inverse total bare mass. It differs from the electron units used for the stored ions.

| Check on the accepted levels | Constant contact | With pair hopping |
|---|---:|---:|
| Bound moving states | 120/120 | 120/120 |
| Range of signed moving energy errors | −0.0289654 to −0.0010594 | +0.0000928 to +0.0117657 |
| Largest difference of normalized internal rates | 0.0428444 | 0.0274451 |
| Largest clock discrepancy at matched group speed | 0.0568635 | 0.0691649 |
| Largest curvature difference against extrapolated energies | $3.88\times10^{-10}$ | $3.92\times10^{-10}$ |
| Largest continuity residual with the full current | $1.19\times10^{-15}$ | $1.56\times10^{-15}$ |

In the hopping calculation, omitting the pair term gave absolute continuity residuals between 0.001096 and 0.023883 across all 180 transfers. The two expressions for the rest curvature agreed within $1.87\times10^{-14}$. Exchanging the masses and clock labels changed the compared observables by at most $2.36\times10^{-14}$. The finite-difference probe re-solved the secular equation with each mass perturbed by $\pm10^{-5}$. The 240 pairs of clock readings agreed with the fixed-interaction derivatives within $7.69\times10^{-11}$. These are internal consistency tests of the code. No independent replication is implied.

### Preserve the failed checks

The [initial run](emitter-bound.json) used 4,096, 16,384 and 65,536 midpoints. At fixed point count reducing the pitch increases the momentum increment. The direct and translated curvature formulas test this loss of resolution. They need agree only in the integral limit. The levels had 38, 14 and zero individual flags. The two successive comparisons still left 40 and 16 settings unresolved. For example, the light charged mass, weak binding, original difference and pitch 1/64 gave apparent curvatures −4.671, +0.956 and +0.987. The first two fitted hopping laws lost the moving bound state at momentum one. A missing state sets the comparison indicator to one. That indicator is not an energy error.

The [recovery](emitter-resolution.json) kept the 44 suitably resolved rows and added 131,072 and 262,144 points to each of the 16 remaining rows. For each of those rows the accepted comparison is the last pair of resolutions. The largest final change across all 60 settings was $1.11\times10^{-8}$ against a $10^{-7}$ screen. The energy curvature check extrapolates centred differences at 0.004 and 0.002 in the square of the step. The reported clock and energy separations are much larger than the changes on refinement. These mesh differences are empirical convergence checks.

An [issued test](test-bound-issued.txt) also required exact floating-point equality at rest and received 1.0000000000000002. Its traceback remains in the first packet. The [corrected test](test_bound.py) allows an absolute $10^{-14}$ at rest. The recovery verifies the issued source hash against the saved text for this one path. No physics or other decision tolerance changed.

## Provenance and reproduction

OpenAI Codex contributed the argument, interaction control, implementation and text for the Relative Infinity™ programme. The public [initial forecast](bound-protocol.md) was pushed at [22:52:21 UTC](bound-push.json) in [b7ed862](https://github.com/s0m3body-github/relative-infinity-project/commit/b7ed86223124b6c0eeeac4ac9cdc4fd500572ca2). After reviewing failures the [refinement forecast](resolution-protocol.md) was pushed at [22:54:40 UTC](resolution-push.json) in [80fa7ab](https://github.com/s0m3body-github/relative-infinity-project/commit/80fa7ab46a21fa432507fdb24faa52ffa0ff1dc3). Both dates are 25 December 2026. Job totals include the dependent review in Brain / D1 / D2 order.

| Study | Scheduler study ID | Research pin | Jobs | Reduction |
|---|---|---|---|---|
| [emitter-bound](bound.py) | `c0547759fbe44675aef7b4e2256f397a` | `4bf42e76ffbda0521d07347e9dae8b9a0d3d32b7` | 8 / 26 / 28 | `d7f02d99473c4e3e89e1e7d96560a578` |
| [emitter-resolution](resolution.py) | `1cf6bae73e6d4feebc3405ff92ca3374` | `eae7c5e5c43f4e6694864938f840e4a1c2d2018f` | 8 / 25 / 29 | `a8acf006a422440a81792b1de5092382` |

Use the [scheduler instructions](runs.md#reproduction) with these IDs to fetch the original reductions. The public implementation also supports a direct external check from the repository root with Python, NumPy and SciPy.

~~~sh
python3 -m unittest quantum.electron_current.radiation.moving.test_bound
python3 - <<'PY'
from quantum.electron_current.radiation.moving import bound, resolution
key = "pair-0-1-4-1"
row = bound.evaluate(key)["levels"][-1]
for law in bound.LAWS:
    print(law, row[law]["states"][-1], row[law]["probes"][1])
print(resolution.evaluate(key)["checks"])
PY
~~~

For the 16 refined cases take the final level from the resolution packet. For the other 44 use the original fine level. The resolution study deliberately reads the original evidence file. The two reductions must remain distinct.
