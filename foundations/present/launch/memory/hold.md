# Can we keep a record without knowing when it will be read?

[Acquisition](law.md) · [First decisions](memory.json) · [Follow-up design](hold-plan.md) · [Interval results](hold.json)

## Withhold the surroundings

[Reversing the start](../link/cadence.md) defeated the earlier fixed calibration, even with the range supplied. Keep the two promised histories. At pitch 1/16 calibrate each age at integer distances 52 to 68 and signed amplitudes $-0.08,-0.04,0.04,0.08$. Round the recorded coordinates to $10^{-5}$. [Interpolate](decision.py) with the nearest four consecutive distances bracketing the interval where possible, then linearly in strength within each sign. Include endpoints, step 1/64 in distance and 0.005 in strength. Round again. Each age class has 18,450 entries. The old calibration control uses only $+0.08$ with the same comparison rule.

The primary challenge uses pitch 1/32, 32 new separations from 52.125 to 67.625 at half-unit spacing, both ages and $a=\pm0.05,\pm0.07$. The decoder sees only one local vector, rounded at the read. It chooses the nearer age class in Euclidean distance. Every tie loses. All counts in this table are out of 256.

| Record | Old amplitude only | Both signs and strengths |
|---|---:|---:|
| Unloaded, 17 intensities | 165 | 256 |
| Loaded, 17 intensities | 167 | 256 |
| Released oscillator coordinates | 147 | 256 |
| Same coordinates after waiting 3.7 | 128 | 164 |
| Magnitudes, immediate | 131 | 193 |
| Magnitudes, delayed | 133 | 200 |
| Magnitudes and cubic products, immediate | 137 | 253 |
| Magnitudes and cubic products, delayed | 138 | 255 |

The extra calibration matters even for the old passive detector. The loaded device retains an answer other instruments can read after the contact has ended. The raw comparison succeeds at immediate release, when the wait is known to be zero.

## What survives free motion?

Free motion takes $z_j=\nu_jq_j+ip_j$ to $z_j e^{-ijt/4}$. It preserves all eight magnitudes and each complex number

$$
\frac{z_jz_k\overline{z_{j+k}}}{\sum |z_m|^2},\qquad 1\le j\le k,\quad j+k\le 8.
$$

At the origin define the products as zero. The 16 complex products and eight magnitudes are calculated from the same 16 real coordinates. For the 256 examples the largest change before rounding at 3.7 was below $3.26\times10^{-19}$ in model units. Rounding the raw coordinates before forming the products can still change a decision.

When every component is nonzero, equality of these invariants implies that two records differ only by a free wait. Their component ratios $u_j$ have modulus one. The products with indices $(1,j)$ give $u_{j+1}=u_1u_j$, so $u_j=u_1^j$. A common angle realizes this ratio. Zeros matter. With only modes 2 and 3 present, $(1,1)$ and $(-1,1)$ have the same invariants. No unit complex number has both square $-1$ and cube $1$.

Even a complete set of invariants can give poor nearest-neighbour distances. We retained the first misses and then [registered a different metric](hold-push.json). With $B$ one age class, use

$$
d_B(x)=\min_{b\in B,\alpha}\left(\sum_{j=1}^8|x_j-b_j e^{ij\alpha}|^2\right)^{1/2}.
$$

It is invariant under every common free evolution and is 1-Lipschitz in $x$ by the triangle inequality. The required distance difference can shrink by at most twice the perturbation radius. Rounding 16 real components gives radius 2 in detector units. Representing the saved decimal query to the nearest hundredth adds at most 0.02. Hence a strictly positive advantage over **4.04** for the right class certifies a correct decision at every possible delay. With four modes we use 2.86, rounded up. This is a sufficient criterion. An unresolved interval need not conceal an error.

## How to check every angle

[Integer implementation](orbit.py) · [Tests](test_hold.py)

All coordinates are now integers in hundredths of detector units. For one template let $P$ denote the squared distance at angle $\alpha$, $S=\sum_j(|x_j|^2+|b_j|^2)$ and $C=\sum_j j^2(|x_j|^2+|b_j|^2)$. The cross term gives $|P''|\le C$ by $2ab\le a^2+b^2$.

1. Cover each quadrant by the exact rational rotations $i^r(N+ik)/(N-ik)$ for $0\le k\le N$. Their angle spacing is at most $2/N$. Start at $N=8$ and bisect to 4,096. Round each power's real and imaginary parts independently at scale $Q=10^7$ using integers.
2. The scaled endpoint numerator differs from $QP$ by at most $S$. Indeed the two component errors contribute at most $|\operatorname{Re}(\bar x_j b_j)|+|\operatorname{Im}(\bar x_j b_j)|\le 2|x_j||b_j|$ per mode. Subtract $S$ before division and round down for the lower bound. Add $S$ and round up for an upper bound.
3. Linear interpolation of a twice differentiable function has error at most $C(\Delta\alpha)^2/8$. Thus the lower of the two lower endpoints minus $\lceil C/(2N^2)\rceil$ bounds the full arc from below. Discard only intervals whose lower bound exceeds an attained upper bound. Minimize over every surviving arc and template. An upper bound comes from sampled endpoints.
4. For a wrong-class lower square $L$, right-class upper square $U$ and required integer allowance $m$, check $a=L-U-m^2>0$ and $a^2>4Um^2$ in unbounded integers. This proves $\sqrt L-\sqrt U>m$. The tables use rounded decimal margins for display only.

The rational grid uses Python integers. The vectorized sums use signed 64-bit integers. Input magnitudes are guarded at 200,000 per component before squaring and $S\le 8\times10^{10}$ before the scaled dot products. Even the absolute upper bound $3QS+S$ fits. We certify distances to the **stored, rounded calibration**. We make no claim of an interval enclosure for the PDE.

## What failed?

| Trial | Certified correct | Unresolved | Wrong |
|---|---:|---:|---:|
| Eight modes, any common wait | **256** | 0 | 0 |
| First four modes read, any common wait | 252 | 4 | 0 |
| Common rate multiplied by 1.001, wait 4,096 | 256 | 0 | 0 |
| Each rate multiplied by $1+0.001j/8$, wait 4,096 | 78 | 0 | **178** |

The last two rows bound the search on particular rounded inputs produced by floating-point propagation. The first two range over all waits. The weakest eight-mode lower margin was about **4.275** at $L=57.625$, $a=-0.05$, older source. All 24 selected comparisons at pitch 1/32 and again at 1/64 met the eight-mode condition. The four-mode condition left one unresolved on each mesh. All eight oscillators were still present during acquisition. Each of six fully replaced pairs produced the same answer for both nominal histories.

A freely changing common rate moves the record along a single orbit even if the rate varies with time. Independent changes can take it off that orbit. This motivated [matched local references](pairs.md).
