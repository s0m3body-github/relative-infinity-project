# How far can passive timing compensation go?

[Design](protocol.md) · [Earlier work form](../synthesis.md) · [Profile solver](track.py) · [Mechanical pointer](pointer.py)

The detector should distinguish two pasts without being told the speed of its carrier. There are two separate requirements. A change in the traversal time changes which part of the spring motion the carrier samples. A change in the incoming momentum can also bias the final meter even when nothing couples to it.

## Timing to any finite order

Write $u=s/\ell$, $Q_j=\nu_jq_j$, $\nu_j=j/4$, $x=(Q_1,p_1,\ldots,Q_8,p_8)$. Time and speed refer to the laboratory of the anchored receiver. At the nominal speed the empty transit takes $T=8\pi$. Let $\rho$ be the ratio of the actual empty duration to $T$. In free motion the $j$th row of $F_\rho(u)$ takes the combination

$$
Q_j\cos(2\pi j\rho u)+p_j\sin(2\pi j\rho u).
$$

For a fixed symmetric matrix profile $B$, both ends off, put $D=B'$. To first order in the strength multiplying the potential $-Q^TBQ/2$, the outgoing kinetic change is $x^TA(\rho)x/2$ with

$$
A(\rho)=\int_0^1 F_\rho^T D F_\rho\,du .
$$

As in the [original construction](../synthesis.md), each mode's diagonal two by two block has zero trace. For each entry $D_{jk}$ we must match only the positive frequencies $n=j+k$ and, for $j<k$, $n=k-j$. In addition to the earlier moments prescribe

$$
M_{n,p}=\int_0^1 D_{jk}(u)(2\pi i n u)^p e^{2\pi i n u}\,du=0,
\qquad 1\le p\le m .
$$

These are exactly the duration derivatives at $\rho=1$. The chain rule also gives cancellation through order $m$ in fractional speed error. This statement concerns the term linear in the coupling. It does not bound its higher powers.

**Finite-order construction.** Any modewise trace-free symmetric target can be matched with these extra conditions, with $D(0)=D'(0)=D(1)=D'(1)=0$. Use a real Fourier polynomial without a constant, of degree $N$ at least the largest target frequency and large enough that $2N-4>4m+1$. The integral from zero then gives a profile $B$ vanishing at both ends.

To prove full row rank, complexify the real sine and cosine equations. For one matrix entry let $S$ contain the relevant positive frequencies and their negatives. There are at most four. A row dependence would give

$$
\int_0^1 d(u) f(u)\,du + a d(0)+b d'(0)=0,\qquad
f(u)=\sum_{n\in S}P_n(u)e^{2\pi i n u}
$$

for every basis wave $d=e^{2\pi i k u}$ with $0<|k|\le N$. The polynomials have degree at most $m$. Away from $k=-n$, integration by parts on integer frequencies expresses the left side as a rational function of $k$ with polynomial part $a+2\pi i k b$ and poles of order at most $m$ at $-n$. Indeed the constant moment is zero there, and for powers $p\ge1$ the integral at nonzero integer $l$ obeys $I_p(l)=(1-p I_{p-1}(l))/(2\pi i l)$. Clearing denominators leaves degree at most $4m+1$. There are at least $2N-4$ distinct zeros. Thus the rational function vanishes identically. Its polynomial part forces $a=b=0$. At each pole, a highest nonconstant power $p$ contributes a nonzero pole of order $p$ which lower powers cannot cancel. Therefore every $P_n$ is constant. The remaining tests at $k=-n$ kill each constant separately. This proves independence, hence solvability. Symmetrize by assigning the same profile to $kj$.

The proof controls rank. A large solution can violate positivity, and scaling it down can erase the meter signal. The experiment fixes $N=24$ and takes the minimum weighted norm solution by singular value decomposition. It checks all symmetric basis entries after trace projection by a separate quadrature in the rotating coordinates. These checks use floating point. For a profile $Z$ we bound its peak Frobenius norm by the largest grid value plus $\sum_k\|Z'_k\|_F/(2M)$ on a periodic grid of $M$ points, using the derivative's real Fourier coefficients. This follows by taking the nearest grid point. A bound above the threshold calls for a sharper test. A negative quadratic direction at even one location rules out a globally positive stiffness.

**Exact constancy has a different answer.** For any fixed integrable $D$, the matrix $A(\rho)$ is entire in complex $\rho$ by termwise integration on the compact track. If constant on an open speed interval, it is constant everywhere. At $\rho=0$ the free rotations are frozen and $\int D=0$, so that constant must be zero. This rules out a nonzero exactly speed-independent first-order work matrix for such a returning track. It still allows a stable sign for individual signals, an approximate speed band, and other kinds of apparatus.

## Reading transverse momentum

In the two-arm experiment equal incoming energy cancels at the meter. With fixed masses and a fractional speed error $\delta$ on the second arm alone, the difference already contains $-E_0(2\delta+\delta^2)/2$ before the signal acts. Here $E_0$ is the total nominal reserve.

Give one carrier mass $M$ two mechanical coordinates, $u=s/\ell$ and $y=z/\ell$. It starts on axis moving forward. For $h(y)=\tanh(32y)/32$ use

$$
H=\tfrac12 x^T x + \frac{P_s^2+P_z^2}{2M} -\tfrac12 h(y) Q^T D(u) Q .
$$

The interaction vanishes off the track. Since $|h|\le1/32$, a sufficient positivity condition is $\sup\|D\|_F<32$. In contrast to the earlier potential, the spring stiffness now depends on the lateral displacement. Let $v_0=\ell/T$, $E_0=M v_0^2/2$, $w=v_0 P_s$, $r=v_0 P_z$ and take derivatives in units of $T$. Hamilton's equations give

$$
u'=w/(2E_0),\quad y'=r/(2E_0),\quad
w'=\tfrac12 h Q^T D' Q,\quad r'=\tfrac12 h' Q^T D Q .
$$

The spring equations in laboratory time are $\dot Q_j=\nu_j p_j$ and $\dot p_j=-\nu_j[Q_j-h(DQ)_j]$. The code follows both forces and these springs. An independent time integration checks the change of independent variable to $u$.

Multiply $D$ by a parameter $g$. With zero lateral input and actual forward speed $v$, the free crossing has $y=0$, $h(0)=0$, $h'(0)=1$. Thus
$$
r_{\rm out}=g\,\frac{v_0}{v}\frac{x^TA(v_0/v)x}{2}+O(g^3).
$$

Simultaneously reversing $g,y,r$ preserves the equations and the longitudinal trajectory. For centred input this makes the kick odd in $g$ on a smooth transmitting branch. The speed factor is positive. It affects rounding and it prevents exact amplitude compensation by this construction. The meter receives only $r_{\rm out}$ at a fixed scale. No velocity correction is applied. A tilt $\alpha$ contributes $2E_0(v_{\rm total}/v_0)\sin\alpha$ to the incoming reading, even in an empty apparatus. The old incident-energy requirement has a directional counterpart. All of these mechanical coordinates are internal to a classical model. They specify no relativistic signal velocity.
