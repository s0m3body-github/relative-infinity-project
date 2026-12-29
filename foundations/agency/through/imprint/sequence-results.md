# A travelling meter beats a simultaneous one

[Registered comparison](sequence.md) · [Circuit](serial.py) · [All results](imprintserial.json) · [Parallel proof](bounds.md)

Use an odd number $n=2m-1$ of sites and allow error $b=m-1$. The meter reports b or $b+1$. Every intermediate count accepts either value. The all-I and all-X histories require opposite answers. This deliberately weak resolution isolates the cost of telling **just two extremes** apart. Neither device touches a reference. Both must restore every basis word exactly and each slot is called once.

With simultaneous calls the best joint return on independent coherent rotations is exactly **one half**. Every complementary pair of complete meter records is orthogonal by the XOR identity. Inspecting one fixed site and reporting according to its bit attains this ceiling.

## The instrument

One two-level meter starts in $|0\rangle$. At site j define $u_j=(\cos\theta_j,\sin\theta_j)$ and $H_j=2|u_j\rangle\langle u_j|-I$. On both sides of the slot, apply $H_j$ to the meter controlled by the signal being 1. Equivalently, apply Z to the signal controlled by the meter's negative eigenspace. These are unitary interactions without access to the slot label. The identity gives two cancelling contacts. A flip gives exactly one reflection on the meter for either signal value. Thus the intended signal, including any external entanglement, is preserved on every basis operation.

A reversal maps the real meter angle $\alpha\mapsto2\theta_j-\alpha$. Program
$$
\theta_j=\lceil j/2\rceil\frac{\pi}{4m},\qquad \theta_0=0.
$$
All I leaves angle zero. All X ends at $\pi/2$ because the final angle is twice the sum of the odd increments $\theta_j-\theta_{j-1}$. A single measurement in the initial basis suffices.

On the coherent trial the average over the two basis responses at site j acts on the meter by $(I+H_j)/2=|u_j\rangle\langle u_j|$. The joint return is therefore
$$
J=\prod_{j=1}^n\cos^2(\theta_j-\theta_{j-1})
 =\cos^{2m}(\pi/(4m)).
$$
This is optimal among such real planar reflections. Choose every increment modulo $\pi$ in $[-\pi/2,\pi/2]$. The odd increments must sum to $\pi/4$ modulo $\pi/2$ to separate the endpoints. Concavity of $\log\cos$ bounds their product by the equal smallest-magnitude allocation. Even increments can be zero. A zero factor trivially satisfies the bound.

The meter uses $2n$ contacts, n causally ordered sites, a phase reference, m programmed angles, one final read and a blank or reset. With fixed site separation a and carrier speed at most v, transit alone takes at least $(n-1)a/v$. The simultaneous bound allowed arbitrary joint processing before and after the slots. The new resource is the opportunity to use an earlier result coherently at a later contact. A one-qubit dynamic memory says nothing about the size or precision of this installed apparatus.

## A bound for more general fixed-order circuits

Assume exact basis transparency, independent initial ancillas, a fixed order of one call per site, arbitrary isometries between calls and no access to the isolated references. Include any environments and dilate the intervening operations to unitaries. Take histories whose suffix after j consists of identities. At the output, conjugating the jth X by the common remaining circuit gives a reflection swapping the two prefix executions with and without that X.

As in the [isolated-reference argument](bounds.md), basis transparency on Bell pairs fixes the action on any input vector. For any signal vector $\psi$ the reflection consequently maps $\psi\otimes m_s$ to $X_j\psi\otimes m_{s+e_j}$ and conversely, where s is a prefix with site j and later positions zero. Taking the signal in a fixed +1 eigenstate of $X_j$ shows that swapping those meter vectors defines an isometric involution on their span, including all prefixes. Extend by identity to a meter reflection $R_j$. Thus for the complete words the meter evolves by ordered optional reflections, possibly in high dimension. This reduction uses a different all-identity suffix for each j. It supplies no XOR identity between arbitrary prefix histories.

Let $Q_j=(I+R_j)/2$. The coherent return is the squared norm of $Q_n\cdots Q_1 x_0$ where $x_0=m_0$. Normalize the intermediate projected vectors to $x_j$ and write $d_j=\arccos\|Q_j x_{j-1}\|$. A vanishing product already satisfies the bound. Otherwise $d_j$ is the angle between consecutive rays. Both identity and $R_j$ fix $x_j$. In the ray distance $\arccos|\langle v,w\rangle|$, either extreme history stays within $\sum_{i\le j}d_i$ of $x_j$ by induction and the triangle inequality. The extreme records must end orthogonal. Hence $\sum_j d_j\ge\pi/4$ and
$$
\cos^{2m}(\pi/(4m))\ \le\ J_{\rm best}\ \le\ \cos^{2n}(\pi/(4n)).
$$
The bounds fix the order of the ideal loss at $1/n$. The best constant outside the real planar family remains open.

## What breaks

| n | Ideal J | General upper | J at 0.99 retention | All-X error at 0.99 |
|---:|---:|---:|---:|---:|
| 3 | 0.728553 | 0.812199 | 0.723722 | 0.005000 |
| 9 | 0.883485 | 0.933676 | 0.864065 | 0.012406 |
| 127 | 0.990408 | 0.995155 | 0.720572 | 0.137248 |
| 1,023 | 0.998796 | 0.999397 | 0.077034 | 0.455611 |

The noise channel multiplies the meter's off-diagonal entries in the initial basis by the retention factor after each site. A nonzero all-X error already fails the strict task. The negative ideal error of order $10^{-16}$ in a floating trace represents roundoff. No clipping is used to turn a failed control into a pass.

Reversing the angles at 1,023 sites retains perfect endpoint separation in exact arithmetic yet reduces J to 0.499399. At nine sites, 18,000 of 22,680 distinct orderings lose endpoint separation. An angular error t common to all contacts gives all-X error $\sin^2(2t)$. Alternating its sign gives $\sin^2(2nt)$. At 1,023 sites and $t=0.1^\circ$ the errors are 0.000012 and 0.173290. Keeping a large J alone cannot verify the count. The direct computation expanded 174,762 word histories through 17 sites and propagated full coherent amplitudes through seven. Larger arrays use the projection and density-matrix recurrences.

**Limit.** This does not resolve sequential counting with tolerance $n/8$. The construction only distinguishes the endpoints. A fair next test must keep the same tighter tolerance, allow all weight placements and charge inter-site memory and time.
