# One bit, three uses, or a weak reflection

[Summary](README.md) · [Bound](bound.md) · [Physical conditions](energy.md) · [Published observations](optics.md)

## Two ways of making the spare work

Use the [eight original operations](../switch.py) in the order $I,-iY,X,Z$ followed by $H$ times each. The harmless phase on $Y$ gives real matrices. An independent probe can be half of a Bell pair. Keep the actual residual spin separately. If a physical report tells the receiver which half of the list was chosen, measure the probe and its partner in the corresponding Bell basis. Within each half the four output vectors are orthogonal. Apply the operation identified by that measurement to the retained spin and make the requested measurement. The receiver has needed only **one** bit in addition to the probe.

There are [128 binary partitions](labels.json) after identifying complements. Exactly two work for perfect one-use identification. Group by exchange, or group by the sign of the determinant of these real representatives. To see necessity, if two gates have nonzero Hilbert–Schmidt overlap, their relative real matrix is a rotation with nonzero scalar part. Its expectation in any probe state has this nonzero real part, even with an auxiliary system. The two outputs cannot be perfectly distinguished. Orthogonal subsets suffice by the Bell measurement. This classification concerns identifying the operation, a stronger request than imitating a few mean scores.

When the exchange can be guessed only with average probability $(1+D)/2$, pick a Bell basis using the guess. A wrong guess assigns the other axis, with equally likely signs on that axis. In the [specified decoder](carriers.py) the averaged signed contrast is $(1+D)/2$. The [joint reports](labels.py) illustrate why checking them separately fails. A shared private fair bit $r$ drives reports $w_1\oplus r$ and $w_2\oplus r$. Each alone has zero distance between the net choices. Their parity reveals the full exchange, even when the receiver never learns $r$.

## Repeating the same gate

Up to phase the real operations have form $R(j\pi/4)Z^b$ for a planar rotation $R$, $0\le j<4$, $b=0,1$. Use $n$ labelled probes and a retained tag. Prepare the normalized equal sum over $k=0,\ldots,n$ of

$$
|-Y\rangle^{\otimes k}|+Y\rangle^{\otimes(n-k)}|k\rangle .
$$

Here $\pm Y$ label the two eigenstates. The reflection flips every eigenstate, giving orthogonal strings at fixed tag for the two values of $b$. The rotation gives the $k$ terms phases with frequencies $\pm(n-2k)$ at angle $j\pi/4$. For $1\le n\le3$ summing the four output projectors for each $b$ cancels all off-diagonal entries in the tagged basis. The sum is $4/(n+1)$ times the identity on the occupied subspace. Rescale the projectors to a measurement.

For any fixed $n$ calls, purify all intermediate operations and records. For fixed $b$, every amplitude is a sum of products of $n$ matrix entries with gate-independent coefficients. Its angle dependence therefore has at most $n+1$ frequencies. The eight possible pure outputs span at most $2(n+1)$ dimensions. For a uniform ensemble, success is bounded by the sum of measurement traces on the span divided by eight. This gives a matching upper bound even with intermediate processing. The argument assumes exactly $n$ uses, with no superposition of using and skipping the operation.

| Identical calls | Uniform identification success | Signed contrast of that decoder |
|---:|---:|---:|
| 1 | 1/2 | 1/2 |
| 2 | 3/4 | 2/3 |
| 3 | 1 | 1 |

A sine amplitude profile on two probes improves the contrast to 0.707107 and reduces identification success to 0.728553. We have no optimality claim about the contrast. [Direct comparison](carriers.json) covers all 64 entries for each operation at 204 instrument strengths. The largest absolute probability differences for the exchange bit and for three identical uses were $1.67\times10^{-16}$ and $1.28\times10^{-15}$. Each simulation reads a physical probe. The scorer alone checks the intended operation. This calculation uses the keep preparation. Once the operation is identified the receiver could apply it to any other local input as well.

## How the parity enters

Now send **one** useful qubit through $n$ fresh uniform switches, with no intermediate external access to that qubit. The net exchange is the parity of the individual exchange bits. The two signed directions remain independently uniform at fixed parity. First give each stage a separate optical return prepared independently conditional on its exchange $w_i$,

$$
|\ell_{w_i}\rangle=\sqrt{1-p}|0\rangle+(-1)^{w_i}\sqrt p|1\rangle .
$$

For opposite coherent displacements of mean occupation $\mu$ and an ideal phase reference, the even and odd photon sectors give this expression exactly with $p=(1-e^{-2\mu})/2$. Here 0 and 1 denote entire normalized sectors. The [photon expansion](field.py) keeps terms through 64 as a check. On the tested $0\le\mu\le5$ grid its largest omitted probability bound was $2.40\times10^{-48}$ by the geometric ratio starting at the first omitted term. Floating-point error was larger.

Conditioning the product on parity $w$ cancels the entry between any two binary strings unless they coincide or are complements. For a string of weight $j$ starting with zero, put $a=p^j(1-p)^{n-j}$ and $b=p^{n-j}(1-p)^j$. The unnormalized block and its multiplicity are

$$
\begin{pmatrix}a&(-1)^w\sqrt{ab}\\(-1)^w\sqrt{ab}&b\end{pmatrix},
\qquad {n-1\choose j}.
$$

Include multiplicities in all sums. The trace distance $D$ and one valid [score penalty](bound.md) $P$ are

$$
D=\sum 2\sqrt{ab}=(2\sqrt{p(1-p)})^n,\qquad P=\sum \frac{4ab}{a+b}.
$$

Zero-mass blocks are dropped. With weights $a+b$ these are the first and second moments of $2\sqrt{ab}/(a+b)$, so $D^2\le P\le D$. The two singular values in a block give

$$
\|u\sigma_0+i v\sigma_1\|_1
=\sum\sqrt{(u^2+v^2)(a+b)^2+8uvab}
\le\sqrt{u^2+v^2+2uvP}.
$$

The last step is concavity. Using $D^2$ for multiple stages can underestimate the effect. Compare independent classical tags which reveal each bit with probability $f$ and otherwise give a blank. Only a complete set determines parity. A fraction $f^n$ of the mass is perfectly readable, with the rest identical. This gives $P=D=f^n$ by the same averaging argument. A coherent pulse and a tag can have the same $D$ and different bounds.

## What changes with an unknown phase?

If each phase is independently uniform with no reference, each mode is a Poisson mixture and all exchange information is gone. For **one shared unknown phase**, a global rotation by $\pi$ flips all $n$ pulse signs. For odd $n$ this exchanges the two parities. The states are then identical provided nothing else carries that phase. For even $n$ the rotation preserves parity.

Two returns furnish the clearest check. An equal beam splitter sends all light into one of two ports according to the relative sign. A detected photon identifies the parity. Vacuum is common. The ideal distance is $1-e^{-2\mu}$, positive even when neither marginal carries a readable sign. The [single-pulse reference problem](https://arxiv.org/abs/quant-ph/0207142) gives the same geometry when signal and reference have equal intensities.

For a finite reference of mean $\nu$ on the same phase, integrate over that phase. This leaves orthogonal total photon numbers $N$. Within a sector, amplitudes for each pattern of signal parities form a single vector. Let $a_{N,j}$ be its squared norm for a particular pattern with $j$ odd signals. From $a_{0,0}=e^{-n\mu-\nu}$, zero elsewhere at $N=0$, add the last photon by

$$
N a_{N,j}=\nu a_{N-1,j}+
\mu [j a_{N-1,j-1}+(n-j)a_{N-1,j+1}].
$$

Apply the paired formula within each $N$ with $a=a_{N,j}$ and $b=a_{N,n-j}$. The [direct labelled expansion](phase.py) checks the first eight sectors. Through $N=144$ the largest geometric tail bound on the grid is below $1.6\times10^{-29}$. Each omitted term in $D$ or $P$ costs at most its probability. This is a truncation bound, separate from roundoff.

| Switches at $\mu=0.01$ | Unknown common phase | Same with $\nu=0.01$ | Ideal reference |
|---:|---:|---:|---:|
| 1 | 0 | 0.0198013 | 0.198017 |
| 2 | 0.0198013 | 0.0198451 | 0.0392106 |
| 3 | 0 | 0.0005865 | 0.0077643 |
| 4 | 0.0005865 | 0.0005879 | 0.0015375 |

Entries are trace distances. A retained phase reference changes which preparations are physically distinguishable. An observer restricted to independent intensity readings would miss this change.
