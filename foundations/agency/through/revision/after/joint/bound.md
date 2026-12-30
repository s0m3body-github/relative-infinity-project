# What the complete two-action record determines

[Overview](README.md) · [Earlier operator proof](../bounds.md) · [Experiments and costs](protocol.md) · [Reproduction](reproduce.md)

## A test on three correlations

Keep the [original timing](../protocol.md#one-launch). Fix the entire classical prior before the new independent choices. Within each component assume quantum mechanics, allow arbitrary dimension and earlier memory, and isolate the distant station until all three signs are committed. The initial local setting $x$, final setting $z$ and remote setting $y$ are independent fair bits. The delayed masked challenge implements this distribution when its fresh inputs are protected. Keep **one** distant result $W$ and two local results $R,S$. Put $U=RW(-1)^{xy}$ and $V=SW(-1)^{zy}$. Define

$$
a=\sqrt2\,E[U],\quad m=\sqrt2\,E[V\mid x=z],\quad o=\sqrt2\,E[V\mid x\ne z].
$$

The ordinary two CHSH scores are $2\sqrt2\,a$ and $\sqrt2(m+o)$. One conditional sample alone need not be an ordinary Bell test. No trial is discarded. Let $r=1/\sqrt2$, $C=\sqrt2-1$ and $H=\sqrt{1-C^2}$.

The [anticommuting operator calculation](../bounds.md#three-different-kinds-of-access) bounds $m\le1$ and $a^2+o^2\le1$. In brief, use the sum and difference of the distant reflections divided by two. They anticommute and their squares sum to one. Evaluate the committed first contribution on the opposite requests, where it has the same expectation. For each fixed first question the two signed terms then act on complementary distant operators. Squaring, applying Cauchy–Schwarz and averaging over both questions bounds $u a+k o$ by $\sqrt{u^2+k^2}$ for arbitrary real $u,k$. Apply the same argument to the matched term alone. This reasoning requires that the delayed choice cannot revise the first outcome.

For a Bell pair, unsharp measurement of strength $\eta$ along $Z$ or $X$ followed by a sharp one, and distant axes $(Z\pm X)/\sqrt2$, the three coordinates are $(\eta,1,f)$ with $f=\sqrt{1-\eta^2}$. Let $v$ scale all three uniformly. We ask at which visibility this ray leaves the convex mixture of conditional strategies with

* **first cap** $a\le r$, or
* **second cap** $m+o\le\sqrt2$.

Only $r<\eta<H$ gives two violations even ideally. The caps concern scores within a specified prior. A single trial cannot violate a Bell inequality.

## The boundary for two types

Seek a mixture of $P=(r,1,r)$ of weight $p$ and $Q=(u,\sqrt2-k,k)$ of weight $1-p$. Both lie on the $a,o$ circle. Equating the three means gives

$$
p=\frac{v(1+f)-\sqrt2}{1-r},\quad
u=\frac{v\eta-pr}{1-p},\quad
k=\frac{vf-pr}{1-p}.
$$

Solve $u^2+k^2=1$ above the threshold for both scores to exceed two. [The scan](circle.py) checks the contact and supporting conditions on each tested strength. Set $b=[1-r(u+k)]/(1-r)$. Then

$$
u\,a+b\,m+(k+b)o\le 1+b\sqrt2.
$$

On the second cap use the unit circle and the cap separately. On the first use $m\le1$ and maximize the circle term with $a\le r$. When $u\ge k+b\ge0$ the maximum is at $P$. The right side agrees at both contacts. The ideal point has a larger left side. Together with the construction below this certifies the boundary at each verified strength, without a uniqueness assumption about a numerical root.

At $\eta=0.821$ the [returned results](circle.json) give $v=0.9864578167$, $p=0.4624239247$, $u=0.8982891850$ and $k=0.4394047565$. A device that writes a classical record for just one request scores 1.265703 against this plane's 1.261254 ceiling. This failure occurs throughout the active scan. It motivates a separate bound.

## How to duplicate every probability

Write $h=E[RS\mid x=z]$. The target conditional probability of each sign triple is

$$
\frac{1+r a RW(-1)^{xy}+r d SW(-1)^{zy}+
{\bf1}_{x=z}h RS}{8},\qquad
d=\begin{cases}m&x=z\\o&x\ne z.\end{cases}
$$

The [direct devices](cells.py) have $h=\eta$ for a noisy distant sign, $h=v\eta$ for uniform background, and $h=v^2\eta$ for independent reporting errors of sign reliability $v$ on each local action. The distant sign model is also the table of a depolarized Bell source with these measurements.

Give each rival a Bell pair and an unsharp first measurement of strength $a_i$ with Kraus matrix $\sqrt{(I+R a_i D_x)/2}$, where $D_0=Z,D_1=X$. Use $h_P=r$ and $h_Q=(h-pr)/(1-p)$. For opposite settings use the sharp result $K$ on $D_z$. For matches use the same physical measurement, then deliver $S=K$ with probability

$$
\frac12\left(1+\frac{m_i+RK h_i}{1+RK a_i}\right).
$$

This rule uses only local signals and the device type. Its two feasibility tests are $|m_i\pm h_i|\le1\pm a_i$. Averaging over $K$ gives the displayed probability law on each component, so mixing gives the full target. All 204 tested strengths passed for each noise law. [Operator replay](cells.json) checks 64 probabilities per table, with a largest difference of $2.23\times10^{-16}$ or less. Below the boundary apply extra distant sign noise, uniform background or independent sign noise in the corresponding model. These operations only shrink the two positive scores. No assertion about all possible forms of loss follows.

## Adding the one-request writer

Use $L=a+b m+c o$ with $0<c<1$ and $0\le c-b\le C/H$. The first cap gives $r(1+c)+b$. The second gives $H+b+cC$. To see this maximize $\sqrt{1-o^2}+co+b\min(1,\sqrt2-o)$. For our $c>C/H$ it increases up to $C$ and decreases thereafter. Equalize these two ceilings by setting $c=(H-r)/(r-C)$.

When the entire continuation after one first setting is classical, the [sharp asymmetric bound](../bounds.md#a-switch-controlled-by-the-first-request) becomes

$$
r\max_{0\le t\le1}\left[
\sqrt{(1+b)^2t+c^2(1-t)}
+b\sqrt{1-t}+\sqrt{1-t+c^2t}\right].
$$

The classical instrument can precompute both second signs. The other setting keeps the spin. The choice of which setting to restrict may depend on the preparation. [Equalizing all three](plane.py) gives $b=0.3022917318$, $c=0.6933343857$ and $t=0.6007263361$. The [rounded protocol](protocol.md) uses a separate rational upper bound.

For an explicit contact, take distant axes $\sqrt t Z\pm\sqrt{1-t}X$. After the first setting zero measure once along the normalized combination $((1+b)\sqrt t,c\sqrt{1-t})$ and repeat. After setting one use the weak instrument of strength $\sqrt{1-t}/\sqrt{1-t+c^2t}$. This gives the third point $(0.843106,0.949547,0.532952)$. Mix it with $P$ and $(H,1,C)$. At strength 0.821 their weights in the order $P,(H,1,C)$, writer are 0.407052, 0.338841 and 0.254108. [All 204 contacts](plane.json) have nonnegative weights. This gives a boundary for **these three means**. At that strength this construction misses the matched sign correlation of the distant-noise table by −0.000925. The exact full-table boundary with the extra writer remains open.
