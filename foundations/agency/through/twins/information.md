# How much information did the returning bit preserve?

[Experiment](records.md) · [Early calculation](forecast.md) · [Later challenge](frontier.md) · [Tests of the bounds](twinfront.json)

Measure bits at two stations with uniform independent settings $X,Y$. For any specified pair of bits use the signs $(-1)^{\rm bit}$, correlators $E_{xy}$ and $S=E_{00}+E_{01}+E_{10}-E_{11}$. Orient the score in advance. Let $L$ be a **classical** prior, including any previous trial history under consideration. The settings must be independent of it. All information below is Shannon information in bits. Each no-signalling or quantum premise applies at fixed $L$. Equal observed marginals alone are insufficient.

## A common input bound

Write $a_x,b_y$ for the conditional means of the signs and $g_x=1-|a_x|$ for twice the smaller marginal probability on the first side. For no signalling, $E_{xy}\le1-|a_x-b_y|$ and $-E_{xy}\le1-|a_x+b_y|$. Summing first at each fixed $y$ gives
$$
S\le4-|a_0-a_1|-|a_0+a_1|=4-2\max_x|a_x|.
$$
Thus for **each** setting, after averaging over $L$, $E g_x\ge v=\max(0,(S-2)/2)$, where now $S$ denotes the averaged score.

For a quantum pair use $v_Q=1-\sqrt{2-S^2/4}$ above two and zero below. This is the familiar [CHSH marginal constraint](https://arxiv.org/abs/0911.3427). Here is a derivation. Dilate binary measurements to projective ones. On each two-dimensional block for the first two reflections write $A_{0,1}=\cos\theta\,U\pm\sin\theta\,V$ with anticommuting unit reflections. One-dimensional blocks give a local score. In each nontrivial block
$$
S^2/4\le\langle UB_0\rangle^2+\langle VB_1\rangle^2,\qquad
a_x^2\le\langle U\rangle^2+\langle V\rangle^2.
$$
Pair each product with the opposite local reflection. Each pair anticommutes and its squared means sum to at most one by squaring any unit linear combination. Hence $S^2/4+a_x^2\le2$. The disk is convex across blocks, and averaging the resulting convex lower bound on $g_x$ gives the claim. See also [Toner and Verstraete](https://arxiv.org/abs/quant-ph/0611001).

## When the original readout is recorded

Score the original pair $A,B$. Compare $A$ with its actual local return $R$, counting defaults among the errors $e=P(A\ne R)$. For either applicable input bound $v$,
$$
H(R\mid X,L)\ge [v-2e]_+,\qquad
I(A;R\mid X,L)\ge v[1-h_2(\min(e/v,1/2))].
$$
Set the right side to zero at $v=0$. These measure variation and association. An unobserved duplicate wire can preserve both.

At fixed $x,L$, twice the smaller marginal changes by at most twice the mismatch probability, and binary entropy dominates twice the smaller marginal. This proves the first inequality. For the second, decompose the binary input into a fair part of weight $g_x$ and a fixed residue. Keep the same conditional channel from $A$ to $R$ in both parts. Mutual information is concave in the input law. On the fair part binary Fano gives at least one minus the binary entropy of its error if that error is at most half. Charging all the mistakes to that part gives the displayed formula locally. The perspective $g[1-h_2(\min(e/g,1/2))]$ is convex and increasing in $g$ at fixed error. Average and substitute the input bound.

Both floors are separately sharp under conditional no signalling for $0\le e\le v/2$. Label a deterministic score-two component of mass $1-v$ and a fair parity box $A\oplus B=XY$ of mass $v$. For the entropy floor split off a labelled mass $2e$ of the box and fix its output on return. For the information floor flip a fraction $e/v$ independently on the box. Larger allowed error budgets permit zero. [Channel tests and constructions](twincore.json) include 306,009 channel choices and 1,089 endpoint examples.

## When only the final visits are compared

Now score $R,W$, the two actual first visits. Require the **hybrid** pair $A,W$ to satisfy the stated input physics. Also require the factorization
$$
P(a,r,w\mid x,y,L)=P(a,w\mid x,y,L)K_{x,L}(r\mid a).
$$
A fresh mask shared between the wires can break this premise while preserving every observable score. See [the counterexample](records.md).

At a nominated $x,L$ let $d$ be the total variation distance between the two rows of $K$. Split this binary channel into a constant channel (possibly randomized) of weight $1-d$ and identity or inversion of weight $d$. Keep the other setting unchanged. A deterministic constant setting caps the score at two by the marginal argument. The transmitting part has score at most $s(g)$ for $g=g_x$, where $s(g)=2+2g$ or $2\sqrt{2-(1-g)^2}$ under the quantum premise. Concavity gives $S\le s(dg)$ locally and $E_L(dg)\ge v$ for either setting.

On a fair input the best orientation of $R$ has error $(1-d)/2$. Put $f(d)=1-h_2((1-d)/2)$. The fair-part argument gives $I\ge g f(d)\ge f(gd)$ by convexity and $f(0)=0$. Thus $I(A;R\mid X=x,L)\ge f(v)$ for each setting. A parity box transmitted perfectly on the other setting and with symmetric error $(1-v)/2$ on the nominated setting attains the no-signalling floor there. At $S=2\sqrt2$ the stronger conditional quantum premise forces one bit per setting.

## Sharp average across both settings under no signalling

The one-setting extremizer spends extra information on the other setting. The exact minimum of $I(A;R\mid X,L)$ when both count equally is the lower convex envelope of the origin and
$$
G(v)=1-h_2((1-v)/4),\qquad 0\le v\le1.
$$
This result permits arbitrary classical labels and no-signalling boxes. Its extremizers need not be quantum realizable.

To see this, refine the hybrid table at each prior into [binary no-signalling vertices](https://arxiv.org/abs/quant-ph/0404097). A deterministic marginal gives a local table by coupling the two remote readouts conditional on the remaining local readout. Otherwise every setting pair has at least two positive entries. A vertex of the eight-dimensional affine space needs at least eight zeros in the sixteen entries. Each block must therefore have just two positive entries and perfect parity. Even parity around the four blocks gives a local mixture. Odd parity forces all marginals fair. This leaves deterministic tables and the eight parity boxes.

Keep each channel unchanged under refinement. Concavity in the input means the refined average information can only decrease. Deterministic components cost zero and score at most two. A parity box has zero remote mean, so the two channel contrasts $d_0,d_1$ cap its score at $2(d_0+d_1)$. Its cost is at least $f((d_0+d_1)/2)$ by convexity, hence at least $G(v)$ for a score above two. Taking mixtures proves the envelope bound, including components below two. Conversely the aligned box with equal independent local flip probability $(1-v)/4$ on the returning A arm attains the curve. A labelled local component of score two attains the origin.

The tangent through the origin solves $G'(v_*)=G(v_*)/v_*$. Equivalently $16p_*(1-p_*)^3=1$ for $0<p_*<1/4$, with $v_*=1-4p_*$. Below $v_*=0.67857351$ the bound is $0.87914642\,v$ to the shown precision. Above it use $G$ directly. At the quantum maximum the no-signalling floor is **0.36415437 bits**. The different quantum and shared-mask answers arise from different premises.

## What breaks the inference?

Project a possibly correlated return onto a local channel by retaining the hybrid pair and using the actual conditional law of $R$ given $A,X,L$ averaged over the remote setting. This preserves $I(A;R\mid X,L)$. If the mean total variation distance between actual and projected output tables given $X,Y,L$ is at most $\delta$, each correlator changes by at most twice its table distance. The projected score is at least $S-8\delta$. Use that reduced score in the relevant bound. A hidden common disturbance can make this budget large. The final score does not supply the calibration.

The [sweep](front.py) covered 2,004,504 vertex channels, 6,120,000 biased cases and 9,034,497 quantum cases. The largest numerical shortfall was $1.12\times10^{-15}$ or less. Discrete optimizations lay up to 0.031731 bits above the analytic envelope. The proof and explicit constructions establish sharpness. The numerical searches test the implementation and make no priority claim.
