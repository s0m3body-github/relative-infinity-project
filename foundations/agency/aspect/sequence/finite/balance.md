# Why a weak message can outlive its sender

[Experiment](README.md) · [Calculations](replay.md) · [Permanent writes](symbol.md)

## Two devices with exactly the same ordinary reports

Start at signed balance $s=0$. Draw the next sign $Y$ with

$$
z(s)=\frac{7^s}{1+7^s},\qquad q(s)=P(Y=+1\mid s)=\frac18+\frac34 z(s).
$$

The public wire returns a sign $W$. Write $s'=\max(-K,\min(K,s+W))$. A second device always substitutes its own $Y$ internally for $W$. Both devices can ignore an external display. The counter changes even when nobody reads a report. On ordinary return $W=Y$ they agree path by path given the same draws. With equal priors no passive reader can identify which connection is live.

There is also a stronger reference. The [original fixed emitter](../port/proof.md) draws one fair type, high or low, then agrees with it independently with probability $7/8$. The growing counter reproduces its word probabilities exactly. A clipped counter eventually departs from them.

**Coupling the complete record.** Generate the clipped process using an auxiliary type with high probability $z(s)$. Given a report $y$, its posterior is $z(s+y)$. Inside the stops, leave the type alone. At a positive overflow convert just enough high types to low to return the probability to $z(K)$. Reflect the operation at the other stop. This constructs the required conditional probabilities at every step. The auxiliary type is a proof device. The simulated counter does not read it.

The chance of a conversion in one step, conditional on the public past, is at most

$$
\ell_K=q(K)[z(K+1)-z(K)].
$$

Before the first conversion use identical emissions in the fixed and clipped models. Starting at zero, no overflow can occur before step $K+1$. Conversion on the last report cannot change that report. A union bound therefore gives

$$
\operatorname{TV}(P_{\rm clipped}^{H},P_{\rm fixed}^{H})
\le \min(1,\max(0,H-K-1)\ell_K).
$$

At $K=12$ and $H=882$ this is below $4.71\times10^{-8}$ for **any** ordinary event. With the same prior odds, replacing the private clipped device by the fixed reference changes the identification score by at most half that bound. The earlier reverse ceiling applied to a different *updating* device with unrestricted growth.

## Why the reversed schedule works again

The reader stores the first nine reports' majority, asks for the opposite sign for 864 slots, then takes a second nine-report majority. It selects the private device on agreement. Each hidden phase gets a burst of at least 18 deliveries on the [reversed schedule](../port/reverse-plan.md). Even starting at the wrong stop $+12$, 18 negative writes reach $-6$ or lower. No ordinary prefix can make the excursion longer. Extra negative requests only help under common random draws because $q$ is increasing. Hence the success of the clipped device in this comparison. With too little memory the private device also loses its initial majority.

## A sign supplied from outside

Now make the task harder. The sender receives a fresh fair sign, independent of **all** earlier states. It repeats that sign for $L$ slots with independent acceptance probability $r$. The receiver sees only the majority of $m$ reports following $G$ intervening ordinary reports. No feedback from the receiver or sender clock reaches the counter during this delay.

Orient the requested sign positive. A common-uniform coupling preserves the order of balances. Always requesting positive maximizes every future balance and the read majority, even against adaptive requests, since accepting a positive write always gives the largest possible step. The adverse start is $-K$. This is a minimax statement for this particular majority reader.

Write $p_s=r+(1-r)q(s)$. The expected time $h_s$ to first reach $+K$ satisfies $h_K=0$. The differences $d_s=h_s-h_{s+1}$ obey

$$
d_{-K-1}=0,\qquad d_s=\frac{1+(1-p_s)d_{s-1}}{p_s}.
$$

In particular, for fixed $0\le r\le 1$ and increasing $K$,

$$
R=\frac{7(1-r)}{1+7r},\qquad
h_{-K}=
\begin{cases}
\Theta(R^K)& r<3/7,\\
\Theta(K^2)& r=3/7,\\
\Theta(K)& r>3/7 .
\end{cases}
$$

To see this, expand the recurrence into a sum of products. For $s<0$ and $r<1$, $(1-p_s)/p_s$ equals $R$ times a positive factor $1+O(7^s)$. Products of these factors over any negative interval are bounded above and away from zero since the corrections are summable. The $1/p_s$ terms lie between 1 and 8. Summing the resulting geometric sums gives the three orders on the negative side. At zero the multiplier is at most one. For $s\ge1$ it is uniformly below one, so this side adds at most a constant times $K+d_{-1}$. Perfect delivery takes exactly $2K$ steps.

Let $e_m$ be the chance that an odd block of $m$ independent reports at agreement rate $7/8$ has the wrong majority. Starting from the worst stop, the probability of a wrong late decision is bounded by

$$
\frac{h_{-K}}L+1-z(K)+(L+G+m)\ell_K+e_m.
$$

Markov's inequality covers failure to hit the target stop by the deadline. After the first hit, replacing further positive requests by ordinary reports can only hurt. Couple that continuation to the fixed high type. The other terms pay for an initial low type, any conversion and a wrong majority.

**For every fixed $r>0$**, choose $\max(1,R)<c<d<7$. Set $L=\lceil c^K\rceil$, $G=\lceil d^K\rceil$, $m=2K+1$. Writing error and passive discrepancy from the birth mixture over the entire experiment both vanish. The wait grows faster than the write. A cap of order $\log L$ uses order $\log\log L$ bits for the signed count alone. Rate precision, clocks, delivery, the reader and preparation remain separate costs. This is a sequence of finite machines. No single cap works forever.

## Too short to write, too late to read

For $0<r<3/7$, $L=o(R^K)$ cannot reliably overturn the adverse start. To see the time scale, stop at the first visit to zero and label $s=-K+j$ by $j$. For $0\le j<K$ set

$$
w_0=1,\qquad w_j=\prod_{i=0}^{j-1}\frac{p_{-K+i}}{1-p_{-K+i+1}}.
$$

Detailed balance on the negative side shows the row vector $w$ dominates its image under the transition with escapes removed. It dominates the initial point mass, hence also the surviving mass at every step. The same convergent-product estimate gives $w_j\le C_r R^{-j}$. Thus the chance of hitting zero by $L$ is $O(LR^{-K})$. Among the paths still negative the unnormalized expected high weight is at most $\sum_j w_j7^{-K+j}=O(R^{-K})$, using $R<7$. Couple the ordinary suffix to the low type as before. If $(G+m)\ell_K\to0$ and $m$ grows, the adverse majority succeeds with probability tending to zero. A fair command on a common old sign is a different score.

For a very long ordinary delay, couple two extreme starts using the same innovations. When the lower process reaches $+K$ they coincide forever. The chance of a difference after $G$ steps is at most $h_{-K}(0)/G=O(7^K/G)$, where the argument denotes zero delivery. It bounds every later readout, even the entire subsequent word. For $G/7^K\to\infty$ the receiver loses a fair command.

The [old $3/7$ result](../port/proof.md) concerns identifying an unrestricted counter in one lifetime. Here that number separates cost regimes for a bounded counter. The effective response to an intervention depends on when information stops accumulating. Related work on [bounded synapses](https://doi.org/10.1038/nn1859) and [evidence discounting](https://doi.org/10.1137/15M1028443) studies different memory and decision models. No neural calibration is assumed here.
