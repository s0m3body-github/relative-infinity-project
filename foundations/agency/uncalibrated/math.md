# Can an input predict the value of an output?

[Findings](README.md) · [Physical costs](lifetime.md) · [Initial plan](protocol.md) · [Replay](runs.md)

## Observable experiment

A fixed fair sign $A$ maps a chosen pulse $a$ to $Aa$. The task is to deliver a requested sign by one final traversal. A pickup can visit either side. Its own sign $C_t$ starts fair and changes by an independent multiplier of mean $g$ each tick, including idle ticks. A fresh contact copies with probability $c$ and otherwise returns a fair sign. After multiplying out the observer's own pulse, a live reading is $C_t E_t$ on the input I and $A C_t E_t$ on the output O. The independent sign $E_t$ has mean $c$. A missing reading is a visible zero, with independent probability $1-r=1/8$. No initial sign, future disturbance, model label or inspection log is wired into the observer.

The receiver has already made two input visits at consecutive ticks. It can wait or buy one output visit next, then act. Input visits convey no information about $A$ alone. The most recent live input times the live output is the optimal estimate of $A$ here, with a fair guess if either side is absent. Below we derive its reliability for nonnegative $g,c$. Earlier records are initially limited to products of signs **within** separate pilot episodes. [Carrying an absolute polarity](lifetime.md#one-earlier-sign) changes that contract.

## Hidden law and known price

Write $k=gc^2$ and $\ell=g^2c^2$. Two live inputs $x,y$ have mass $(1+kxy)/4$. For an output on either visit multiply the corresponding mark by $A$ in this likelihood, conditioning on $A$ only in the scorer. For every first mark the second side may be selected conditionally. Applying the same joint likelihood on each branch and adding independent erasures proves equivalence under every such two-visit policy when $k$ agrees. This holds even conditional on the actual actuator. A choice of command signs cancels on normalization.

Three successive live inputs $x,y,z$ have probability

$$
\frac{1+k(xy+yz)+\ell xz}{8}.
$$

With $s=xy$, the conditional expectation of $yz$ is $\beta_s=(k+s\ell)/(1+sk)$ when the history has positive mass. These biases are nonnegative. Replace $z$ by the output mark times $A$ to recover the decision problem. With only the second or only the first input present the biases are respectively $k,\ell$. With neither present the bias vanishes.

Let $L_j$ be survival through this last practice tick with fee $j$ and then the paid command. The waiting value is $L_0/2$ and the gain from buying is

$$
\Delta_s=\frac{L_1(1+r\beta_s)-L_0}{2}.
$$

At energy 2 and maintenance 6, $L_0=11/32,\ L_1=1/4$. Thus $\Delta_s=(7\beta_s-3)/64$. Compare $F:(g,c^2)=(2/5,1)$ and $S:(3/5,2/3)$. Both give $k=2/5$. After agreement $\beta_+$ is $2/5$ or $16/35$, hence the gains are $-1/320$ and $1/320$. The equal prior deliberately makes this a tie. The [untuned comparison](lawpair.json) uses the previous $g=c=3/4$ and a perfect contact at $g=27/64$. Its gains are $33/3328$ and $-3/4096$, so the sign reversal survives without the tie.

## What survives a change of memory?

For a pair of input marks at distance $d$, the product uses the two fresh contact errors and only the reference multipliers inside this pair. It is independent of the starting orientation. Products on disjoint blocks are independent conditional on the law, even on one continuous reference. Joint reversal of all signs in the history preserves such a record and flips the final orientation. Thus the current orientation stays fair conditional on the law and record. These properties persist under independent masks and scheduling based only on previously retained products and reserves. Any quantity of disjoint adjacent pair products here has zero power to distinguish the laws. Pairs sharing a mark are outside this statement.

For a live pair the total variation distance is

$$
V_d=\tfrac15\left[(3/5)^{d-1}-(2/5)^{d-1}\right].
$$

The first difference changes sign at $d=2$, giving tied maxima $V_2=V_3=1/25$. Independent erasures multiply the available distance by $r^2$. If pilot signature $h$ has masses $p_F(h),p_S(h)$, buying only where $p_S>p_F$ improves the conditional tie by $\sum_h(p_S-p_F)_+/640=V/640$. A fresh pilot mark by itself has $V=0$. One pair at lag two gives $1/16000$ conditional on its two returns. If the slow law instead has prior $\pi$, buy when $\pi p_S>(1-\pi)p_F$. The extra value over the best fixed choice is
$\{\sum_h[\pi p_S-(1-\pi)p_F]_+ - [2\pi-1]_+\}/320$.
Any pilot may be unimportant for a sufficiently one-sided prior.

For a live triple retain $(xy,yz)$. The masses of $(++),(--)$ and the two unlike products combined are $(49,9,42)/100$ for F and $(51,11,38)/100$ for S. With one triple the sign of the likelihood difference needs only $xz$. With two, a $--$ and a mixed pair favor S, whereas a $++$ and the same mixed pair favor F. Both have the same endpoints. Total variation is $7/125$ using the two full triples and $6/125$ using the endpoints. Across four consecutive live readings retaining the full string gives $3/50$, even though the two disjoint adjacent products give zero. This last result is also a counterexample to dropping a sign because it cannot by itself identify the law.

## Learning without a catalogue

On a disjoint triple of inputs, discard incomplete triples and those whose first two signs differ. Score $+2$ if the second sign correctly predicts the third, and $-5$ otherwise. Here “discard” means score zero. Buy in the later agreement cell precisely when the accumulated score is positive. Each slot needs a prepared head. In addition to phase within a block and return status, the update needs one temporary sign, an agreement flag and a sum in $[-5n,2n]$ after $n$ triples. A counter of $7n+1$ states suffices. The two score increments encode the **price** of information. The controller receives neither $g,c$ nor a list of laws.

For any $g,c\in[0,1]$ under the same channel, a score $X$ has
$$
\mu=\mathbb E X=r^3\frac{1+k}{2}
\left(7\frac{1+\beta_+}{2}-5\right)
=16r^3(1+k)\Delta_+ .
$$
A wrong purchase decision implies $|\mu|\le|\bar X-\mu|$. Independence of blocks and the variance bound for an interval of width seven give expected loss against the law-informed decision at most
$7/(32r^3\sqrt n)$ in this cell. This assumes the pilot opportunities are available. It gives no lower bound on survival to use them.

**Order of this cost.** A follow-up argument gives a matching worst-case order. Restrict to $k=2/5$, $g_\pm=1/2\pm 1/(20\sqrt n)$ and $c_\pm=\sqrt{k/g_\pm}$. Then $\Delta_+=\pm1/(640\sqrt n)$. Consider at most $3n$ pilot ticks with at most one contact each, followed by the same orientation-blind interface. Under either law expose a tape of independent reference multipliers and contact errors to an ideal analyst. All pilot controllers can be simulated with this tape and common auxiliary randomness. For a sign whose mean changes from $a$ to $b$, the second moment of the likelihood ratio under $a$ is $1+(b-a)^2/(1-a^2)$, by summing two terms. Starting from the minus law, the increments above one are bounded by $1/(75n)$ for the multiplier and $1/(9n)$ for the contact. Indeed $g_-\ge9/20$, $1-c_-^2\ge1/9$ and $|dc/dg|\le10/9$ there.

Independence gives second moment at most $\exp(28/75)<2$ for the entire tape. By Cauchy–Schwarz its total variation is less than $1/2$. Grouping histories into any retained pilot record cannot increase that distance. The later agreeing inputs are equally distributed under both laws given the permitted pilot record. With equal priors every gate therefore errs with probability greater than $1/4$ on average, giving worst-case loss at least $1/(2560\sqrt n)$. Together these bounds give order $1/\sqrt n$ for the worst-case expected regret of this calibration task. They concern a continuum that includes arbitrarily close laws. The two fixed test laws alone do not supply this lower bound.

## How to break the inference

Input and output contacts must share the same error law. An independent fair multiplier installed only on O preserves every possible input pilot yet makes the output useless. An arbitrary processor receiving only such input histories cannot rule this out. Likewise fresh signs and a predrawn private tape have the same operational law if all later couplings see only the specified variables. A direct challenge to the origin of randomness needs a restriction on such tapes or access to a further physical interaction.
