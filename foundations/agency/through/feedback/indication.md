# What does it cost to observe a returning choice?

[Question](README.md) · [Prediction](target.md) · [Instruments](lamp.py) · [Evidence](looplamp.json) · [Test the repeat assumption](reset.md)

An observer can estimate binary entropy without knowing the source probability. How much it must observe depends on **what it is allowed to give back**. In the following comparison a reading is one completed trip to a selector. The cost of preparing the same state repeatedly is additional.

## The contract

Hold a physical configuration $s$ fixed. Read an iid binary return with unknown probability $p=p_s$ of one. Write $q=1-p$. A different run may use a different $s$. We want the expectation of our indicator to agree with

$$
h(p)=-p\log_2 p-q\log_2 q
$$

to a given tolerance, uniformly on the **whole** interval including deterministic inputs. Averaging over groups with the original preparation weights then estimates $U=E_s h(p_s)$. Pooling individual returns across groups generally estimates something else. A bit selected by a replay controller may carry entropy from the replay source. Attribution to the original source requires a separate [path test](path.md).

This is a repeated-preparation experiment. A single bit does not say how much uncertainty it took to produce it. No device is told $p$, the bits of $s$, the simulator seed or the report category. Setting $p$ by an intervention, where physically possible, calibrates the test.

## A counter with a short average wait

Remember the first return. Count the mismatches $K$ before it recurs. Pay $H_K/\ln2$ where $H_K=\sum_{j=1}^K1/j$ and $H_0=0$. Given a first symbol of probability $x>0$, the probability of at least $j$ mismatches is $(1-x)^j$. Thus the conditional expectation is $-\log_2 x$. Averaging over the first symbol gives $h(p)$. This applies [inverse binomial sampling](https://pmc.ncbi.nlm.nih.gov/articles/PMC7758077/) to the recurrence of a symbol drawn from the source.

The first symbol costs one read. Waiting for its return costs $1/x$ on average, weighted by $x$. Total mean reads are three for any interior bias and two at either endpoint. At $p=10^{-6}$ the rare initial one entails a million further reads on average. No finite counter or timeout covers all paths. The variance of the waiting time diverges as an endpoint is approached.

Stop also on reaching $L$ mismatches. The expected **truncated** score is

$$
h_L(p)=\frac{1}{\ln 2}\sum_{k=1}^L\frac{p q^k+q p^k}{k},\qquad
0\le h(p)-h_L(p)\le\frac{p^{L+1}+q^{L+1}}{(L+1)\ln2}\le\frac{1}{(L+1)\ln2}.
$$

Bound each omitted reciprocal by $1/(L+1)$ and sum the two geometric series. The endpoints satisfy the bound directly. A finite counter now works, but the largest indication $H_L/\ln2$ grows. The score is a calibrated expectation. Producing the numerical readout requires a conversion.

## The price of a fixed output range

**Claim.** Allow arbitrary internal memory, stopping based on the observed path, and independent auxiliary randomness. Require almost sure termination, an indication $Y\in[0,C]$ with fixed $C$, and $|E_pY-h(p)|\le\epsilon$ for all $p$. Let $N$ count source readings. For $0<\epsilon<1/2$,

$$
C E_0N \ \ge\ \frac{h(\epsilon)-2\epsilon}{\epsilon}
\ \ge\ \log_2(1/\epsilon)-2 .
$$

Couple the all-zero run to a Bernoulli $p$ run using the same auxiliary choices. They take exactly the same path until a one occurs. The chance of departing before the all-zero run stops is $E_0[1-(1-p)^N]\le p E_0 N$. Departure changes the indication by at most $C$. Use the two bias guarantees and put $p=\epsilon$. The same argument applies at one. Exact unbiased bounded indication requires infinite mean observation at the endpoints. Excluding a neighborhood of the deterministic inputs changes the problem.

**A single lamp attains the leading coefficient at $C=2/\ln2$.** Charge $C$ for a light and zero for darkness. Choose $k=1,\ldots,L$ with probability $1/[k(k+1)]$ each. The leftover $1/(L+1)$ gives immediate darkness.

* At $k=1$ read two symbols and light on disagreement.
* At $k\ge2$ skip the measurement with probability one half and remain dark. Otherwise read $k+1$ symbols and light if exactly one occurrence of either symbol is present.

For $k\ge2$ the two minority events are disjoint. There are $k+1$ placements of the minority, so this term contributes $(p q^k+q p^k)/(k\ln2)$ in expectation. At $k=1$ the placements coincide for the two descriptions, explaining the different rule. Thus the lamp gives exactly $h_L$ in expectation. It need not agree with the counter on a particular path.

With the stated policy of completing each selected block, the **mean number of source readings** is independent of $p$ and equals

$$
1+\tfrac12\sum_{k=2}^L1/k=(1+H_L)/2 .
$$

Choose $L=\lceil1/(\epsilon\ln2)\rceil$. Then $C E_pN=\log_2(1/\epsilon)+O(1)$ uniformly, matching the lower bound. This is a leading-order statement about source reads at this fixed output scale. It allows private fair bits, variable run duration and calibrated interpretation of many lamps.

## What did we have to build?

At stage $k$ choose to stop with probability $1/(k+1)$ by drawing a uniform integer from $0,\ldots,k$ with binary rejection and testing for zero. Toss the thinning coin on entry to stage two. Two registers of $\lceil\log_2(L+2)\rceil$ bits suffice for the stage or remaining length and a candidate integer, plus two saturated counts, control and bit position. The tail branch consumes no source observations. Expected auxiliary bits for this implementation are

$$
1+\tfrac12\mathbf1_{L>1}+
\sum_{k=2}^L\frac{1}{2k}\frac{\lceil\log_2(k+1)\rceil\,2^{\lceil\log_2(k+1)\rceil}}{k+1}.
$$

Rejection has unbounded worst duration. These bits belong to the instrument. Charging them as openness of the tested system would give a false attribution.

| Maximum source reads | Mean reads | Mean auxiliary bits | Uniform bias bound in bits |
|---:|---:|---:|---:|
| 17 | 2.190 | 6.29 | 0.08487 |
| 257 | 3.562 | 19.04 | 0.005614 |
| 2,049 | 4.601 | 34.01 | 0.000705 |
| 131,073 | 6.680 | 77.50 | 0.00001101 |

The binary output variance is at most $C^2/4$. For $n$ independent groups, even an exact mean still has sampling uncertainty. For example Chebyshev bounds the probability of error larger than $a$ about that mean by $C^2/(4na^2)$. The table concerns systematic bias only. Gate construction, readout disturbance, power, resetting and the storage of the accumulated total have no physical price assigned in this study.

**Waiting alone cannot make a fixed finite controller exact.** In the usual time-homogeneous model, represent the next move on transient states by a matrix $A(p)$ affine in $p$ (include auxiliary-only states). For $0<p<1$ the reachable graph is fixed. Almost sure absorption on this finite graph makes $I-A(p)$ invertible there. Expected terminal payoff is given by the inverse times the vector of direct terminal rewards and is rational in $p$. Binary entropy has a logarithmic derivative singularity at zero. No rational function bounded there has this behavior. This is the finite automaton obstruction of [Mossel and Peres](https://arxiv.org/abs/math/0304143) applied to the indicator. A free timer would add state.

The batch counted lamp acceptances on all 1,048,572 binary words of lengths 2 through 19. It independently propagated saturated counts and recurrence tails through 334 combinations of bias and cutoff. The maximum absolute numerical difference between expectations was $1.12\times10^{-16}$ bits or less. The proof covers other biases. No claim of mathematical priority is made.
