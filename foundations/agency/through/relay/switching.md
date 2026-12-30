# Can we replace a third run by better timing?

[Fixed commands](math.md) · [Second prediction](switch-plan.md) · [Propagation](switch.py)

Yes, provided earlier choices do not change later responses. Here is a way to test exactly what that assumption buys.

## A schedule that recovers the answer

Use signs for bits, with the baseline already complemented. At contact $t$ let the three potential signs be $A_t,B_t,C_t$. These are the responses to commands $xx,xz,zz$ with the known baseline inversion. For any three signs,

$$
[A_t=B_t=C_t]=\frac{1+A_tB_t+A_tC_t+B_tC_t}{4}.
$$

In advance, at **each** contact, independently select one of $AA,AB,AC,BC$ with equal probabilities. On run one give the first command in every pair. On run two give the second. Flip one travelling sign on each negative transformed response. Its final value is the product of all selected terms. For $AA$ the two signs cancel. The controller must be stable across both runs and its response at each contact must be independent of preceding commands. Then, conditional on its full table,

$$
E[Z]=\prod_t [A_t=B_t=C_t].
$$

Averaging over devices estimates the persistent fraction. One sign is a noisy observation. The cost is two programmed sequences, $2T$ random schedule bits, $2T$ contacts, known baseline inversion, a reset between runs and one surviving pointer bit. Serial propagation takes $4dT$ ticks, ignoring switching, readout and reset time. There is still a price for controlling **when** to intervene. An apparatus that only flips the chosen rail at launch cannot use this schedule.

For the H and L populations, adding a common arbitrary word to all four entries by bitwise XOR leaves each population invariant. For a fixed schedule, this transformation can turn the observed word into any other. Even adaptive choices of one command per tick yield identical uniform records, since each candidate record specifies its own fixed schedule. One run cannot identify the rate. Two are sufficient with switching and contact independence. If a replacement redraws the table between runs with probability $1-\rho$, the resulting contrast is $\rho/3$. A replacement presents two independent single-run laws.

## How to fool the shortcut

Allow a two-bit latch to select the command at the first contact and replay it to later gates. Clear it between runs. Keep the same table. Every fixed command gives the same history as before. Under switching, however, any raw record in one run is still one fixed column of the table. The meter can flip signs based on its requested schedule but can extract no more than those columns. Two runs, even adaptive, reduce to the [indistinguishable pairs](math.md). Three fixed runs still suffice. A physical instrument needs a separate test of its ability to change each contact. A decisive control is to present the same late command after different early ones. A dependence excludes this shortcut. Repeated insensitive tests alone cannot establish independence in every new condition.

The [scheduled check](relayswitch.json) compared 584 possible triples through three contacts. Both orientations at two and three contacts give the means below. The first number of each pair is for H.

| Protocol | Two contacts | Three contacts |
|---|---|---|
| Fresh pair at every contact | $(1/3,0)$ | $(1/3,0)$ |
| Pick one pair and reuse it | $(1/3,1/3)$ | $(3/7,3/7)$ |
| Latch first command in each run | $(0,0)$ | $(0,0)$ |
| Replace the controller between runs | $(0,0)$ | $(0,0)$ |

Reusing the same pair can therefore look exactly right when tested on H alone at two contacts while being completely insensitive to the difference between H and L.

## How many uncertain bits actually got through?

Consider only ordinary operation. Both rails receive the same input. Even if the input changes at every tick, the entire deterministic map from input histories to output histories for the unlatched gate bank is fixed by $(Y_{00},Y_{11})$. The two populations have exactly the same distribution of this pair. No ordinary input policy, including one adapted to earlier records, separates them. The equality extends to any number of runs on the same table through these ports.

Condition on the circuit in the complete preceding physical state. If one genuinely fresh fair signal is used at every contact, its contribution to the joint output entropy is one bit if the two diagonal words differ anywhere, zero otherwise. The population average for $m=2^T$ is

$$
H_{\rm repeated}=1-P(\bar A=C)=1-\frac{2}{3(m-1)}.
$$

Indeed $A\ne C$ with probability $2/3$, and then one of the $m-1$ alternatives is the complement. With independently refreshed fair signals each sensitive position supplies one bit. Among the $m-1$ other words, $m/2$ differ at that position. Hence

$$
H_{\rm fresh}=T\left(1-\frac{m}{3(m-1)}\right).
$$

A complete tape in the prior state contributes zero fresh bits, even when it produces the very same visible records. These are conditional information counts under different world models. At $T=2$, H and L both pass $7/9$ bits for one repeated fresh input and $10/9$ for separate fresh inputs. One population still has zero persistent use of the outward route as defined here. Equal transmitted entropy can coexist with different causal participation. Nor does using a signal at many successive contacts make that many new draws.
