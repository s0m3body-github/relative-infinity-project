# How many hidden choices can the observer test?

[Overview](README.md) · [Physical circuit](records.md) · [First sign prediction](polarity-plan.md) · [Extra access prediction](access-plan.md) · [Evidence](runs.md)

## A specific simulation task

Start four independent maximally mixed logical spins. In every repair of the [two-rail experiment](records.md), choose the sign of the second rotation, $+\pi/2$ or $-\pi/2$. Switching the sign applies Z to the changing bit of the emitted address. Label these effective qubits $E$ in order, first by meeting and then by body index. There are $m=312$. The other two bits per address are fixed. No gate feeds a record back to any body.

The reference draws independent fair signs at all repairs. The rival has the identical quantum circuit, initial state and measurements. Give it $b$ independent fair bits prepared in advance. Any deterministic wiring of those bits to the signs is allowed. No other uncontrolled history, lost copy, input correlation or extra supply of phase noise is allowed. Count the wiring separately. The observer can collect $E$ and **any** subset $A$ of at most $k$ returned logical spins. It may make any joint measurement. It cannot change the flight, choose inputs or see the signs. Equality means equality of the entire accessible density operator for every such $A$.

**Result.** The exact minimum is $b=304+2k$. A single prearranged source at each budget works across all permitted subsets. With one fewer bit the least possible worst-case trace distance from renewal is exactly $1/2$ at that boundary. The lower bound even allows nonlinear wiring. The attaining constructions use XOR.

This compares two laws for *one flight*. New independent preparations are needed for independent repetitions. An apparatus that can retain previous runs and detect a reused tape would be testing a different contract.

## Necessity, including an approximate obstruction

Independent sign changes completely dephase $E$ in the address basis. All $2^m$ strings have equal probability. Conditional on a string the bodies have undergone a known unitary on $I/16$, so the target for $E A$ is the identity divided by $2^{m+k}$ for $|A|=k$.

For a **fixed** sign history, purify the four mixed inputs on four reference qubits. The complement of $E A$ then has $8-k$ qubits. The accessible state has rank at most $2^{8-k}$. A mixture over $2^b$ histories has rank at most $2^{b+8-k}$. Measuring the projector onto its support accepts the rival with certainty, and accepts independent signs with probability at most the support fraction. Thus

$$
D_{\rm tr}(\rho_{EA},I/2^{m+k})\ \ge\ \max(0,1-2^{b-(304+2k)}).
$$

This proves necessity even for one prescribed subset and gives a test for a *specified* rival. The projector may depend on its wiring. A single procedure that knows nothing of the rival need not attain this bound. The count concerns sign variation in a supplied quantum channel with mixed input. It is not a lower bound on all devices capable of generating a list of addresses.

## Sufficiency on every subset at once

Use Pauli products with signs tracked separately. Each blank effective address contributes either identity or its $-Y$ stabilizer, encoded by $d_j=0,1$. Propagate the product with identity on the initially mixed bodies. Write $H(d)$ for its four final body letters, two bits per letter. This is a linear map over the binary field. The locations of the final X or Y letters on $E$ are exactly $d$. Different $d$ thus label distinct terms. A vector $z$ of sign flips contributes the multiplier $(-1)^{z\cdot d}$. A fair bit reused across a group removes every term of odd weight in that group. More generally, if $z=Lr$ for independent fair bits $r$, the surviving products satisfy $L^T d=0$. Tracing out the other bodies further requires $H(d)$ to vanish off $A$.

Let $e_j$ select the $j$th emission, numbering from 1. Start by using independent bits $r_1,\ldots,r_{304}$ once each, then use $r_1$ at **all eight** remaining repairs. The only possible survivors have

$$
 d=\sum_{j=1}^8 y_j(e_1+e_{304+j}).
$$

For this orbit the eight $H(e_1+e_{304+j})$ are a basis. For a check independent of any rank threshold, pack $(x_i,z_i)$ as $x_i+2z_i$ at digit $i$ in base four, least significant digit first. The eight columns are

$$
143,\ 51,\ 128,\ 67,\ 129,\ 139,\ 163,\ 3 .
$$

[Enumeration](access.py) produces all 256 distinct output words. At $k=0$ this leaves only the identity on the memory, giving exact agreement with renewal. Yet $-Y_{154,0}X_{155,0}$ predicts returned X on body 0. Both emitted bits acquired the **same unknown sign**, which cancels. Averaging the actual signed rotations gives correlation one here and zero under independent renewal. Individual sign marginals are fair in both preparations.

For $k>0$, denote the four binary pairs of $H(d)$ by $a,b,c,d'$ and let $J$ cycle the nonzero pairs X, Z, Y and fix zero. Define linear checks $C_k$ by

| $k$ | Check components, with binary addition | Minimum number of occupied sites of a nonzero passing word |
|---:|---|---:|
| 0 | none | 1 |
| 1 | $a+b+c+d'$ | 2 |
| 2 | $a+b+c+d',\ b+Jc+J^2d'$ | 3 |
| 3 | $a+b,\ a+c,\ a+d'$ | 4 |
| 4 | $a,b,c,d'$ | no such word |

Each check component is two bits. For $k=2$, cancellation on two sites would require equal nonzero pairs from the first check. The second applies two different maps from $0,I,J,J^2$ to this pair and cannot cancel. For $k=3$ all four entries must coincide. These checks are independent on any $k$ sites since their restriction there is injective between spaces of equal dimension.

Supply $2k$ extra fair bits $r'$. The last eight rotations use

$$
 z_{304+j}=r_1 + r'\cdot C_k\big(H(e_1+e_{304+j})\big)\pmod 2 .
$$

Survivors now require $C_k(H(d))=0$. No nonidentity can be supported on at most $k$ bodies. This finishes the construction. The [wiring record](access.json) counts 312, 323, 332, 343 and 337 input connections for $k=0$ through 4 respectively. At $k=4$ the identity wiring on 312 independent bits would also suffice. These counts omit the material cost of distributing those bits, implementing XOR, storing the plan and maintaining phases.

On any $s>k$ bodies the check restriction has full row rank, so the surviving space has dimension $2(s-k)$. Deleting the last supplied check bit exposes exactly one constraint at $s=k$. For $k=0$ merge signs 2 and 3 instead. The eight independent output columns still span all body words and there is one additional free variable, so the record alone gains one constraint. All signs remain individually fair.

## What an observer would measure

If $h$ independent signed products survive, they commute because the initial address stabilizers commuted and any traced factors are identity. The resulting density is the normalized projector onto the joint prescribed eigenspace. Expanding the product of the $h$ commuting projectors gives exactly the surviving terms. Its trace distance from uniform is

$$D_{\rm tr}=1-2^{-h}.$$

Interrogate each signed product with a blank, a Hadamard, the controlled letters and sign, then a second Hadamard. Read that blank. Sequential measurements preserve the other commuting tests. This requires permitted delivery, calibrated phases and retained results. One check suffices to attain the half-distance lower bound with one missing bit. With one **extra body** beyond the matching boundary there are two checks, hence distance $3/4$ and equal-prior success $7/8$. The smaller three-factor correlation above uses only one of them.

For $k=3$ the 310-bit device passes **every** comparison involving the records and three bodies. Collecting all four reveals two constraints. Separate access to $k$ isolated Bell reference halves in place of output bodies gives the same counts in this orbit. Propagating the initial reference partners through the ideal motion gives the body labels needed to cancel $H(d)$ when all outputs are traced. The [calculation](access.py) eliminates those additional binary variables separately. Joint access to both sets of partners is outside that statement. Adding an inaccessible copy of *every* address removes every nontrivial $d$ without using any signs, so the earlier lower bound no longer applies.

## Less carefully wired sources

[Full comparison](polarity.json) with no spin access. The last column instead allows a separate diagnostic comparison to a fair launch or the actual return. The installed reader is the [first X product and the last two records](records.md). Another product can sometimes recover a sign that those taps miss.

| Fair signs shared over | Independent bits | Checks on E | Installed X readings, launch / return |
|---|---:|---:|---|
| Known positive calibration | 0 | 304 | yes / yes |
| Entire orbit | 1 | 303 | yes / yes |
| One per body | 4 | 300 | yes / yes |
| One per lap | 12 | 292 | yes / yes |
| Same location each lap | 26 | 278 | no / no |
| One per meeting | 156 | 148 | no / no |
| First bit reused at end | 304 | 0 | no / yes |
| Independent fresh or preloaded | 312 | 0 | no / no |

Every single path by itself has zero checks even under known calibration. For one fair hidden sign per body, the union of paths 0 and 1 already has 22 checks. One simple example is the product

$$
Y_{6,1}Z_{10,1}Y_{11,0}Y_{12,1}
Y_{149,1}Z_{153,1}Y_{154,0}Y_{155,1}.
$$

It gives +1 for all four sign assignments on these two bodies, checked by [direct evolution](access.json). Under independent renewal it is fair. A conventional address log cannot measure this product.

The full-rank case has an important limitation. Identically distributed fresh and preloaded independent inputs make the very same mixture of histories. No measurement of this apparatus can tell when those inputs became fixed. The viable experimental question concerns **which forms of reuse leave a trace, where and at what cost**.
