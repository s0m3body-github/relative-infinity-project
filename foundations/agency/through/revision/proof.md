# A joint challenge to the calibration, memory and incoming wire

[Overview](README.md) · [Earlier two-wire test](../twins/records.md) · [Tables](witness.json) · [Corrected endpoint](correction.md)

## What is allowed to influence a reading?

One preparation produces one scored pair. Fix a classical prior $L$ containing the history before the block, calibration faults, controller tables, deployment address and other nuisance values. Draw the address independently of the recheck policy and conceal it until rechecks end. The mathematics can condition on variables that the controller cannot see. All the interventions and the two settings are mutually independent fair bits independent of $L$. In the physical implementation the probe noise and tie order are autonomous and the same under either value of the probe intervention.

1. An isolated switch $P$ complements all incoming calibration readings together. It acts before the readings reach the learner. In a separate experiment it complements only the final bursts. A single shared bit is used throughout its designated readings.
2. After storage and address selection, $C$ complements the selected mark. Draw independent local settings $X,Y$. The source produces classical outcomes $A,B$ with a specified conditional quantum law given $L,X,Y$. It cannot access the interventions. The two sites cannot exchange current settings or results before commitment. The weaker calculation assumes no signalling at **each** prior value.
3. Two independent late switches $J,K$ flip the bits on the actual signal wires. The left operation has the form $R=f_X(P,C,A\oplus J)$ and the right operation $W=g_Y(B\oplus K)$ at fixed $L$. The tables describe the resulting physical effects of the switches. No actor needs to read a switch label. The right actor in the learner example uses the bit directly. No other access to either emitted outcome, unused tags or a fresh correlated side source is allowed.
4. The collector gets the protected intervention records after both operations. All attempts count, including physical defaults for misses. Neither the controller nor its private record knows the correlation score.

Write the score as
$$
S=4\,E[(-1)^{R+W+P+C+J+K+XY}].
$$
The ideal spin implementation uses the state $(|00\rangle+|11\rangle)/\sqrt2$, left measurements $Z,X$ and right measurements $(Z\pm X)/\sqrt2$ in the [original convention](../twins/route.py). The analytic calculation takes signs and averages over the exact measurement law. This supplies the quantum probabilities as an assumption.

## Why one missing response matters

Define
$$
u_x=\tfrac18\sum_{p,c,z}(-1)^{f_x(p,c,z)+p+c+z},
\qquad v_y=\tfrac12\sum_t(-1)^{g_y(t)+t}.
$$
Summing first over the interventions leaves
$$
S_L=\sum_{xy}(-1)^{xy}u_x v_y E[(-1)^{A+B}|x,y,L].
$$
The left coefficients are multiples of a quarter. The right coefficients are zero or signed units. Call a table pair full if every coefficient has absolute value one. Then the left table computes parity or its complement at each setting, and the right table uses the wire. This is equivalent to changing the operation on every single-input flip. For a fixed local source program the four products in the ordinary CHSH game have even parity, giving a signed sum at most two. The same upper bound holds for coefficients in the unit interval with either sign, by linearity in each coefficient.

If either right coefficient vanishes, at most two terms remain. Otherwise absorb the right signs into the observables. For binary quantum observables the correlations are real inner products of unit vectors (apply the observables to a purification after projective dilation). The two right vectors' sum and difference have squared lengths adding to four. Cauchy–Schwarz gives
$$
S_L\le2\sqrt{u_0^2+u_1^2}.
$$
An incomplete table therefore has $S_L\le 2\sqrt{1+(3/4)^2}=5/2$. Flip one entry in the second parity table. Take the right observables $0.8Z\pm0.6X$ on the same pair. This achieves equality. At full parity the maximum is $2\sqrt2$.

For no signalling the corresponding edge is $2(1+3/4)=7/2$. A fair $A$ and $B=A\oplus XY$ attain it. The [initial prediction of 3 failed](correction.md). The [enumeration](witness.py) covers 1,048,576 pairs of setting-dependent local tables. Sixteen pairs are full. The integer maxima for incomplete tables are 100, 14 and 8 in units of $(4S)^2$ for the quantum score and $4S$ for the no-signalling and local scores respectively.

## How much uncertainty must coincide with use?

For either fixed left setting $x$ define $a_x=E[(-1)^A|x,L]$. Put
$$
V_x=E_L[\mathbf1_{\text{full and Bell-nonlocal}}(1-a_x^2)].
$$
This is four times conditional binary variance restricted to the indicated preparations, assigning zero to the remainder. For a full pair, CHSH with local output signs obeys $S_L\le2\sqrt{2-a_x^2}$ under the conditional quantum premise. The [marginal derivation](../twins/information.md#a-common-input-bound) uses the bound of [Pironio et al.](https://arxiv.org/abs/0911.3427). The sign corrections preserve the absolute marginal. The deficit below $2\sqrt2$ is at least $a_x^2/\sqrt2$, which exceeds $(2\sqrt2-5/2)a_x^2$ for nonzero bias. For no signalling the bound $4-2|a_x|$ gives the corresponding inequality. Thus
$$
V_x\ge \left[\frac{S-e}{M-e}\right]_+,
\quad(e,M)=(5/2,2\sqrt2)\quad\text{or}\quad(7/2,4).
$$
Here positive part means the maximum with zero. Mixing the incomplete endpoint above with a full unbiased maximizing pair attains the rising line. This proves sharpness for the stated classes. Below the edge zero is possible by mixing signs. No entropy estimate, count of subjects or assignment of phenomenal properties enters this proof.

## How the test can be fooled

The [direct sum](witness.py) checks ideal transfer, a local response, the missing entry, a severed memory and a replacement source. When the replacement also learns the protected signs it can supply the decoded quantum maximum. A backup made after the memory switch can preserve the entire response even if the primary latch is erased. A common fair inversion on both sides preserves their parity while destroying single-side information if the inversion is hidden. The computation checks the reversed orientation separately. Even an entirely prewritten pair of signs with an appropriate error distribution can imitate the measurements if the second side also receives the first setting. This violates the conditional source premise. See [sealed inputs](../../uncertainty/sealed.md) for what a finite classical experiment alone can decide.

Conditional independence of the settings and interventions, separation, the restricted wire access, and the source law given the prior are separate premises. Observed one-station frequencies cannot establish them. The 2.5 result does not by itself identify learning, the origin of randomness, or the path of a particular signal in an uncontrolled apparatus.
