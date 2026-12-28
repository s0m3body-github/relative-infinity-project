# A reserve that doubles as a record

[Main study](README.md) · [Dynamics](math.md) · [Proposed test](protocol.md) · [Extension](boundary-plan.md)

Use two rounds from $(8,4)$, pulses of three, and gate rate $7/8$. Between rounds the hidden polarity flips with known probability $s$. For the coded policies permit one extra operation. After seeing first reserves $(6,1)$ or $(6,2)$, one may reduce energy from six to five. Erase separate records. An independent, unannounced restoration then replaces five by six in those two maintenance rows with probability $\rho$. There is no natural five in these rows. The controller knows the two probabilities when optimizing, and cannot see the restoration event.

## Which signal should cost energy?

Pay for the first diagnostic and always flip. On a hit command $1\oplus R$, so the pulse type equals $K$. Otherwise accept a passive pulse. All branches survive round one. A hit alone says nothing about $K$. Combined with the resulting reserves it can identify $K$. On the final round, the active procedure is to test again, flip, then command $1\oplus R\oplus L$ for persistent polarity. Without evidence use passive receipt.

* **Protected movement bit.** Test again on a first hit at $(6,1),(6,2),(4,4),(4,5)$. This gives $5909/8192$ at $s=0$. No mark is required.
* **Mark a miss.** The contributed physical code spends one extra unit on a miss at energy six and low maintenance. Test at the same four pairs as above without a protected bit. A refill converts an intended passive action into an uninformed intervention. On this branch survival falls from $1/2$ to $3/8$. The mark is written with probability $27/128$.
* **Mark a hit.** Instead debit the hits at energy six and low maintenance, then replace the six in the decoder by a five. The mark costs $21/128$ on average. A correctly directed maintenance pulse after paying for a second probe and command succeeds with probability $3/4$ at either five or six. With correct routing probability $15/16$, restoring the mark now replaces $45/64$ success by $1/2$.

Thus for stable polarity the two frozen scores are

$$
P_{\rm miss}=\frac{5909-216\rho}{8192},\qquad
P_{\rm hit}=\frac{5909-273\rho}{8192}.
$$

The cheaper mark breaks even with passive $23/32$ at $1/13$. The contributed mark breaks even at $7/72$. At certain restoration it gives $5693/8192$ while an independent protected bit restores the full score. The loss is conditional on the physical code and policy. A freely observed restoration would supply a different record.

## Joint boundary

For the exact action class above, with surviving reserves the only record across the boundary, put $u=\min(s,1-s)$. Our result is

$$
\boxed{8192V=5888+\max(0,21-2058u-216\rho).}
$$

The bound applies only to the single permitted debit at the two stated pairs. The argument combines a finite exhaustive certificate with interpolation.

**Lower bound.** For $s\le1/2$, the original mark-on-miss policy loses $2058s/8192$ to reversal. The [branch counts](mark.py) give the unchanged and reversed endpoint scores. Only the unrelated miss branches are affected by refill. Their loss is independent of reversal. The two penalties add. Passive receipt gives $5888/8192$. For more frequent reversals interchange the last command names, which maps the entire class to itself.

**Finite upper certificates.** For a fixed policy the survival law is separately affine in $s,\rho$. Write $a=1/98$, $b=7/72$. The [subset enumeration](boundary.py) gives the following maxima, with each row scored on the same permitted records.

| Environment | Optimal numerator over 8192 |
|---|---:|
| $(0,0)$ | 5909 |
| $(a,0)$ and $(0,b)$ | 5888 |
| $(0,1)$ and $(1/2,0)$ and $(1/2,1)$ | 5888 |
| Unlabelled fair mixture of $(0,0)$ and $(a,b)$ | 5888 |

The last row supplies the critical constraint. An observer cannot optimize the two constituents of this mixture separately. For any one fixed policy with score $p$, its score at $(at,b(1-t))$ equals

$$
(1-t)^2p(0,b)+t^2p(a,0)
+t(1-t)[p(0,0)+p(a,b)].
$$

All three coefficients in this quadratic Bernstein representation are bounded by the passive value, including the average inside the cross term. Thus no policy beats passive anywhere on the sloping boundary. On $\rho=0$ interpolate at $0,a,1/2$, and on $\rho=1$ interpolate at $0,1/2$. For each fixed $s$ interpolate vertically between these edges and any intersection with the sloping boundary. This gives the displayed upper bound everywhere. Randomization cannot improve the unconstrained maximum.

**Minimum expenditure.** At zero drift and refill the least expected debit among optimizers is $21/128$. At $\rho=1/144$ it is $27/128$. On the whole open interval $0<\rho<7/72$ the optimal value is affine. Any fixed optimizer at one interior point must agree on the entire segment since its score is affine and never above the optimum. The debit precedes restoration, so its expectation is unchanged. The minimum charge therefore jumps immediately at positive refill risk and drops to zero at the tie.

## Reproducing the certificate

[The first enumeration](mark.py) assigns a pair of final decoders to the original and debited reserve values and chooses the better expenditure separately for every local first record. [The second](boundary.py) enumerates debit subsets first, pools identical records including the unlabelled mixture, then optimizes the last rule. Each starts with all 327 initial rules. Locations can be separated because no other first outcome can produce the same five-unit record. Marginalize hidden possibilities before maximizing. Both procedures use the same physical cell. The [117 checks](refill.json) and [boundary certificates](debit.json) include zero and full reversal, complete loss of polarity, the critical rates and both sides of the stable tie.
