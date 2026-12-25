# AI-internal review — Binary observations with a hidden half turn

*Blinded mathematical analysis. Original paper-and-pencil derivation.*

## 1. Hypotheses

Let \(X=(X_1,\ldots,X_N)\) consist of independent fair signs, with \(N\ge1\). Let \(H\) denote the complete observable history, including retained records, timing, omissions and late arrivals.

Assume that simultaneous reversal of the source signs and half-turn rotation of every relevant hidden state preserves both the observation rule and the probability law of the experiment. In particular,

\[
\mathcal L(H\mid X=x)=\mathcal L(H\mid X=-x).
\tag{1}
\]

An independent fair initial orientation and symmetric noise suffice when the stated physical transformation preserves the dynamics.

All information quantities below are in bits.

## 2. Sharp theorem

Under (1), the following bounds hold.

| Quantity | Sharp bound |
|---|---:|
| Probability of correctly identifying any individual sign | \(1/2\) |
| Expected number of correctly identified signs | \(N/2\) |
| Information about any individual sign | \(0\) |
| Information about the complete sequence | \(N-1\) |
| Probability of recovering the complete sequence exactly | \(1/2\) |
| Probability of recovering the sequence up to simultaneous reversal | \(1\) |

**Proof.** Introduce the absolute sign and relative coordinates

\[
S=X_1,\qquad
R=(X_1X_2,\ldots,X_1X_N).
\]

The transformation \(X\leftrightarrow(S,R)\) is bijective. The prior makes \(S\) and \(R\) independent and uniform. Reversal changes \(S\) alone. Equation (1) therefore gives

\[
P(S=s\mid R,H)=\tfrac12.
\]

Consequently,

\[
H(X\mid H)=1+H(R\mid H),
\]

and hence

\[
\boxed{I(X;H)=I(R;H)\le N-1.}
\]

Every posterior assigns equal probability to \(x\) and \(-x\). Thus every individual sign remains fair, and the optimal whole-sequence success probability is

\[
P_{\rm guess}(X\mid H)
=\tfrac12 P_{\rm guess}(R\mid H)
\le\tfrac12.
\]

Linearity of expectation gives the expected number of correct signs. ∎

Both sequence bounds attain equality precisely when the history determines all relative coordinates almost surely. An ideal persistent reference recording

\[
Y_i=BX_i,\qquad P(B=\pm1)=\tfrac12,
\]

with \(B\) independent of \(X\), realizes equality.

## 3. What remains observable

Every reversal-invariant function of the signs factors through \(R\). Examples include pairwise agreement, transition locations and products of an even number of signs.

Every binary function satisfying \(f(-x)=-f(x)\) remains conditionally fair. This includes odd-order products.

These conclusions survive arbitrary observable postselection, including selection by arrival time or successful detection, and access to the entire subsequent history.

For any estimated word \(\widehat X\), its conditional Hamming-distance distribution is symmetric:

\[
P(d_H(X,\widehat X)=k\mid H)
=
P(d_H(X,\widehat X)=N-k\mid H).
\]

In particular, the probability of getting a strict majority correct cannot exceed \(1/2\). Errors can be perfectly correlated.

## 4. Minimal calibration

Two uses suffice for the smallest nontrivial relative observation, \(X_1X_2\).

Once all relative coordinates are available, the remaining calibration problem is exactly one binary decision. Revealing one genuine source sign resolves the entire sequence. One bit of additional information is necessary for certain recovery because the residual entropy is one bit.

A known pilot occupying one of \(N\) uses permits \(N-1\) unknown payload signs under the ideal persistent-reference model.

If the calibration sign is independently reversed with probability \(p\le1/2\), perfect relative records give

\[
P_{\rm guess}(X\mid H,\text{calibration})=1-p,
\qquad
I(X;H,\text{calibration})=N-h_2(p),
\]

where \(h_2\) is binary entropy. A calibration error reverses the entire reconstructed word.

Unlabelled independent fair source signs cannot supply this missing absolute calibration through repetition.

## 5. Multiple orientations

### Independently reversible segments

Suppose a known partition contains \(K\) nonempty segments, and reversal of any selection of segments independently preserves the full experiment.

Each posterior orbit then contains \(2^K\) equiprobable words. The same proof gives

\[
I(X;H)\le N-K,\qquad
P_{\rm guess}(X\mid H)\le2^{-K}.
\]

Both are sharp when every within-segment relative sign is recorded. Exact recovery then requires \(K\) calibration bits, achievable with one known sign per segment.

Independent initialization alone does not establish these symmetries. A retained comparison between successive references can link their orientations and remove some independent ambiguities.

### Changing hidden orientation

Consider the specific statistical model

\[
Y_i=B_iX_i,
\]

where the orientation process \(B\) is independent of \(X\), and \(Y\) is the entire record. Since the uniform source makes \(Y\) independent of \(B\),

\[
H(X\mid Y)=H(B),\qquad
I(X;Y)=N-H(B),
\]

\[
P_{\rm guess}(X\mid Y)=\max_b P(B=b).
\]

For a fair initial orientation and independent switch probability \(q\) between successive uses,

\[
I(X;Y)=(N-1)[1-h_2(q)],
\]

\[
P_{\rm guess}(X\mid Y)
=\tfrac12[\max(q,1-q)]^{N-1}.
\]

The global reversal symmetry remains exact for every \(q\). The additional information loss depends on the switching law. Deterministic alternation is as informative as a fixed orientation. Independent fair orientations erase all sequence information.

## 6. Probabilistic and bounded record errors

**Probabilistic errors.** Suppose each of \(N-1\) relative comparisons has error probability at most \(p\). The probability of any comparison error is at most \((N-1)p\), without an independence assumption. With independent errors of probability \(p\), exact relative recovery by direct reconstruction succeeds with probability

\[
(1-p)^{N-1}.
\]

A single erroneous adjacent comparison can reverse an entire reconstructed suffix.

**Worst-case bounded errors.** For two ideal records separated by distance \(d\) in a normed record space, additive errors bounded by \(\varepsilon\) permit guaranteed discrimination when

\[
2\varepsilon<d.
\]

At equality the midpoint is already ambiguous. More generally, guaranteed recovery requires disjoint admissible record sets for distinct target classes.

For angular records whose ideal relative phases are \(0\) and \(\pi\), individual angular errors bounded by \(\varepsilon\) produce relative errors of at most \(2\varepsilon\). Guaranteed pairwise discrimination therefore holds for

\[
\varepsilon<\pi/4.
\]

The boundary is sharp for independently admissible angular perturbations.

Neither error treatment removes an exact absolute reversal ambiguity. A bounded error supplies a guarantee about record separation. A probability of failure requires a probability law.

## 7. Cautionary counterexamples

- **Marginal blindness can coexist with complete relative knowledge.** The persistent-reference example has zero individual information and \(N-1\) bits of sequence information.
- **Symmetry supplies no positive information guarantee.** A constant history satisfies (1) and conveys nothing.
- **A fair orientation marginal is insufficient.** For \(N=2\), take \(B=X_1X_2\). Then \(B\) is fair, yet \(Y=(X_2,X_1)\) reveals both signs. The joint preparation violates the required symmetry.
- **Flags can carry the missing information.** A sign-dependent omission rule can reveal absolute signs even when every reported numerical value is symmetric. Equation (1) must cover the flags themselves.
- **Small physical perturbations need not imply small statistical information.** An arbitrarily small orientation-dependent displacement measured with unlimited precision can distinguish two otherwise identical records perfectly.

## Boundary of the result

The exact symmetry establishes an irreducible one-bit ambiguity for a common hidden half turn. It does not establish that the apparatus actually records the other \(N-1\) bits. Achieving that limit requires a physical mechanism that preserves and exposes relative orientation across uses. Additional losses require separate assumptions about memory, dynamics, calibration and measurement errors.
