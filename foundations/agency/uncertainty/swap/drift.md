# An unknown clock offset can hide a complete exchange

[Question](README.md) · [Plan and prediction](beyond-plan.md) · [Wire search and returned histories](orbitshift.json) · [Adaptive challenge](challenge.md)

## A control that reverses the design advice

Use $m$ binary slots in a ring. The observer retains the first word $x$. In the second round the pattern has advanced by $s$ sites, where $R$ denotes one cyclic step. Compare a detector repeating its own stored pattern, $R^s x$, with a source sending $\pi R^s x$ through a physical permutation. This is a new preparation law. One common displacement ties the units together. The observer knows $\pi$ but never receives $s$ or the identity of the generator.

With uniform slip and $\pi=R$, **every record has exactly the same probability under the two hypotheses**. The design is a full cycle, optimal in the [independent experiment](cycles.md). Its signal now disappears entirely into uncertainty about the origin. Even with unrestricted rather than uniform unknown slip, the two sets of possible readings coincide.

Try five sites. Let the first word have two adjacent ones. A detector can rotate them but cannot separate them. Route slot $i$ to $2i$ modulo five. The two ones now have a gap between them, independent of how far the pattern drifted. A retained relative arrangement can reveal what no comparison to a nominal phase would guarantee.

## Exact error and best possible distinction

For a fixed $x$, let $O(x)$ be its set of rotations. With independent uniform first words and offsets, the conditional second word is uniform on $O(x)$ or on $\pi O(x)$, even for shorter periods. The conditional overlap is $|O(x)\cap\pi O(x)|/|O(x)|$. Average by writing $z=R^s x$, itself uniform. The optimal error under equal priors is
$$
\frac{1}{2^{m+1}}\#\{z:\pi z\in O(z)\}.
$$

Any permutation leaves two constant patterns unchanged and sends a single exceptional site to some other site. Thus at least $2m+2$ patterns contribute for $m\ge3$. When $m$ is prime take a permutation $i\mapsto ai$ whose nonzero slots form one cycle. The [code](orbitshift.py) checks this property for each ring used here. If the image of a pattern is a rotation of it, the pattern is invariant under $i\mapsto ai-s$ for some $s$. This affine map has one fixed site and is conjugate by translation to the chosen multiplication. A preserved word is therefore constant on the other $m-1$ sites. This proves equality and separates every other word for **all** slips, with no distribution needed for the latter conclusion.

At 19 sites the selected schedule doubles the index. Only 40 words out of 524,288 are ambiguous. An equal-prior decision that tosses a fair coin on those words errs with probability $20/524288$. Calling uncertainty an abstention instead costs 40 words. A permanently uniform source offers no discrimination at any length. This calculation tests two restricted physical routes. An unrestricted prearranged detector can store the entire transformed output.

### Communication and faults

The [simulator](orbitshift_study.py) compiles each wire into layers of disjoint adjacent swaps on a line. Each layer moves information at most one position. Doubling on 19 slots uses 45 swaps in 19 scheduled layers. The first pattern must be buffered. The controller needs an ordering of sites, the implemented switch settings and the returned records. The simulation includes the local permutation, its inverse and a mathematical decoder. Transport to a single controller, computation of the wiring, external synchronization, retention errors, energy and reset are additional costs. The offset is a relative slip of the pattern, not a drift of every clock driving the local gates.

The two possible sets of ideal returns are rotation orbits for this wiring since $\pi R^s=R^{as}\pi$. Their minimum Hamming distance is
$$
D(x)=\min_j d_H(x,R^j\pi x).
$$
A trusted first word and up to $f$ bit errors in the second permit guaranteed distinction precisely when $D(x)>2f$. Necessity follows by splitting the differing coordinates between two allowed corruptions. In particular at $D=2$ one error can make a pair ambiguous. The sites inferred from the first reading must themselves be trustworthy.

| 19-slot minimum distance | 0 | 2 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|
| Rotation only | 40 | 9,576 | 167,694 | 333,450 | 13,528 |
| Allow either handedness | 116 | 16,416 | 249,090 | 252,738 | 5,928 |

With a reflection allowed, include the reversed return and all its rotations in calculating the minimum. The table counts words, without assigning a probability to damage or to the handedness. Every wiring through eight sites was compared. At sizes 2 through 8 the respective minimum ambiguous counts are 4, 8, 12, 12, 20, 16 and 28. For 5, 7, 11, 13, 17 and 19 sites, all input words passed the local delivery, inverse and translation tests. The literal two-set decoder used every slip for every word through 13 sites and a prescribed subset on the two larger rings. [Next experiment with detector feedback](challenge.md)
