# What did the memory comparison actually cost?

[Control law](memory.md) · [Registered third state](clock.md) · [Rotations](keeppointer.json) · [Finite programs](keepthree.json)

Each memory sees one sign per probe. Across operations we count the retained state of the memory element. The source, delivery mechanism, temporary registers, clock, output stochasticity and prescribed controls must be listed separately. Every actor completes both operations correctly.

## One terminal use

Prepare a qubit along $+Z$. On report $z$ rotate around Y by $z\phi$, then measure X at the deadline. The rotation angle here is on the Bloch sphere. For a fixed sign, independent reports and contrast $v$, the correlation between the guess and the hidden sign is
$$
r_n=\operatorname{Im}(\cos\phi+i v\sin\phi)^n.
$$
This follows by multiplying the conditional characteristic functions and reflecting the sign. Use $\phi=\arctan[\tan(\pi/(2n))/v]$ for $n>1,v>0$ and $\pi/2$ for the single read. The accumulated mean phase aligns with X. The length tends to one since $\phi=O(1/n)$ and the loss per step is $O(\phi^2)$. This is a scheduled construction. It does not optimize general quantum controllers.

In the moving case write $u$ for the mean Z component and $r$ for the mean X component times the mask, averaged as a product. Starting at $(u,r)=(1,0)$, rotate using
$$
u'=u\cos\phi-vcr\sin\phi,\qquad
r'=cr\cos\phi+vu\sin\phi.
$$
This follows by conditioning on the old state and using $E[Z_i|M_i]=v M_i$ for the new hint. A separate [density calculation](pointer.py) keeps two unnormalized matrices and sums over every sign transition.

The fixed-horizon idea is familiar from [Aaronson's coin problem notes](https://www.scottaaronson.com/qclec.pdf#page=36). See also [Aaronson and Drucker](https://arxiv.org/abs/1101.5355) and the limitations for an [indefinitely running fixed quantum automaton](https://arxiv.org/abs/1610.03543). We change the angle with the deadline. The settings must be manufactured and the measurement must occur at the scheduled time.

## A classical device with the same record law

A classical unit pointer in the XZ plane can rotate by the same angle and read plus with probability $(1+x)/2$. It also reproduces histories of intermediate X measurements with strength $s$ if a read with result $b$ has the following law and changes the pointer according to
$$
P(b)=(1+bsx)/2,\qquad
(x,z)\mapsto\frac{(x+bs,\sqrt{1-s^2}\,z)}{1+bsx}.
$$
Zero-probability branches can be omitted. This is the normalized update obtained by multiplying a real pure-state density matrix on both sides by the positive square root of $(I+bsX)/2$. Since it maps the unit circle to itself, induction gives equality of the complete record distributions for the specified rotations and reads. It takes an angle, a stochastic readout and a calibrated disturbance law to do this classically. The simulation makes no assertion about all quantum measurements or about joint operations with a new entangled reference.

The check included 143,360 histories of hints, intermediate outcomes and final reads with five probes. The largest residual across this and the rotation checks was below $1.60\times10^{-14}$. A physical angle is a larger resource than a two-valued variable. Rounding the scheduled step at 16 probes to the closest integer position gives zero movement for a 16-position wheel, a 0.684256 correlation at 32 positions and 0.927866 at 48. The last exceeds the prescribed angle's 0.923487. Aligning mean phase need not maximize its projection at finite n. At fixed wheel size the rounded step eventually vanishes. A systematic angular error $\epsilon$ shifts any final angle by at most $n|\epsilon|$ and changes a sine mean by at most that much.

## Reading is a physical intervention

Ignoring the intermediate outcome preserves the X component and multiplies Z by $\sqrt{1-s^2}$. An earlier [failed check](first-read.json) predicted that measuring X perfectly would erase every future correlation. It observed 0.001210370589 in the eight-probe case at $c=0.5,\phi=0.35,v=0.7$. The component along X survives. With a perfect X measurement after every step the exact correlation is
$$
r_n=v\sin\phi\,(c\cos\phi)^{n-1}.
$$
Complete depolarization between steps gives zero for $n>1$. The physical evolution was left unchanged when repairing the test. The [corrected check](test_pointer.py) covers both controls.

At 16 static probes and contrast 0.7 the scheduled correlation falls from 0.923487 to 0.796666 at strength 0.2 and to 0.084195 at strength one when reading every intervening step. A perfect read every fourth step gives 0.278687. Independent 1% depolarization between steps without intermediate reads gives 0.794253.

More generally if a two-dimensional memory must expose a **perfectly readable binary record in a common basis at every boundary**, its two nonempty supports are orthogonal rays. With no other retained system each update gives an ordinary stochastic transition on two states. A complete unselective projective read also reduces the passing state to a mixture in that basis. The [one-bit bound](memory.md) therefore applies. Intermediate outcomes retained in an extra register would change the comparison.

## A third classical state

Partition the first 15 hints into five fixed blocks of three. Remember one of three conditions. The current block is still all plus, this block has failed, or a complete all-plus block already succeeded. Choose plus in the last case and minus otherwise. Ignore hint 16. At constant mask the exact correlation for $L$ blocks of length $k$ is
$$
(1-q^k)^L-(1-p^k)^L,\qquad p=(1+v)/2,\quad q=1-p.
$$
For $0<v<1$ take $L=\lceil(pq)^{-k/2}\rceil$. Then $Lq^k\to0$ and $Lp^k\to\infty$. Three states suffice asymptotically **given an external block schedule**. Growing test blocks and small time-dependent machines have established precedents in [Cover's work](https://isl.stanford.edu/~cover/papers/paper014.pdf) and the [account of Koplowitz's construction](https://isl.stanford.edu/~cover/papers/paper39.pdf#page=8).

For three-step blocks the supplied signal has period three. A direct autonomous realization can retain the phase modulo three for each unresolved state and a single absorbing success state, at most seven joint states. A general deadline still requires a stop signal. For comparison the [untimed counter](three.py) starts in the lower middle state, adds the sign and saturates at either end. Its final interpretation is optimized by comparing the two possible mask-conditioned masses of each position.

| Correlation after 16 reports, $v=0.7$ | Static | $c=0.90$ |
|---|---:|---:|
| Best clocked one-bit program | 0.802292 | 0.754645 |
| Scheduled rotation | 0.923487 | 0.481285 |
| Five all-plus blocks | 0.974683 | 0.469350 |

The static comparison also gave 0.939581 for the four-position saturating counter, 0.997263 for eight positions and 0.998781 with full history. The shift in ranking at $c=0.90$ reflects a mismatch between long accumulation and a changing target. Only the one-bit and full-history rows have been optimized over their entire declared decision classes. The other mechanisms are explicit witnesses.
