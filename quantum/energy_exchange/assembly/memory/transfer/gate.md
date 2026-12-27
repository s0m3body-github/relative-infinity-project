# One rule for every crossing

[Question](README.md) · [Plan](protocol.md) · [Classical counts](passage.json) · [Spin matrices](channel.json) · [Order probabilities](geometry.md)

## A bit which initially belongs to no pair

Take five trajectories in a dimensionless line. Free motion determines which local systems meet. At a crossing apply the same exchange-symmetric operation to the internal states of just those two systems. Speeds do not change. Letters identify paths for the calculation. The law never uses them. There is no encoded route, time-dependent gate choice or collision counter inside a particle. A simultaneous triple has no prescribed update. Keep such grid points separate.

The three source spins start in independent fair X eigenstates. Score the parity $H$ of their original negative signs. Equivalently, conditional on $H=h$, the density operator is

$$\rho_h=\tfrac18(I+(-1)^h X_A X_B X_C).$$

Every proper subset has the same maximally mixed state for either parity. Conditioning here just defines the two scored populations. There is no rejected input, entangled source or measurement of the target inside the law. This treatment of classical information in correlations is distinct from masking arbitrary quantum inputs. See [Modi et al.](https://doi.org/10.1103/PhysRevLett.120.230501).

The prescribed crossing operator is

$$G=(R\otimes R)\operatorname{diag}(1,1,1,-1),\qquad R=e^{-i\pi X/4}.$$

It is a Clifford gate. Under forward conjugation, $XI\to-XY$, $ZI\to-YI$ and the interchanged equations also hold. Thus $XX\to ZZ$ and $ZX\to IX$. Each update is invertible. No external measurement occurs. This use of Pauli propagation is standard [stabilizer simulation](https://arxiv.org/abs/quant-ph/0406196). A [separate matrix implementation](channel.py) checks all sixteen signed two-spin products.

Let the first three contacts be AB, AC, BC. The only term containing the bit evolves through

$$XXX\ \longrightarrow\ ZZX\ \longrightarrow\ IZX\ \longrightarrow\ IIX.$$

So C ends in a definite X eigenstate carrying $H$. Even AB together have no remaining dependence on $H$. By relabelling and exchange symmetry this holds in **all six orders** of three different contacts. Whichever trajectory missed the first contact ends with the bit. One may change which body stores the bit by changing motion while keeping spin preparation fixed.

With a uniformly hidden order, a predetermined trajectory succeeds with probability $1/3+(2/3)/2=2/3$. Following the winning trajectory requires access to the geometry. A separate optimality fact applies here. A unitary preserves both entropy conditional on the target and total dimension. The initial state has one bit less entropy than the maximum. If one spin carries the bit perfectly, it must be pure within each conditional state. All remaining spins must therefore be completely mixed and factor from it. A redundant copy would require an additional resource.

## Two more bodies

Give D and E an independent **pair** with matching fair X signs, $\sigma=(I+XX)/4$. Their individual states are maximally mixed. The pair now has an extra known parity. For initial positions and velocities in path order A,B,C,D,E take

$$x=(-8,-7,0,-36,-12),\qquad v=(5,4,1,3,2).$$

This is the registered example boosted by one. The first three contacts occur at $1,2,7/3$. Then CE, CD, ED occur at $12,18,24$. After the first triangle the record travels on C without any transfer circuit. In the second triangle $X_C X_E X_D$ becomes $X_D$. The other target-dependent term $X_C$ becomes $X_C X_D X_E$. Tracing out D kills both. Even the joint state of all three original bodies carries no bit at the end. The role of the extra pair can be seen directly. With $\sigma=I/4$ only the three-spin output term remains.

The fixed observer is a two-state detector at position 39 enabled at time 25. D crosses it then. At that event the detector applies $(I+X)/2\otimes I+(I-X)/2\otimes X$ to the passing spin and its own blank register. It exposes only that register. A spin-only description before this last operation is sufficient for calculating the local distribution. The full five-body simulation uses twelve substeps per unit time so that no prescribed crossing is missed. For interventions the chosen donor is addressed at a known event. Those experiments require additional access.

| Change to the nominal run | Detector correct |
|---|---:|
| Uninterrupted | 1 |
| Reverse C's X bit after localization | 0 |
| Replace C by an independent maximally mixed spin | 1/2 |
| Take an unread copy of C's X bit | 1 |
| Equal-sign pair replaced by independent fair spins | 1/2 |
| Supply opposite receiver signs | 0 |
| Both receivers prepared in positive X eigenstates | 1 |

A fresh known sign or a trusted parity costs preparation. In the [other geometries](geometry.md) the supplied pair correlation can sometimes be eliminated, with a different order of acquisition.

## A classical control at the same contacts

Each trajectory now has two bits $x,z$. Take $x$ to be the X sign and $z$ an independently prepared fair bit. Simultaneously for both participants use

$$x'_i=x_i\oplus z_j,\qquad z'_i=z_i\oplus x'_i.$$

Recover $z_i=z'_i\oplus x'_i$ first, then $x_i=x'_i\oplus z_j$. In the character basis $X=(-1)^x$, $Z=(-1)^z$, $Y=XZ$, this is exactly the unsigned action of the quantum update. The characters are classical functions and can be evaluated jointly. The quantum axes are different observables. The classical model reproduces the nominal one-bit transfers without fresh stochastic choices. [All 1,024 enumerated preparations per control](passage.json) include an extra fair bit unused in some controls. Every inverse restored the full classical spin and detector state.

What if each particle has less space? Exhaust every reversible classical two-body permutation commuting with exchange. With $n$ states the $n$ diagonal pairs permute among themselves. The $m=n(n-1)/2$ unordered unequal pairs permute freely with independent orientations. This gives $n!m!2^m$ laws. For each law, on the three-contact triangle, assign each symbol of the final third particle to its majority target. This optimizes all deterministic decodings of that symbol.

| Local states | Initial encoding per fair sign | Laws | Best reading |
|---:|---|---:|---:|
| 2 | 0 or 1 | 4 | 1/2 |
| 3 | 0 or 1, with 2 spare | 288 | 7/8 |
| 3 | 0 or a fair choice of 1 and 2 | 288 | 59/64 |
| 4 | Sign and fair second bit | explicit example | 1 |

For any perfect independent local encoding with two disjoint nonempty sign supports, choosing one representative from each would give a perfect two-symbol input experiment. The spare-symbol failure excludes this for three states even if probabilities change. Overlapping supports already prevent perfect initial discrimination of parity. This proves a four-state minimum **under the stated classical assumptions**. Extra correlations, changing the gate, allowing a directional rule, noninvertibility or access to multiple final bodies changes the question.

The [enumeration](passage.py) also finds 48 unsigned two-qubit symplectic actions respecting interchange, four with the specified X input and X output. One can choose phases so the Clifford commutes with interchange. Indeed the three nontrivial fixed words XX, YY and ZZ are permuted up to signs whose product is positive, since their operator product is $-I$. A single output Pauli on one side corrects any pair of signs. The resulting gate preserves $(I+XX+YY+ZZ)/2$, the swap operator. Sign calibration on the final spin remains a separate issue.

## Does the receiving particle inherit the whole spin?

At the start of the second triangle put C in an unknown state instead, possibly entangled with an untouched reference. Order the paths C,E,D and use the same three contacts. Backward propagation of observables at D gives

$$X_D\mapsto X_C X_E X_D,\quad Y_D\mapsto-Y_C Z_E Y_D,\quad Z_D\mapsto-Z_C Y_E Z_D.$$

For any independent receiver state $\sigma_{ED}$, the input Bloch components are therefore scaled by $\langle XX\rangle,-\langle ZY\rangle,-\langle YZ\rangle$. Put half a Bell pair on C. The overlap of the final reference and D with that original Bell state is

$$F=\operatorname{Tr}(\sigma_{ED}\Pi),\qquad \Pi=\tfrac14(I+XX-ZY-YZ).$$

The commuting products $XX$ and $-YZ$ multiply to $-ZY$. Their joint positive eigenspace has dimension one. Each single-spin reduction of $\Pi$ is maximally mixed. Hence perfect transmission in this convention **requires exactly this entangled receiver state**. A product state's overlap is at most $1/2$ by the equal Schmidt coefficients. Convexity extends the bound to all separable receivers. This bound is for this order, gate and directly compared axes.

| Fresh state | X correct | Bell overlap | After reversing all gates |
|---|---:|---:|---:|
| Two independent maximally mixed states | 1/2 | 1/4 | 1 |
| Classically matched signs | 1 | 1/2 | 1 |
| $\Pi$ | 1 | 1 | 1 |
| $\Pi$, then an unread X copy at D left outside the reversal | 1 | 1/2 | 1/2 |

The last column measures the original reference with C, after undoing the collisions. An isolated X reading cannot distinguish the last three preparations. Reversing the last two encounters in order while retaining the first and the same $\Pi$ gives X accuracy 1, Bell overlap 1/2 and output pair purity 1/2. All six orders, transfer matrices and interventions are in [the channel record](channel.json).

For the nominal geometry, applying +0.1 radian errors to both the X rotation angle and controlled phase at every crossing gave 0.983245 on the five-body bit and 0.986407 Bell overlap on the three-body channel. A separate Z flip with probability 1/16 on each participant after each crossing gave 0.793091 and 0.878906 respectively. Tilting only the detector by $\alpha$ in the XZ plane gave $(1+\cos\alpha)/2$. These are sensitivity tests with chosen errors, independent of any apparatus calibration.
