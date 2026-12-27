# Can an instrument create the evidence it is looking for?

[Overview](README.md) · [Receiver forecast](protocol.md) · [Relay challenge](bridge-plan.md) · [Memory proof](memory.md) · [Acting and learning](choice.md)

## Two monitors of the same disturbance

Keep the [specified 310-bit source](../circulation/records.md), its two circulating controls and the order Z then X on one output spin $L$. Use three successive outputs per game on a continuous train. The two sign bits $u,v$ name the states $X_L^u Z_L^v|\Phi^+\rangle$ on $L$ and the partner encoded in the other 89 sites. The outgoing streams in this basis are two paths of controlled phases, with a final unreleased occupation traced on each. A new pair of controls or complete separate logs would remove this resource.

We change what the two controls meet on a return. Each has $d$ damaging contacts with initially fresh marks of Z mean $f$. Exactly $s$ marks are struck by both, once per control. Each strike is a controlled Z. Tracing a struck mark is equivalent to drawing its Z sign once and applying that phase to each control that struck it. This follows by expanding the unitary in orthogonal mark projectors. Thus the effective error signs $U,V$ on one leg obey

$$
E[U]=E[V]=\lambda=f^d,\qquad E[UV]=c=f^{2(d-s)},\qquad
\Pr(U=a,V=b)=\tfrac14[1+(a+b)\lambda+ab c].
$$

For no private contacts set $c=1$ even at $f=0$. Each individual path is insensitive to $s$. The full sign history in the original basis is uniform. The joint phase information changes. Separate marks cost $2d$ preparations against $2d-s$ active preparations for shared marks. To hide the configuration allow inactive supplies and equal journey times. Each leg has its own new marks. Reusing the same mark across legs is outside this calculation.

[Full three-flight contractions](pair.json) build the mark overlaps from the two control occupations, propagate all returning density blocks and keep every detector outcome. A second calculation using prewritten mark signs reproduces the observations. These alternatives agree at the output ports. Intercepting the marks or coherently undoing a contact changes the allowed experiment.

## How to get both readings

Choose local axes so that $P$ reads Z at sites 0 through 7 and $Q$ reads X at 0 through 89. These are names for the original Pauli letters, including Y where required. Site 0 carries $L$. Write $Z_R$ for the product on 1 through 7 and $X_R$ for the product on 1 through 89. At each flight shuttle $L$ past the seven partners as target of seven controlled X gates, each partner controlling in its local Z basis. The net operation is the controlled X from $Z_R$. In the reduced two-qubit model it maps the output to

$$
|u\rangle_L\otimes H|v\rangle_R .
$$

This costs coherent transport over 14 hops, seven gates per flight and a return to the hub. The 82 remaining sites need only local X readings. No coherent trip along the entire 89-hop path is required.

Let positions 1, 2 and 3 label the current flights and 0 the preceding boundary. Read both decoded boundary spins in the bit basis, meaning $Z_L,X_R$ after the shuttle. Initialize the first preceding boundary with positive signs. The previous and new $u$ bits control Z frame corrections on the first and second released spins. The new boundary occupation collapses each carrier to a known basis state before its turn. Its own phase no longer matters. This allows adjacent triples on the same train.

The two companion checks in the post-shuttle axes are

$$
B_1=X_{R,0} Z_{R,1}X_{R,2},\qquad
B_2=X_{R,1} Z_{R,2}X_{R,3}.
$$

Within each of seven helper sites, jointly read $Z_1 X_2$ and $X_1 Z_2$ using two local basis changes on both sides of a controlled phase. The extra sites supply only individual signs. [Site verification](route.py) pulls these products and the two game checks back through the ordered gates on all 90 positions. The three-flight calculation checks the equivalent partner readout on the encoded pair. The two implementations use ideal gates. They do not simulate $270$ physical qubits as a dense matrix.

For each of the first two legs $i$ the observed $B_i$ is the sign $V_i$. Before using those signs the released pair has XZ and ZX correlations $U_1,U_2$ conditional on the errors. Applying Z on the corresponding released spin for each negative report changes these to $U_1V_1,U_2V_2$. With means $a,b$ after averaging over independent legs the pair has state

$$
\tfrac14(I+aXZ+bZX+abYY).
$$

For the old [two-setting game](../circulation/play.md), success is $1/2+(a+b)/(4\sqrt2)$. The table uses $d=4,f=15/16$.

| Shared marks | Ignore signs | Correct first | Correct both |
|---:|---:|---:|---:|
| 0 | 77.311% | 74.204% | 71.097% |
| 2 | 77.311% | 77.311% | 77.311% |
| 4 | 77.311% | 81.333% | 85.355% |

For $0<f<1$ correction helps precisely when more than half the marks are shared. At $f=0$ and all marks shared, either uncorrected path is completely dephased. Full correction still reaches 85.355%. The receiver can use a sign about the noise even when the sign alone is perfectly unpredictable.

## Who supplies the entanglement?

A trap in interpreting that last score is the joint measurement of flights 1 and 2 at the helper sites. It can transfer entanglement from within the separate outputs to the two players. At zero shared-mark visibility a [two-bit classical memory](memory.md) and quantum preparations within individual flights reproduce the **entire released state**. That same joint receiver works with them. A high score alone does not establish a quantum link between flights.

For a stricter test remove every quantum gate between flights. Obtain $B_1$ alone from separate measurements. Send its sign before questions and correct only the first spin. Use the same boundary flags and no selection of outcomes. One spin per flight goes to its respective player. At A measure X or Z. At B measure $(c Z\pm\lambda X)/\sqrt{c^2+\lambda^2}$ with the tilt calibrated in advance. If both coefficients vanish use Z. From the two correlations the score is

$$
p_{\rm sep\ gates}=\tfrac12+\tfrac14\sqrt{c^2+\lambda^2}.
$$

This maximizes the score over this family of tilts. For $c=1$ every positive $\lambda$ beats the local 75% ceiling, and zero gives equality. A purely classical bridge with arbitrary conditional quantum preparations within each flight cannot beat this ceiling under the restricted readout, independent settings and no communication during play. Each term in a separable mixture stays separable under the local processing and messages before the settings. Sign prewriting combined with the coherent carrier still works. A copy of the remote setting invalidates the comparison.

There is also a linear check on identically prepared trials. On each side of the first-flight cut, the restrictions of $A_1B_1$ and $A_2$ anticommute. Here $A_1,A_2$ are the XZ and ZX checks with boundary factors included. Their two local means have squared norm at most one by squaring any normalized linear combination of the two operators. Cauchy–Schwarz for a product across the cut and convexity for a mixture give $|\langle A_1B_1\rangle|+|\langle A_2\rangle|\le1$. This model gives $|c|+|\lambda|$. In particular an unsuccessful game can still leave an entanglement witness. Independent marks with $\lambda=0.75$ give such an example.

The tilted advantage can be tiny. At $\lambda=0.01,c=1$ it yields 75.00125%. The [fixed midpoint test](bridge.json) would require a conservative 58,949,125,663 independent games to bound each error by 1% at the two stated alternatives. This is a sufficient sample count under calibrated assumptions. It is not a detection report.

## The last signal takes a different path

Each triple takes 192 ticks. Relative to the third release, the hub dispatches at 30, the sites at $-32,+32$ receive private settings at 100 and commit at 101. Replies meet at 208 for the [unit-mass collision](../circulation/play.md). Maintain separate lanes for overlapped triples and parity accumulation. The last distant letter of $B_1$ comes from position 89 at tick $-64$. With one tick per hop the hub has it at 25. For $B_2$ the last one leaves at zero. Via the hub it reaches the second player at 121, too late. Routing directly to $+32$ delivers it at 57. The first player can also get its required signs by 57. Neither player needs the other's setting.

[Timed readout and motion](route.json) give 67.678% through the hub and 85.355% by direct delivery at $\lambda=0,c=1$. At two ticks per hop the released pair still arrives, both corrections miss and the enabled score is 50%. At three ticks the apparatus defaults to zeros for 75%. At four the replies miss the collision. A speed 1.8 striker crosses even the raised barrier without launching the target. For service, the first sign may influence the decision to play at dispatch. The second may correct the second player but arrives too late to select the joint policy for that game.

An interior check uses 164 long-only signs from two outputs. Independent flips of probability $\epsilon$ per reading reduce its mean by $(1-2\epsilon)^{164}$. With fully common marks and direct routing, 0.1% gives 75.460% and 0.2% gives 68.323%. These are single-game marginals. A reused faulty boundary can correlate consecutive games, so the [learning calculations](choice.md) use ideal signs. Signals, parity operations, local storage, calibrated axes and the two different routing layouts are supplied. A common Hamiltonian for the detector, finite gate power and physical resets remains open.
