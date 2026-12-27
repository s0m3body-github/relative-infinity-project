# What can two terminals reveal about their surroundings?

[Study](README.md) · [First protocol](protocol.md) · [Site dynamics](wire.py) · [Controller](learn.py)

## One local laboratory

Two co-located ports are joined by a path of $n=2d$ edges, or each faces its own length-$d$ arm ending in a clamped zero. The ends are distinct even though the observer has access to both. The unobserved part of the path may already be active. A bit travels at most one edge per tick. The topology, the clock and the terminal rule are given to the world builder. Only local input, local memory and any specified preparation or request reach the controller.

Interior sites use one of two binary laws. The second retains an old layer.

$$
x_i(t+1)=x_{i-1}(t)\oplus x_{i+1}(t)\oplus b x_i(t-1),\qquad b=0,1.
$$

At tick $t$ the raw pair is $r=(x_1(t-1),x_{n-1}(t-1))$. The observer sets $u=(x_0(t),x_n(t))$. Both earlier boundary drives are zero. With $b=1$ the same interior equation recovers the preceding layer given the drives. [Toffoli and Margolus, ``6.2 and 14.2](https://people.csail.mit.edu/nhm/cam-book.pdf#page=154) give the general reversible construction. The controller can overwrite a bit, so a reversible interior alone supplies no closed energy or information budget.

## A connection hidden forever under one readout

If the observer sees only the XOR of the two raw bits, fold the line by putting $z_i=x_i\oplus x_{n-i}$ for $1\le i<d$. The folded end is zero because the centre appears twice. The entrance is the XOR of both drives. These are precisely the folded equations for two disconnected arms, for either law. Match the folded initial layers, for instance by removing the centre site from the path. Induction now couples **every** adaptive policy under the same local preparation and any common randomness. It sees the same records forever even if it can drive the terminals separately. Independent fair hidden layers also give identical folded distributions.

With separate receivers but equal drives, quiet preparations remain mirror symmetric and the path centre stays zero. Asymmetric emission and split reception together distinguish quiet preparations at tick $n$. Before then no causal walk visiting the altered centre can return. At $n$ there is exactly one shortest walk through the path from the driven side to the opposite receiver. The old rule also has that first arrival. A separate control drives an active exterior with no output connection. At this interface it agrees with an empty exterior regardless of the waiting time.

## Separating the drive from the reply

Take $b=1$. At each end construct two local signals

$$
I(t)=r(t)\oplus u(t-2),\qquad O(t)=u(t)\oplus r(t).
$$

For example $x_i(t)\oplus x_{i+1}(t-1)=x_{i-1}(t-1)\oplus x_i(t-2)$ for interior updates. Reverse indices for the other direction. These identities transport a paired-site quantity exactly one edge per tick. A clamped endpoint reflects it, equivalently extend that arm by reflection about the zero site. Thus, for the identity permutation on arms and exchange of sides on a through path,

$$
I(t)=P_g O(t-n),\qquad t\ge n .
$$

This change of variables is related to the travelling components of [Smith's finite difference waveguide](https://arxiv.org/abs/physics/0407032). The binary identity here follows by substitution. It applies for arbitrary causal drives. With two earlier drive pairs in memory, the observer sets $u=r\oplus p$ to put precisely its local pilot $p$ on the outgoing channel. After one flight the incoming signal depends only on the pilots. Raw levels can still fluctuate. Omitting feedback leaves later echoes, and dropping the old layer invalidates the clean transmission identity.

## What initial activity can imitate

Write $a_i=x_i(0)$ and $b_i=x_i(-1)$, with $b_0=b_n=0$. Transport up to the initial layers gives

$$
I_L(0)=b_1,\qquad I_L(j)=a_j\oplus b_{j-1},\quad 1\le j<n.
$$

Reverse the indices for the right side. **No choice of probes can change this prefix.** Conversely $r(t)$ follows from the prefix and earlier local drives. In an arm use its own mirrored extension. For any prescribed finite prefix take $d$ longer than that prefix. Set each first old cell from sample zero and successively choose current cells on each side from the displayed equation. Both geometries realize the prefix, with no reset or knowledge of future private probes. This construction needs only a finite world per prescribed word.

For a given $n$, XOR all even samples on each side and repeat for odd samples, through tick $n-1$. On a path the two sides agree in each parity because the current and old sums cover the same cells. On either separate arm both XORs vanish by reflection and the zero midpoint. These are **all** the constraints.

* Through path. For a zero word, $a_j=b_{j-1}=b_{j+1}$, so $b_0=b_1=0$ forces every bit to vanish. The map is linear and injective with $2n-2$ input bits and two independent constraints on $2n$ output bits.
* Arms. Each mirrored arm with zero reading on its own side has zero reading on both sides of its extension. Apply the same injectivity argument separately. There are $2n-4$ free bits and four constraints.

Any prefix of length at most $n-2$ extends by choosing one sample of each remaining parity. Later partial words need exactly the checks whose parity classes have already finished. This also supplies a preparation algorithm for the [finite trials](marker.py).

Independent fair starting bits give a uniform distribution on each image. The arm image has one quarter the size of the path image and lies inside it. With equal prior probabilities and known length, choose arms if the two individual parity tests vanish and through otherwise. This attains $1/2+(1/2)(3/4)=7/8$. The pooled channel has rank $n-2$ for either geometry and gives chance success. This is inference from a specified prior. Quiet starts leave the pre-arrival histories tied.

## Using a record and trusting it

Send $(1,0)$ once, then zero. Store the right bit of the last nonzero arrival. At tick $n$ the true return sets this bit to zero for arms or one for through. It never changes again. The observer needs no length register for this task. Later a local request isolates the latch and supplies a fresh payload. Route it from the right for arms or from the left for through. It reaches the right terminal either way. Inverting the latch delivers it to the left. The bench chooses a sufficiently late request and verifies delivery. This is a causal use of the stored bit.

The local observer cannot issue a universally sound finite completion signal. Any proposed stopping prefix can occur on a longer opposite geometry. This distinction between eventual stabilization and recognizing completion parallels [Gold's identification in the limit](https://homepages.math.uic.edu/~lreyzin/papers/gold67.pdf). A [separate bound](waiting.md) covers a permitted probability of error.

## One faulty reading

With an even cap $N$, emit persistent left pilots. Let one arbitrary pair substitution add an XOR error $e$ at one tick $s$. After the feedback gate it changes only the stored observation. Before the gate it changes both the observation and the outgoing symbol, hence changes the observation again by $P_g e$ at $s+n$. At that later tick the gate absorbs the return. There is no third error. Because $n\ge4$, bitwise majority at $N,N+1,N+2$ always works.

No adaptive policy guarantees an earlier answer for this fault model. Take two quiet worlds of length $N$. Observed histories can agree through $N-1$. At $N$ substitute the other world's raw value in the first world if needed. At $N+1$ substitute the first world's value in the second. All local choices remain coupled and neither disturbance has had time to propagate back. Each world needs at most one fault. This argument also works for a fault solely on the received stream. The guarantee concerns the decision, without assuming later transmissions are immune to the error.
