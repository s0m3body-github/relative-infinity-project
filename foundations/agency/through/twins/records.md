# Can we tell whether the very same alternatives came back?

[Overview](README.md) · [Registered control](silent.md) · [Clocked comparison](twinroute.json) · [Two tags](twinmark.json)

The observer has three different questions. Did a particular signal change what the controller did? How much does the next action tell us about the original signal? How many possibilities were still open before that signal was produced? The following experiment gives different answers.

## One apparatus

Local requests $x,y$ leave two actors at tick zero. They go outward for $h$ ticks to their respective gates. At tick $h$ the gates measure a pair prepared in $(|00\rangle+|11\rangle)/\sqrt2$. Use $Z,X$ on the first side and $(Z+X)/\sqrt2,(Z-X)/\sqrt2$ on the second. Encode each sign as a bit $A,B$ with one meaning minus. The joint law is

$$
P(a,b|x,y)=\tfrac14[1+(-1)^{a+b+xy}/\sqrt2].
$$

This is ordinary quantum mechanics with stipulated measurements and classical messages. A counterfactual change of input selects a different physical action. There is no operation copying an unknown spin state. The reference circuit propagates only bits.

At tick $2h$ a reply reaches each actor, which can read its own inbox. The actor toggles that cell of a pair of initially zero cells, then the other. The first visits $R,W$ are recorded. The final AND is always one. The order and its retained effects are the observables of interest. For actor spacing $d$ links, a collector in the middle needs up to $\lceil d/2\rceil$ transmission ticks after the first visit register is ready. In the illustrated schedule $h=2,d=8$, inboxes are sampled at tick four and the joint comparison is possible at tick nine. The [calculation](route.py) uses deterministic delays and exact event probabilities. It has no Hamiltonian for the wires, energy supply or erasure.

Use the visiting-order score $S=\sum_{xy}(-1)^{xy} E[(-1)^{R+W}|x,y]$. Each input pair gets equal weight. Information is mutual information in bits, conditional on the settings, with the fresh disturbances averaged out. The score is a population quantity.

| What reaches the actors | S | Information about A in R | Information about (A,B) in (R,W) |
|---|---:|---:|---:|
| Original pair | $2\sqrt2$ | 1 | 1.600876 |
| Same fresh fair flip on both wires | $2\sqrt2$ | 0 | 0.600876 |
| Two independent fair flips | 0 | 0 | 0 |
| New independent pair, same settings | $2\sqrt2$ | 0 | 0 |
| Redundant unperturbed copy | $2\sqrt2$ | 1 | 1.600876 |
| Independent fair replay | 0 | 0 | 0 |

All single visits are fair. The live, shared flip, substituted and bypassed cases have **identical final visit distributions for every setting**. Each completes the task on every run.

The common disturbance is a supplied second resource. For example, two local Z measurements on an independent entangled pair can produce the same fresh fair bit $M$. Then $R=A\oplus M,\ W=B\oplus M$. The local channel averaged over $M$ forgets the input, while the parity survives exactly. Its entropy is $h_2((1-1/\sqrt2)/2)$. Given the parity, either orientation is equally probable and the fresh mask destroys that last bit of joint information. Conditional on $M$ the local information is again one bit. This distinction matters when specifying the complete preceding world. A pre-existing mask belongs in that conditioning if it was already fixed.

Yet **flipping only the signal with the mask held fixed changes every first visit on that side**. Functional sensitivity can be maximal at zero observational information. A new independent pair instead ignores the old bits entirely.

With a shared flip of probability $p$ the score remains unchanged. Two independent flips of that same marginal probability multiply it by $(1-2p)^2$. Classifying errors solely by a separate error rate for each component misses this distinction.

## Time and counterexamples

A hidden program can preselect a fair orientation and a Bernoulli mismatch with probability $(1-1/\sqrt2)/2$. Give the second site the first setting as well as its own and let it apply the parity $xy$ plus that mismatch. This reproduces the joint law, including a live relay, but its responses conditional on the program use a remote setting. A preloaded world with this extra channel has zero fresh choices. The equal marginals cannot exclude it.

In a separate speed control both sites start with the same fair sign. The first actor can use $xy$ to flip its order only once a message carrying $y$ arrives. We explicitly allow an arrival at the sampling tick. The score changes from two to four at $d\le 2h$, reached in 10 of 32 timing configurations. Even if the initial source readouts are isolated, a later decision may be inside the other setting's causal future. Delayed comparison is safe only when the committed records can no longer be changed.

The [older replay counterexample](../feedback/path.md) was rechecked. A disturbance to the recorded inbox still changes five visits on the severed path and twenty on the live one in that window. Here the separated experiment is reset after each trial. The two controls have different histories.

## Intervene without reading the spins

[Registered before testing](tagged.md) · [Calculation](mark.py)

Insert independent fair tags $J,K$ as flips on the actual signal wires after emission. The actor receives only the modified wire. Send separate copies of the tag settings to the comparison station after the visits commit. Preserve all trials. Compute

$$S_{\rm tag}=\sum_{xy}(-1)^{xy}E[(-1)^{R+J+W+K}|x,y].$$

| Mechanism | Ordinary score with tags installed | Score after decoding |
|---|---:|---:|
| Live or common flip | 0 | $2\sqrt2$ |
| Independent fair disturbances | 0 | 0 |
| Replacement or untagged bypass | $2\sqrt2$ | 0 |
| Independent replay | 0 | 0 |
| New pair with both tag settings leaked to it | 0 | $2\sqrt2$ |

There is a simpler intervention when ordinary scores differ. Even without decoding, fresh flips wash out the live signal but leave a substituted pair untouched. The decoded test prices how much simultaneous dependence is required. Supplying the tags to the replacement allows it to imitate a working path with both original wires disconnected.

## What does the intervention bound?

For a fixed setting, gate preparation and other causes, the local order is a binary function of its wire. It is constant, identity or inversion. Averaging the signed order times the local tag over that fair tag annihilates either constant. Identity or inversion returns the original sign up to a fixed sign. With insulated independent tags at the two sites the product survives only when both gates use their wire. Define $D$ as the uniform mean fraction of settings and preparations on which both functions switch. Then

$$|S_{\rm tag}|\le4D.$$

This first bound does not require the initial source to be quantum. It requires the intervention to enter only through the specified wires, no side copy or interference between interventions, and that other causes can be held fixed independently of the tags. A zero score cannot exclude a path because signed effects can cancel.

For the stronger bound assume both local gate programs exist before the settings, independent of the settings, and that the emitted pair is quantum conditional on those programs. In a particular program each gate uses 0, 1 or 2 of its settings. Thus joint coverage is 0, 1/4, 1/2 or 1. At full coverage the signs are local relabellings, so the score cannot exceed $2\sqrt2$. At partial coverage at most two correlators survive, so their sum has magnitude at most two. Averaging and taking the upper concave envelope gives

$$
|S_{\rm tag}|\le F(D)=\min\{4D,\ 2+(4\sqrt2-4)(D-1/2)\}.
$$

Zero coverage, a deterministic source covering one row perfectly and a fully covered optimal pair attain the three corners. Mixtures with a prior program label fill both lines. The computation integrated all four tags for every starting bit pair on all 256 pairs of local response programs. Respectively 112, 64, 64 and 16 programs had the four coverages. Maximizing over the relative angle of the source axes reproduced the four ceilings $0,1,2,2\sqrt2$. The numerical angle grid includes both parallel and orthogonal axes. The proof covers other angles.

**At the quantum maximum the two paths must both be sensitive on every setting almost surely under these assumptions.** The common flip shows why this need not imply any local mutual information about the earlier outcome when the mask is hidden. The additional conditional quantum assumption does real work. Under the general bound alone one gets only $D\ge1/\sqrt2$ at that score.

The tags use supplied independent randomness and protected records. An observer can test an operational sensitivity without proving that the original inputs were open given the entire universe. See [the price of finite accuracy](design.md) and [the separate information bounds](information.md).
