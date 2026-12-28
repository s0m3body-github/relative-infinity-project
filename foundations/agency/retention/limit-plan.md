# Can we close the gaps between delays and between wiring calibrations?

28 December 2026 UTC. This extension follows the [short switching challenge](damage-plan.md). The 351 sampled comparisons found no gain. At one flip in sixteen per contact the observed static advantage lasted at most three contacts. Test the following stronger prediction over **every** $z\in[0,1]$ and **every** nonnegative integer delay, still excluding paid probes and other memory.

For zero through three contacts find the complete optimal static score as a function of z. Verify the optimum with switching at every endpoint of every linear segment. Because the selected event has constant mass, a fixed controller's score is affine in z. Endpoint equality suffices by convexity. Retain any counterexample.

For longer waits, decompose one contact into identity with weight $7/8$ and uniform randomization inside a pair with weight $1/8$. Two or more randomizations can do no better than the reserved three-state optimum. Conditional on at most one randomization in t slots the channel is a mixture of single-pairing channels with net flip $t/(2(7+t))$. At four slots this is $2/11$, slightly above the observed $41/226$ static cutoff for matched wiring. Test equality to reserved storage at every corner of the reserved optimum, including the endpoints. Also test whether $41/226$ is the sharp worst static cutoff. If these tests succeed, longer delays cannot improve on reserved storage under any reversible schedule in this model.

Keep hidden error events inaccessible, the arriving bit protected and the returned bit unavailable. No claim is made for different channels or a powered refresh mechanism.
