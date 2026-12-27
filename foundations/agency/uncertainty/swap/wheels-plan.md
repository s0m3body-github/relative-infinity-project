# Can we spend a private choice without wasting a wiring?

27 December 2026 UTC. This follow-up uses the completed [challenge counts](quiz.json). The rule taking a power of two at each round missed its 1% deadline at two clean 19-site blocks by a small margin. Keep the same menus, contracts and false-positive requirement. Take one uniform private register of size $L=128$, hiding it from the receiver. Also try $L=100$ for a false-positive allowance of exactly 1%. Test 16 and 256 as controls.

Use the successive menu sizes as radices. Send the remainder, carry the quotient. Accept only if every observed label matched its challenge and the final quotient is zero. Retain the successful setting history for audit. Predict that a detector which cannot see any current setting before committing its reply can pass with probability at most $1/L$, even choosing the next first word from the past. It must not know the hidden register, and the complete verifier including the final test is trusted. The choice need not be uniform after conditioning on earlier replies.

For menu sizes $K_i$ on independent uniform source words, predict the optimal conditional success probability in this menu protocol
$$
\min(1,\prod_i K_i/L).
$$
Allow an isolated detector to prepare arbitrary initial words and any allowed response for the chosen transcript. Exclude side routes. Prove the bound and check an adaptive response game, leaked digit and missing final check. With seven bits predict that two **clean** 19-site blocks now suffice at 1% miss. Test whether the damage-tolerant test can do the same, preserving a failed prediction if it cannot. Enumerate small mixed settings. Audit the original local decoder on a finite sample. No new claim of physical independence or new fundamental law.
