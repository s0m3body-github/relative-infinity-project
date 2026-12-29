# Can an actuator be calibrated across many unknown interfaces?

29 December 2026 UTC. [The two-side experiment](motorpick.json) found that reading the less certain side attained every free optimum through twelve slots. [The first paid grid](motorcost.json) found no strict gain over a controller that schedules by reserves and availability alone. Retain the failed initial fixed-route check. These next claims go beyond those tests.

## A chain of references

Take $K$ consecutive contacts between frames of unknown sign. Fix the input orientation. The last orientation is the actuator's. Draw the other orientations, including the last, independently and fairly once. The receiver can request one edge comparison per slot. The readout returns the product of adjacent orientations through the existing independent replacement channel of reliability $c$. Return probability $r$ is independent. All edges have equal cost, latency and availability. No bypass or raw orientation access. Local comparisons, a selector reaching any edge within one slot and free subsequent storage are supplied.

Predict that always reading an edge with the smallest absolute sign margin is optimal at **every finite deadline** for guessing the actuator sign under these assumptions. Try to prove it by commuting the two edge updates and retaining boundary terms at ties. Check the unrestricted recursion at every reachable sorted margin state through depth 16 for 2, 3, 4, 6, 8 and 12 edges, the earlier five reliabilities and both availabilities. Check initial states against the earlier two-side results. Look for failure with unequal reliability.

For fixed $0<c<1$ and fixed positive $r$, predict a transition from chance to certainty as the number of slots passes the following multiples of $K\ln K$. These are asymptotic comparisons with a fixed relative slack on either side.

* With full observation, coefficient $1/[rc\ln((1+c)/(1-c))]$.
* If only the occurrence of a reply may influence later acquisition, coefficient $1/[r I]$, with $I=-\ln(1-c^2)/2$.
* For a completely fixed schedule, coefficient $1/[-\ln(1-r+r\sqrt{1-c^2})]$.

Check the resource implications without treating finite runs as an asymptotic proof. At perfect availability use 2, 4, 8, 16, 32, 64, 128 and 256 edges and reliabilities 1/4, 1/2, 3/4 and 7/8. Compare a certified sufficient horizon for a simple adaptive rule against a necessary horizon for any fixed schedule at target 90 percent. Use exact tail or moment bounds. Keep overlap and failure to separate.

## Where did the paid advantage go?

In the earlier finite body give the pickup a separately supplied power source as a control, holding the two reserve shocks, waiting slots, station mortality and delivery costs fixed. Charge it one external unit on every attempted reading. Predict that an advantage from selecting the side by sign should return where a receiver can survive five encounters. Determine on the original paid grid whether the limitation was a lack of five affordable successes, the cost of using them, or the absence of an informative decision. Replay the charged policies from actual tickets including (8,8), three slots. Test independent replacement of a receiver's reference history, and evaluate a change to the terminal traversal rule. Count every start and all power supplies.
