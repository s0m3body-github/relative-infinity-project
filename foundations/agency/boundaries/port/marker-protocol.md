# Can we get by with a shorter private preparation?

27 December 2026. Follow-up to the [stopping experiment](watch-protocol.md) after the sixteen-pattern failure. This time give the observer a known even cap $H$ and impose one common maximum verification delay $L-1$ after the actual flight. The hidden layers are arbitrary and fixed independently of a uniform private string of $b$ bits. No additional private inputs. Require risk at most $1/r$ separately on each exterior, $r>2$. Count an early wrong claim, a late decision and no decision as failures. Investigate both a binary announcement and a joint geometry and length declaration.

Use the least $L$ with $4^L\ge256rH$. Set $D=2\lceil L/2\rceil$, $A=\lfloor(H-4)/D\rfloor$, $J=\lfloor(H-4)/(D+2)\rfloor$. Predict for $H\ge32$, $4\le r\le64$ in the tested range,

$$
\lceil\log_2(rJ)\rceil \le b_{\min}\le\lceil\log_2(rA)\rceil .
$$

Try to prove both inequalities. The lower bound should survive arbitrary deterministic feedback conditional on the seed. Compare to the [non-overlapping code literature](https://arxiv.org/abs/1303.1026) for the upper construction. Start with a run of $k$ double pulses, $4^k\ge4L$, then a left pulse, then a suffix avoiding that run and ending in a pair other than a double pulse. Accept either orientation of the selected word at the first allowable delay. Test proper overlaps across **all** selected words and both orientations.

Predict that a single adverse exterior can force exactly $A$ seed failures out of $2^b$ for this receiver. Reuse it with one fewer private bit and expect risk strictly above target. Keep the same pilot length. Exchange orientations, reconstruct actual site preparations, include flight shorter than the message and compare scalar and parallel trials. Test caps 32 through 1,024 at risks 1/4, 1/16 and 1/64. Report cases where the bit bounds still differ. The cost is private preparation alone. Charge local clock, public rule, workspace, comparator complexity and sterile instruments separately.
