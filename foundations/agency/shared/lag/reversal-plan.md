# Can an observer learn exactly half of an unknown law?

29 December 2026 UTC. This is a new prediction after the [unknown-lag tests](challenge.md). Those trials gave 5, 6, 7 and 9 rounds for the four candidates at bounds 2 through 5. The bit and frame searches gave minima 9 and 10. Keep those comparisons fixed.

Use all sixteen aligned gates and a fixed delay in $1,\ldots,D$, with $D\ge2$ and no timing tag.

1. Predict that a finite adaptive controller can always determine the **delayed output function**, independently of the unobserved timing. Before each new round retain every gate and delay consistent with the earlier commands and replies. After $D$ clean inputs, maximize the number of candidate pairs with different right functions predicting different right replies. Use 00, 01 or 10, taking the numerically first tie. Predict a worst-case bound of $D+1+\lfloor\log_{3/2}(96D^2)\rfloor$. Conversely any two gates with the same right function remain confusable for different lags. This would give the maximal exactly recoverable property. Enumerate the controller through at least $D=5$.
2. Exchange which arm is delayed and recharge the line. Permit a different unknown positive delay in this phase. Keep the gates unchanged. Predict that the two acquired records suffice to correct either output on every subsequent command, including an unseen duration and disturbance. Include identical sealed sources, loss of a record and disconnected copy controls. This is two physical interventions.
3. For any predetermined input sequence of length $T\ge D$, two different lags $d,e$ should have exactly $2^{d+e}$ common transcripts for any choice of gates. At fair independent emissions the total variation should be $1-2^{\max(d,e)-T}$. Compare direct histograms. Look for an exponentially accurate fixed protocol even when certainty is impossible.
4. Challenge the previous ten-round frame protection with actual corruptions. Retain the nine-round adverse control. A whole frame error can corrupt two successive comparisons. Distinguish the effect of corrupting the source before fanout.

All guarantees concern a finite controller supplied with the menu of mechanisms and a known upper bound on the delay. The proof must survive a change from open emissions to any complete ticket sequence in its domain. Statistical claims additionally require the specified distribution.
