# Can a moving target teach a receiver when to use a quantum record?

[Study](README.md) · [Signs and phases](records.md) · [Game plan](play-plan.md) · [Routing plan](target-plan.md) · [Feedback plan](service-plan.md) · [Replay](runs.md)

Here the **310 wiring and the contact order are known**. The receiver has to decide whether to trust a damaged resource in a game. It no longer guesses the source. It knows the channel family and prior, sees its own records and cannot inspect the damage.

## Release two spins without selecting favourable outcomes

At unit speed the mask spins return after 64 ticks. Each meets $d$ fresh marks of Z mean $15/16$ before its Hadamard. Unused slots are inactive. One controlled Z per mark gives visibility $\lambda=(15/16)^d$. The first contact with a flight is at tick 12. The marks are inaccessible. The two paths, degenerate gates, synchronized supplies and stable storage are inputs. In service $d$ is uniform on 1 through 10 and constant within a run. Stress tests use 0 through 14.

For each flight read the seven factors of $Z_R$ and apply X on $L$ when their product is negative. In bits, measuring the partner to be $r$ in $|u,v\rangle$ leaves $|u\oplus r\rangle$ times $(-1)^{rv}/\sqrt2$. The correction exposes the $u$ chain on the released spins. Resolving the seven factors separately refines the parity by spectator outcomes. The phase involving $v$ acts on the independent second chain. This separation depends on the specified contact order.

Measure corrected spin three in Z. If its bit is one, apply Z to spin two. Each of the 16 parity and boundary branches has probability $1/16$, and all give the same pair. The two checks left by this step are XZ and ZX. Their product is YY. Thus

$$
\rho_\lambda=\tfrac14(I+\lambda XZ+\lambda ZX+\lambda^2 YY).
$$

The partial transpose has minimum eigenvalue $(1-2\lambda-\lambda^2)/4$. When it is negative the pair is entangled. When $2\lambda+\lambda^2\le1$ the state is a mixture of $(I+XZ)/4$, $(I+ZX)/4$, $(I+YY)/4$ and white noise with weights $\lambda,\lambda,\lambda^2,1-2\lambda-\lambda^2$. Each term is separable. The exact transition is $\sqrt2-1$.

## The two allowed plays

After all preparation messages arrive, sites receive independent uniform settings $x,y$. Their answers must satisfy $a\oplus b=xy$. Each site commits without access to the other setting or reply. The receiver can use a prior common enable flag.

* Disabled, each answers zero. Any fixed classical response table obeys at most three of four equations because the four left sides XOR to zero and the right sides to one. Shared prewritten instructions independent of the settings obey the same bound. Advance access to the other setting can give perfect success.
* Enabled, A measures X or Z, B measures $(Z+X)/\sqrt2$ or $(Z-X)/\sqrt2$. All outcomes count. The signed correlations are $\lambda/\sqrt2$ on the first three setting pairs and its negative on $(1,1)$. Local probabilities are uniform. The win probability is $p_d=1/2+\lambda/(2\sqrt2)$.

[Every setting and pointer outcome](game.json) was evaluated on the emitted density matrix. Entanglement persists through 13 damaging contacts per return. These settings beat 75% through five contacts. At six the receiver would earn **74.004%** by using an entangled pair. It should prefer the fixed answer if informed of that exposure. At five, the small excess would demand 252,290 independent trials under the conservative midpoint test $\lceil 2\ln(100)/(p_d-0.75)^2\rceil$ for each tail below 1% at the specified alternatives.

At four marks the score is 77.311%. Striking the same marks twice before the turn restores 85.355%. An escaping copy of the mark in the X basis between strikes instead yields 50%. Dropping the corrections, reversing the contact order with unchanged readout, logging the controls completely, freezing them, replacing them or switching to the 312 source each gives 50% in this comparison. Each conclusion is instrument-specific.

A purely classical relay between otherwise independent flights, followed by separate local corrections and no joint entangling gate, cannot prepare a pair that exceeds the classical limit. An existing supply of entanglement across flights or communication during play changes that conclusion. Prewriting the independent input bits to the original source wiring with exactly their specified law still gives the same density operators and all the same scores with the quantum circuit. The causal restriction in the game is essential. There is no test here of when those bits came into existence.

## A two-bit decision after 32 training flights

Use one continuous train. The corrected carrier starts a block in $H|b\rangle$, initially $b=0$. Read X on its next output and Z on the following one. With results $a,c$ the probability and new carrier state are

$$
\Pr(a,c\mid b,d)=\tfrac14[1+(-1)^{a\oplus b\oplus c}\lambda],\qquad H|c\rangle .
$$

Indeed the X result applies a diagonal sign and factor $1/\sqrt2$ to the carrier, the mark multiplies its coherence by $\lambda$, and after the turn the Z read selects one occupation. The next marks cannot affect that diagonal state. This gives independent failure bits of probability $(1-\lambda)/2$ conditional on $d$. A retained previous bit $b$ corrects the phase on the first spin of the game pair. The final Z bit corrects the second. [Block contraction](target.py) verifies both boundaries. This reset of the carrier conditional on Z also allows consecutive games without reinitializing the controls.

For $k$ records use quantum play if the posterior mean of $\lambda$ exceeds $1/\sqrt2$. [Integer likelihood comparisons](policy.py) give the threshold 14 successes at $k=16$. Count failures up to three in two live bits. After three inputs all four counts are reachable and differ on continuations with zero, one or two further failures. Four states suffice and are necessary at a common depth. Retired controls, the separate boundary bit, blanks, output flags and timing are additional resources.

A shuttle covers 14 hops to read seven partner signs and return, with 30 ticks reserved. At the final release plus 30, send the corrected pair and enable to sites at $\pm32$. Settings arrive at plus 100, answers commit at plus 101 and return for scoring at plus 208. The judge toggles a blank if both records arrived and $a\oplus b=xy$. This selects a [reciprocal barrier](../integrate/receiver.py) of height $2/3$ or zero for two unit masses. A striker at speed one supplies the energy. Relative kinetic energy $1/4$ puts only the enabled barrier above threshold, launching its target. At speed 1.8 even that barrier is crossed.

[All 65,536 calibration histories and 262,144 local sign cases](target.json) were checked. One or two ticks per hop permit the trained score. Three force the default 75%. Four miss scoring altogether. Restarting halfway or skipping alternate records gives 75.636%. [Calibration controls](policy.json) show the cost of changing the environment.

| Condition | Expected wins per 100 games |
|---|---:|
| Best fixed play under the prior | 75.2193 |
| Trained, same exposure | 76.3351 |
| Trained, exposure redrawn | 75.1293 |
| Trained, exposure switched to $11-d$ | 73.9352 |
| True exposure supplied | 77.1267 |

The trained score consumes 35 flights for one game, two mask spins, 34 returns with $2d$ active marks each, sixteen updates into two fresh counter bits each and a striker. At equal budgets of $3G$ flights, a fixed 32-flight calibration leaves room for $G-11$ games. If its decision is reused under persistent exposure, its **total** expected wins first exceed $G$ blind plays at $G=753$. This comparison ignores fabrication and timing costs.

## Every game counts

Now use triples from the start. Only a scored physical motion can return a win bit. Keep the third-spin boundary bit for correcting the next pair. A quantum play informs the controller about $d$. The fixed play conveys no such information. Restrict its evidence to the win flag, with no free access to the pointer table, the source, counterfactual replies or the damage. Commit before the next settings. The training objective, uniform prior and finite service length are supplied.

For a prescribed horizon $G$ there is an optimal strategy that never resumes after switching to fixed replies. Any planned fixed plays before another quantum trial can be moved to the end without losing expected wins. Their random outcomes are independent of $d$ and can add only randomization over policies. The live state is therefore the count of quantum wins and the current game index, or a stop flag. A fixed sequence of lookup rows supplies the program. It can count with $\lceil\log_2(G+1)\rceil$ bits plus stop, timing and correction storage. The rows themselves use $G(G+1)/2$ binary decisions in the uncompressed program.

Set $M_{ij}=\sum_d p_d^j(1-p_d)^{i-j}$ for **one ordered history** of $i$ trials and $j$ wins. Let $V$ be four times that mass times expected future wins above permanent fallback. With $V_{Gj}=0$,

$$
V_{ij}=\max(0,\;4M_{i+1,j+1}-3M_{ij}+V_{i+1,j}+V_{i+1,j+1}).
$$

The first two terms inside the sum price the immediate risk. The last two price the future information. Take the positive branch only for a strict improvement. The normalized expected win rate is $3/4+V_{00}/(40G)$. [The compiler](service.py) multiplies all masses by $(4\cdot16^{10})^G$ and compares signs of integer pairs $x+y\sqrt2$ by signs and squared magnitudes. A second calculation propagates probabilities through reachable controller states using the physically read pair and striker. It does not feed a posterior or the true material into the live control.

**First useful sacrifice.** At horizon two, switch to zeros after the first loss. At horizon five, the record win, win, loss is reachable. Playing again gives up 0.00111429 in immediate win probability compared with zeros. Using the result on the final trial raises the two-game expected total by 0.00014287 above stopping now. The first four horizons have no reachable strict sacrifice. At 256 games even after losing the first game, continuing is worth 2.2244 expected future wins above stopping, despite an immediate penalty of 0.00656231.

| Games | Learned from motion | Best immediate choice each time | Feedback from unrelated run |
|---:|---:|---:|---:|
| 1 | 75.2193% | 75.2193% | 75.2193% |
| 5 | 75.3986% | 75.3982% | 75.1501% |
| 32 | 75.7380% | 75.5172% | 75.1369% |
| 256 | 76.3973% | 75.5668% | 75.1201% |

The replacement tape has the same prior law of potential quantum wins, including correlations from one persistent, independently chosen exposure. Its flags bear no relation to the live exposure. Redrawing the actual exposure independently each game gives 75.1177% with the old program. The best blind play gives 75.2193% throughout. At 256 games the informed ceiling within these two strategies is 77.1267%, and expected quantum plays under learning are 140.23. All 768 flights, including those unused after fallback, are charged.

## What must physically arrive

The [service study](service.json) uses the barrier exit time and target velocity, then free motion from the exit position reconstructed by momentum conservation. A launched target crosses position 4 at 4.68635 ticks after entry. A two-tick window sees neither outcome. A ten-tick window discriminates them. The next dispatch follows scoring by $3\cdot64+30-208=14$ ticks. A detector at 4 can return its latched result over four unit hops after that ten-tick window, leaving no further delay at the minimum period. The control update is ideal. At 256 games, missing all positive flags drops the score to 75.0043%. Longer empty travel at periods 128 and 256 leaves the four-mark score at 77.311%. Repeating the damaging region over that extra travel gives 71.097% and 62.589%.

These are expectations from conditional quantum evolution, finite signal schedules, a computed collision and an ideal decision circuit. The online study composes verified blocks and propagates branch weights. It assumes separated storage and answer lanes for overlapping games, fresh strikers and targets, a nondisturbing downstream latch, a supplied control table, perfect clocks and free gate operations. It does not integrate a single microscopic Hamiltonian for the decision logic, physical reset, transmission and material. Learning here means that a retained consequence changes which measurement affects the next action. No subjective property follows from that definition.
