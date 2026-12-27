# Can an observer learn when to trust a quantum record?

[The hidden sign sources](../integrate/README.md) · [Derivation](records.md) · [Game and feedback](play.md) · [Trials and reproduction](runs.md) · [Physical assumptions](inventory.json)

**Two sources give exactly the same random sign record for as long as an observer cares to watch. Keeping the physical outputs instead lets a different receiver identify the source with 99.22% accuracy after four flights.** A second experiment asks whether an observer can learn from the motion it causes when using that resource is worthwhile.

## What survives a perfect record of the signs?

A flight releases spins and repair records. One known source uses 310 independent bits per flight, the other 312. Give each equal prior probability. Two additional spins circulate out of sight, each time acting on one output qubit. Measuring both ordinary signs on every flight gives independent fair bits with either source. No statistical analysis of those signs can improve on guessing. The control spins can still leave a phase relation **between** flights.

| Flights | All ordinary signs recorded | Coherent outputs, one critical site isolated | Coherent outputs, joint access |
|---:|---:|---:|---:|
| 1 | 50% | 50% | 50% |
| 2 | 50% | 75% | 87.5% |
| 3 | 50% | 93.75% | 96.875% |
| 4 | 50% | 96.875% | 99.21875% |
| 5 | 50% | 96.875% | 99.80469% |

These are [optimal model probabilities](records.md) with ideal storage. Isolated sites can exchange classical messages and store their own outputs coherently. Even the order of the two contacts, invisible to the ordinary instrument, can be identified with 99.61% accuracy in four flights when the 310 source is known. A fresh pair of controls at each visit destroys the effect. The [older independent noise model](records.md#a-separate-extension-of-the-earlier-independent-noise-bound) has a different limit, now certified through 32 flights.

## Can the apparatus learn from the consequences?

Keep the 310 source. Conceal how many damaging contacts the circulating spins suffer. Two separated players can use a released pair or both answer zero in a [binary game](play.md). A collision after their replies meet launches a target on success. Its motion teaches the next choice. At five games there is already a history where it pays to take a worse immediate chance because the resulting observation is useful on the final game.

| Controller over 256 games | Expected success |
|---|---:|
| Best fixed policy under the prior | 75.2193% |
| Best immediate choice given earlier outcomes | 75.5668% |
| Optimize total wins using returned motion | **76.3973%** |
| Same program, independent replay of motion flags | 75.1201% |
| Actual disturbance disclosed in advance | 77.1267% |

The replay preserves the prior distribution of potential feedback records but breaks their connection to the live apparatus. The benefit comes from a persistent condition and timely observations of its consequences. An objective, clock, material schedule and policy memory were supplied. The probabilities are calculated expectations. There is no laboratory result, derivation of subjectivity or claim of priority.

**What this says about an embedded random generator.** A classical source of the signs prepared in advance with exactly the specified joint distribution still works with the quantum circuit. A classical list of local answers prepared independently of the later settings cannot win more than 75% under the stated separation. The distinction concerns what physical operations connect successive outputs and which questions remain available. It cannot settle whether uncertainty is fundamental.

**Next experiment.** Reading the seven partner signs releases one chain and consumes access to the other. Try a coherent decoding that retains both. Can the second chain supply calibration while the first plays on the same flights? Charge the extra contacts, storage and return time. Change the hidden disturbance during service and compare with a prewritten source that has the same access.
