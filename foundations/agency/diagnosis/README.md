# How much evidence should a receiver keep?

[Derivation](math.md) · [Calculations, failures and reproduction](runs.md) · [Assumptions](inventory.json) · [Earlier calibration experiment](../calibration/README.md)

**One bit can preserve everything useful for deciding now and lose information needed as soon as somebody else might report later.** The exact cost of that possibility and the value of paying for it are very different in this model.

## One observation, two explanations

A receiver tests a control that may reverse its commands. It sees four possible results from a disposable actuator, a closed gate, a live miss, a live movement or a timeout. It has to work out whether its evidence is unreliable because its own memory is failing or because the control changes. The test load can die. The receiver separately faces a one-in-eight risk of death each round.

Two different experiments give different answers.

* **An external change that persists.** Calibrate the rates so two consecutive readings look identical under either explanation. A pause between tests can reveal the difference statistically. At equal prior odds, putting a third test into the pause changes confidence without improving the best binary diagnosis. A fourth slot allows a strict gain from interior observations. [Histories](faultpath.json) · [Adverse comparison](faultorder.json)
* **A temporary change at each contact.** Replacing a recorded outcome by a sample from its ordinary marginal can exactly mimic temporarily refreshing the actuator polarity. No number of ordinary one-write observations can separate these particular alternatives, even with adaptive commands. Write one raw event into two independently fallible stores instead. A mismatch establishes an internal fault under this contract. At 99.8% retention this gives 50.1390% correct identification against 50% for two fresh observations. A common error before the split destroys the gain. [Copy test](faultcopy.json)

### Would a receiver pay to investigate?

In the first experiment, for the original delivery task adjacent tests always suffice. The receiver can use the stronger evidence about the producer immediately. To give diagnosis a consequence, supply a single device to protect either the storage or the transmission of a locked answer. Let the receiver choose its placement. Credit only correct deliveries.

With 18 deployment stations, two tests and one mandatory idle slot at 99.8% retention, the optimal controller tests again immediately after a live movement. After a live miss or timeout it waits a slot. The gain over the best fixed timing is just $1.80\times10^{-8}$ correct deliveries per eligible receiver. Letting it spend that idle slot on deployment instead removes the timing advantage at this setting. [Timing, installation and opportunity cost](faulttime.json)

## Four numbers behind the fault

We next removed advance knowledge of four rates. The unknowns are the fraction of lives with persistent wiring, its correlation across boundaries, the reliability of the applied polarity, and the reliability of each independent write. Four cohorts return parity bits after different contact schedules. The **four exact population means** identify all four positive parameters in the stated model. One lifetime does not supply these means. A mixture of two correlation rates fails a reserved lag check. A shared error ahead of the split remains inseparable from a change outside. [Inverse and challenges](faultrates.json)

### A test of continuity

Consider two possible worlds, initially equally likely. The first has a 75% persistent fraction with 40% applied-sign retention. The second has an 18.75% persistent fraction with 80% retention. Both have boundary correlation 7/8 within the persistent population and independent write retention 499/500. Neither the receiver nor the decoder gets the world label.

The worlds agree on **every history of three distinct tests or fewer**, even with duplicate writes. With four consecutive positive commands the optimal single-receiver decision simply counts the parity of timeouts. Even favours the second world. Accuracy among survivors is 50.3758%. A running one-bit cell attains the full four-symbol result. Counting live movements instead retains one sixteenth of the distinguishing contrast.

Now erase the first four-letter record, keeping only a message. Later independent receivers may supply full reports from the same world. The following are sharp minima for preserving the best final identification probability in this example.

| Later reports possible | First messages needed | Fixed-length bits | States occupied after 0, 1, 2, 3, 4 symbols in a working controller |
|---:|---:|---:|---|
| 0 | 2 | 1 | 1, 2, 2, 2, 2 |
| 1 | 17 | 5 | 1, 4, 9, 21, 17 |
| 2 | 25 | 5 | 1, 4, 9, 22, 25 |
| 3 | 39 | 6 | 1, 4, 10, 28, 39 |
| 4 or more | 43 | 6 | 1, 4, 10, 28, 43 |

The proof gives a distinguishing continuation for every pair of incompatible messages. The 256 raw words have 43 different likelihood ratios. Once those ratios must all be kept, further reports cannot increase the cost of **this first message**. Later computation, the clock and the storage of incoming reports are separate resources. [Certificates](faultfuture.json) · [Longer continuations](faultlimit.json) · [Executable tables](faultcell.json)

**How much does exactness buy?** Even a tiny positive chance of one independent second report requires the 17 messages for exact performance. If the second receiver must pass the original qualification and survival gates, keeping the best binary message instead costs only about **3.84 correct decisions per billion started pairs**. A 1.49-in-a-million additional chance of losing the full archive at setup would already outweigh that advantage. Those are calculated expectations. No billion-pair sampling run is required.

## Interpretation and next test

These are conditional results in a finite classical model. Priors, objectives, calibrated contact laws, reliable timing and offline controller design are supplied. Predetermined tickets reproduce the contact observations. The tests locate particular faults given specified hardware access. They leave the fundamental origin of uncertainty and subjective experience open.

Next let the receiver decide whether to maintain, discard or transfer its evidence when retaining it competes with the resources needed to stay alive. Include a shared failure that can damage both the archive and the later witness. The assumption of conditional independence did substantial work here.
