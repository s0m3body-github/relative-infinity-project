# A failed bound for the larger source class

The [plan](plan.md) predicted 3 for incomplete tables under conditional no signalling. The first enumeration returned 14 in quarter units while the no-signalling branch of the original floor still used 3. The tests at the quantum maximum and the no-signalling maximum could not catch this. The collector's empty flags do not resolve that discrepancy.

A parity box outputs a fair A and B = A xor XY. Let the left table give the three-input parity except on one input at the second setting. Its two coefficients are 1 and 3/4. The right table passes the wire. The score is 7/2. Keep the failed prediction. Recheck direct sums and the intervening score of 15/4 in the [test](test_witness.py). The corrected no-signalling line starts at 7/2. The quantum calculation is unchanged.

In the later budget run the test assumed that 10% exceptional trials make a target of 2.7 impossible. Giving those trials score four raises the null edge to 2.65. The calculation correctly returned 262,144 trials on the stated grid. The corrected test keeps that number and checks impossibility at 15%. The sample design and all comparison calculations are unchanged.

## Later checks on the shared instrument

The first exact comparison stored rational endpoints as numerator/denominator strings. One test tried to parse these directly as floating-point decimals. The corrected test reads fractions and compares them to 5/2 exactly. The underlying integer bounds did not change.

The first deadline sweep rejected any negative calibration factor and stopped. The controller acts on a wrong sign more than half the time when all 32 signs reverse and only eight links are rechecked. Its probability of a correct sign is 0.248380. The [corrected calculation](delay.py) keeps the sign and reverses the order of the interval endpoints when necessary. The [test](test_delay.py) requires a negative score. Giving the controller an extra inversion after seeing the answer would change the experiment.
