# Can a receiver learn when to trust its controls?

[Mathematics](math.md) · [Calculations and reproduction](runs.md) · [Assumptions](inventory.json) · [Earlier selection controls](../reliance/README.md)

A receiver has one lifetime to deliver a locked answer. It can wait for a resource pulse or steer it. A wrong command can kill it. Its wiring either stays fixed or resets independently at every station. The receiver starts with equal odds for those possibilities. It must decide whether to test, wait or act from local consequences.

**The best way to identify the wiring law can be a poor way to choose a safe action.** We also found a timing test that distinguishes unreliable memory from a changing environment, even when every record from two adjacent tests agrees in distribution.

## What a test can buy

A disposable actuator lets the receiver try a command and see whether the test load dies. The receiver itself still faces the ordinary passive risk. Each test uses up a station, a prepared load, a pulse and three transport units. A timeout reports failure. No training population supplies answers.

| Information or equipment | Earliest deadline at which a policy beats waiting |
|---|---:|
| Told at birth that the sign stays fixed | 12 rounds |
| Unknown law, no spare | 23 rounds |
| Unknown law, one spare | 13 rounds |
| Unknown law, two spares | 9 rounds |
| Unknown law, up to six calibration loads followed by a fresh sign | 18 rounds |

These are different contracts. In the first four, evidence about the current sign can carry over. The last row deliberately destroys that advantage. At the end of calibration, draw a new fair sign, keeping the producer. The receiver can use only what it learned about **how signs change**. The [likelihood bound](math.md#learning-the-law-after-the-sign-is-replaced) excludes a gain through 17 total rounds even with more calibration loads under this single-changeover rule.

With a 20-round deadline, calibration in this last setting gives the following [survival probabilities](lastlaw.json). The receiver can change which command it tests after each observation.

| Policy | Survival among qualifying receivers |
|---|---:|
| No calibration | 6.92088% |
| Best fixed number of tests from zero through six | 7.19965% |
| Stop according to the test results, up to six | 7.23506% |

The adaptive policy spends about **3.03 test loads** on average, including receivers that die early. It releases survivors for deployment after two to six tests. If fitting the equipment itself poses a one-time independent risk above 4.34%, this advantage over no calibration disappears. The preparations and reliable timeouts remain assumptions.

## The wrong bit to remember

Give the receiver exactly two calibration tests and 18 deployment stations. A live movement means the test actuator survived **and** its diagnostic moved. A closed gate is separately visible.

| Information from each test | Best accuracy naming the producer | Survival gain over waiting |
|---|---:|---:|
| Load lived or died | $10593/16384$ | 0 |
| Live movement or no live movement | $35169/65536$ | $3.542\times10^{-6}$ |
| Full result | $10593/16384$ | $3.542\times10^{-6}$ |

The rare history of two live movements under like commands raises the probability of a fixed sign law to $2/3$. The [required probability](signmix.json) is about 0.665958. Pooling live movements with live misses prevents the receiver from recognizing this history. A sensor with lower overall classification accuracy preserves it. This small gain amounts to about $2.62\times10^{-8}$ more correct deliveries per birth. The first eligibility event has probability $9/1024$ and a locked answer is correct with probability $121/144$.

Now keep the **second** sensor complete and restrict memory between the tests. Of all 128 deterministic binary programs, none maximizes both scores. Remembering death is optimal for naming the producer. Remembering a live movement is optimal for acting. Three states suffice for both. A symmetric write error of about 0.12233% removes the strict gain for every binary code. This conflict appeared at 18 deployment rounds only among the eight tested deadlines. [Codes and adverse controls](bituse.json)

## Is it my memory or the world?

Compare two faulty calibration instruments. In one, a stored symbol is occasionally replaced by an independent one with the same marginal frequencies. In the other, memory works perfectly but the wiring can change between tests. Choose the two error rates to match adjacent tests. The entire two-test distribution then agrees, including adaptive second commands.

Keep two tests, one idle slot and 18 deployment stations. Move the idle slot from before both tests to **between** them. A stored symbol in the first system suffers no further damage. The second system has another opportunity to reverse. Now the two records differ statistically.

At the [registered setting](lag-plan.md) the interrupted tests justify voluntary risk only under the memory fault. Its advantage is about $1.15\times10^{-6}$ among eligible receivers. Using the same controller when the fault is in the wiring loses about $7.84\times10^{-7}$ against waiting. [Timing test and alternate calculation](lagproof.json)

## Limits and next step

The model supplies the goal, the two candidate laws, their prior probabilities, station resets, and a controller designed offline. It demonstrates learning from local evidence within one lifetime. The policy designer already understands the apparatus. The receiver does not invent the laws it tests. Predetermined private tickets also reproduce the observations. These results leave subjective experience and the fundamental origin of uncertainty open.

The next test is to hide **which component is unreliable**. Let the receiver choose its own spacing, pay for every idle slot, and keep the first decision frozen until the result arrives. Can it afford to distinguish an external change from a failed memory?
