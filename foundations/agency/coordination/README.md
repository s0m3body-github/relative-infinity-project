# Which inputs can change the same decision?

[Agency](../README.md) · [Earlier two-rail test](../through/relay/math.md) · [Model](model.py) · [Tests](test_model.py) · [Exact counts](results.json) · [Assumptions](inventory.json)

**Two populations answer a three-input parity question correctly 75% of the time at every input.** In one, changing any single input alone reverses the answer every time. In the other there is **no trial** on which all three changes would individually reverse it. Even independently assigning the three inputs cannot tell these populations apart if each controller is used only once.

## What does a correlation tell us?

Use signs. A fair goal $G$ and a fair action $A$ are independent. The returning answer $B$ has conditional law

$$
P(B=b\mid G=g,A=a)=(1+\kappa gab)/2 .
$$

All three pairs are independent. Nevertheless $AB=G$ with probability $(1+\kappa)/2$. An ordinary parity gate with an independent error bit realizes this law. A joint effect is evidence against a specified independence model. Neither quantum theory in general nor the existence of individual quantum events entails that every pair of physical records is independent.

In the [relay](../through/relay/cut.py), hold the goal at home, send the action out and read the returning copy after $2d$ ticks. The gate reverses parity on one of eight equally weighted error settings. A load receives the result one tick later. First latch the original goal and action. Independent switches can replace either value before the computation. The controller reads the two arriving bits. It has no access to the analyst's success flag.

| Connection | Ordinary success | Replace goal | Replace action | Replace both |
|---|---:|---:|---:|---:|
| Live inputs | 7/8 | 7/8 | 7/8 | 7/8 |
| Use old action | 7/8 | 7/8 | 1/2 | 1/2 |
| Use old goal | 7/8 | 1/2 | 7/8 | 1/2 |
| Old action plus advance copy of the change | 7/8 | 7/8 | 7/8 | 7/8 |
| Invert the load after the indicator | 1/8 | 1/8 | 1/8 | 1/8 |

All five have the same ordinary joint distribution of goal, action and indicator. Each pair remains fair under every switch. Giving the old-action controller the difference between the two action bits lets it compensate over a bypass. Score the actual load, protect the switches and check the paths separately. The [recognition task](../aspect/perspective.md) reached the same 1/8 failure through a learned policy. Here the gate is supplied.

## A sharp distinction between two and three inputs

Fix a physical controller and all nuisance values across counterfactual readings. Independently assign a uniform $n$-bit word $x$. Define $D_n$ as the probability that **every** one of its $n$ single-bit neighbours would give an answer different from the answer at $x$. This is the probability of maximal [Boolean sensitivity](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=49). Let $\kappa$ be twice the probability of correct parity minus one. For mixtures of classical response tables independent of the assignment,

$$
D_2\ge\max\{|\kappa|/2,(3|\kappa|-1)/2\},\qquad
D_3\ge\max\{0,2|\kappa|-1\}.
$$

Both bounds are sharp even if the accuracy must be constant across inputs. The upper bound is one throughout. Mix parity with its complement to attain it.

**Proof.** Complement the answer if necessary so the error fraction is $p=(1-|\kappa|)/2$. An error outside the input and its $n$ neighbours cannot affect local sensitivity. With no error in that neighbourhood every single change matters. The union bound gives $D_n\ge1-(n+1)p$. For two inputs, group the 16 tables by their number of errors. At zero or four errors the sensitivity fraction is one. At one or three it is 1/4. At two it is zero. Taking mixtures gives the other segment of the bound. Uniformly translating the error set makes every input equally reliable.

For three inputs put errors at 000 and 111. Each correct vertex neighbours one error. Every error neighbours correct vertices. Thus at every vertex at least one flip preserves the answer. Randomly choose one of the four opposite pairs to fail. This gives $D_3=0$ at $\kappa=1/2$. Mix with its complement or perfect parity to attain both segments. At the same accuracy the two-input minimum is 1/4.

The integer search covered **65,808** tables for two to four inputs. For four inputs the lower envelope passes through $(|\kappa|,D_4)=(0,0),(1/2,0),(3/4,3/8),(1,1)$, with straight segments between. These counts concern alternative physical gate responses given the same hidden conditions. Redrawing the hidden conditions for every intervention changes the question.

## How many readings of one stable controller?

The sharp worst-case number **per sampled controller** needed to identify the population mean from the laws of repeated binary reads is

$$
r=2\lceil n/2\rceil .
$$

This counts queries within a block. Estimating a mean accurately requires many independent blocks. It assumes arbitrary input access, a fixed classical table within each block and no other measurement.

Write $e_y$ for the sign of correctness at $y$. Let $H$ consist of $x$ and its $n$ neighbours. Maximal sensitivity means all signs in $H$ agree. Expanding the two possible unanimous patterns gives the indicator

$$
2^{-n}\sum_{\substack{S\subseteq H\\ |S|\ \mathrm{even}}}\ \prod_{y\in S}e_y .
$$

The largest term uses $r$ queries. Sample a uniform even subset and average its product across blocks. For the converse fix an $r$-element subset of one such neighbourhood. Choose independent fair correctness signs on the cube conditioned on their product over that subset being either +1 or −1. Any adaptive sequence shorter than $r$ leaves at least one constrained sign unread. Its answer law is identical in the two populations. In the expansion only that specific product changes in expectation, with a positive coefficient wherever the subset fits. The population means therefore differ. The checks cover $n=1$ through 8.

The [report experiment](../aspect/reports.md) asks a different question about particular physical mechanisms. Two contacts may separate a specific pair even when four are needed to identify a general population mean. Neither protocol decides whether an input was open given the complete physical past or whether a subject experienced it.

~~~sh
python3 -m unittest foundations.agency.coordination.test_model
python3 -m foundations.agency.coordination.model
~~~
