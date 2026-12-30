# Can an intervention tell when the randomness was supplied?

[Limits on sources](README.md) · [Executable construction](sealed.py) · [Adverse controls](test_sealed.py) · [Exact enumeration](sealed.json)

**One concealed preparation can match a fresh source under every allowed adaptive policy.** This is a result about access. It leaves open whether the physical world contains such a preparation. Limiting the store, reading it, or forcing it to rewind changes the experiment.

## Sealed-tape theorem

Fix a finite classical experiment. Specify its physical state, transition kernels, causal connections, input ports and accessible outputs, including timing, waste and any memories an observer can interrogate. At each random transition the device uses the state and inputs available there and a fresh independent uniform variate. Correlations carried by earlier state or shared inputs stay in the model. The same construction works for a finite distribution by placing its outcomes in intervals of the stated lengths.

Allow any policy based on accessible history, including cooperating observers, randomized challenges, interventions on the specified ports, adaptive repeats and early stopping. Its private draws are independent of future source innovations. Assume there is room for a hidden store at each required site, independent of the preparation and challenges, with no side effects on the specified outputs. The policy cannot inspect, copy or rewind the unused store. An ordinary reset consumes new positions on the next use.

**Claim.** There is one distribution of tapes, chosen before the policy runs, such that replacing fresh draws with the next stored variates leaves the joint law of every accessible transcript unchanged for every allowed policy. Conditional on the entire tape the source's response to given inputs is deterministic.

**Proof.** Couple the experiments with the same initial ordinary state and the same observer draws. Supply the live innovations in order from the very sequence sampled in advance for the second experiment. At each site the next unused variate has the required fresh law conditional on the past. Equal ordinary states and histories give equal challenges. Equal challenges and innovations give equal next ordinary states and records. Induction includes the stopping decision. For any rejection event the two probabilities coincide. **Power equals actual size** for this matched pair. The construction uses the standard [randomization of a probability kernel](https://doi.org/10.1007/978-1-4757-4015-8) (Kallenberg, second edition, Lemma 3.22).

Storing the answers to one fixed sequence of questions would fail on a new question. Store the innovations and evaluate the transition on the actual inputs. Retain the original causal locations. For example, a global sampler for a [four-station distribution](../../present/answers/records.md) supplies no local hidden-variable construction. Neither a short pseudorandom program nor a finite exact encoding of arbitrary real probabilities follows. The proof makes no claim about cloning an unknown quantum state. Assigning experience to an unchanged physical history is a [separate interpretive step](../aspect/README.md).

## How small can the initial uniform store be?

Restrict to a single finite respondent with rational answer probabilities $K(y\mid h,a)$ for history $h$ and the question $a$ just received. Give it deterministic memory of the transcript, unrestricted deterministic computation and a single independent seed uniform on $N$ labels. Charge only the seed cardinality. The task is to reproduce the **observable controlled process**. There is no requirement to preserve the original internal implementation.

Set $w(\varnothing)=1$ and $w(hay)=w(h)K(y\mid h,a)$. These are probabilities along commanded paths, with no factor for how often a question is asked. Then the smallest possible seed alphabet is

$$N_*=\operatorname{lcm}_{h}\operatorname{denominator}(w(h))$$

using reduced fractions for all reachable prefixes. A fixed supply of $k$ fair bits suffices exactly when $N_*$ divides $2^k$.

* **Necessity.** Fix the questions along any one path. Its occurrence must select exactly $Nw(h)$ initial labels, an integer. This holds for every prefix.
* **Sufficiency.** At a prefix keep the index of the seed within the $N_*w(h)$ compatible labels. On receiving $a$, partition them into consecutive blocks of sizes $N_*w(hay)$. Emit the block's answer and keep the index within that block. Different possible next questions may reuse the same labels. The actual question chooses the partition. This realizes every adaptive policy with one initial distribution.

**A one-third transition can cost only two fair bits in total.** First answer 1 with probability $1/4$. After 1, copy the new question. After 0, answer 1 with probability $1/3$ or $2/3$ according to that question. Three of the four labels reach the latter gate, enough for either split. Change only the first probability to $1/2$ and the minimum becomes six uniform labels. No fixed finite fair-bit allocation then works exactly. Variable-length sampling is a different resource.

## Checks and boundaries

We compared the seed construction against direct path probabilities for 1,296 two-step laws under all eight deterministic binary question policies and six three-step feedback laws under all 128 policies. The live and sealed fair sources both show agreement probability $1/2$ on two emissions. Rewinding the same slot instead gives 1. A tap exposing the first ticket predicts the sealed output perfectly, while an independent ticket predicts the live one only half the time. These controls violate named premises. A [resource bound](record.md) gives another way for a specific deterministic proposal to fail.

~~~sh
python3 -m unittest foundations.agency.uncertainty.test_sealed
python3 -m foundations.agency.uncertainty.sealed
~~~
