# Can identical sites establish a boundary?

[Study](README.md) · [Plan](ring-plan.md) · [Update](ring.py) · [All formation and damage trials](ring.json) · [What the sites learn](extent.md)

A region will mean the sites reachable from one another by ordinary payloads while the present shutters are held. No component map is an input. An external intervention measures the reach. The [next test](extent.md) asks what the sites can work out internally. Neither criterion asserts that every physical influence stops at a working boundary.

## One rule everywhere

Each site has two ports and two claim bits initially clear. Each epoch has enough time for a choice, an outward word, a reply and an update. All sites act concurrently.

1. With no claim, try each port independently with probability one half. With a claim, keep precisely the claimed offers. This preference for preserving a working link is supplied.
2. On each offered port a local source emits a private $b$-bit word. The opposite socket returns the incident word if it is offering too. An idle socket instead supplies an independent uniform word. The return gate only has local information. No site reads the remote offer.
3. Retain the claim on an offered port exactly when the return matches the retained emission. Otherwise clear it. A two-way offer always succeeds. A unilateral offer survives with probability $c=2^{-b}$ per comparison in the independent case.
4. The retained gates control actual data traffic. A signal leaves only through a held local shutter and is accepted only through a held receiving shutter. Holding a unilateral claim cannot create a payload link.

Choices, probes and imitations use separate local draws in the ideal law. For numerical reproducibility independent trials are represented by deterministic arrays from a specified generator. The arrays never serve as a site identifier. The rule contains neither a count of the sites nor any group goal or preferred size. It does contain an elementary site, two neighbours, an active echo, a substitute, a common clock, storage and a reason to maintain a confirmed contact. Collective structure can be investigated under those assumptions.

## How to verify a component

On copies of the resulting state, put a single pulse at each possible origin in turn. At a local update retain a pulse or accept one from either enabled neighbour. In $n-1$ ticks on $n$ sites every destination reachable by the frozen links has received the pulse. The verifier packs the separate interventions in bit planes. A separate path walk checks the result. None of the reachability labels, source indices or verification horizon enters the formation law.

The initial epoch is particularly simple. The $2n$ offers are independent. Every edge needs its two facing offers, so every set of edges is possible and the mean count is $n/4$. The simulations exhaust every initial offer pattern at sizes 4, 6 and 8. At size eight the 65,536 patterns realize all 256 link masks. Returning a matching substitute on every silent side or rejecting all unilateral contacts gives identical **initial working links**. The different memories matter on later searches.

## What persists indefinitely?

A reciprocal link makes both endpoints busy. Each offers that contact again, receives its own word and retains it. Induction excludes loss of any such link under the undamaged rule. There may be new admissions.

For a finite ring with independent fresh draws and $c<1$, consider two consecutive epochs. First, all sites still searching propose nothing and every substitute on a unilateral offer differs from the probe. Only reciprocal links remain. Then all searching sites propose on both sides and again all unilateral matches fail. Every consecutive run of at least two free sites acquires reciprocal links. Any free sites left are isolated between busy neighbours who have no offer toward them. Those neighbours already keep other links and will never offer there. Hence the working components are fixed forever, even though isolated sites may keep searching and acquiring false claims.

A conservative lower bound on the conditional probability of this event in each disjoint two-epoch block is

$$
\epsilon=4^{-2n}(1-c)^{4n}>0.
$$

The probability of avoiding it for $k$ blocks is at most $(1-\epsilon)^k$. This proves almost sure eventual stabilization of the **payload graph** under the specified independent law. It does not bound the lifetime of every mistaken belief by a deterministic time. The executable check of these two updates includes every possible pair of claim bits per site at the three small sizes. Numerical trials at finite horizons use prepared tapes. The limit proof assumes continued conditional opportunities.

With perfect copying a site instead retains the first nonempty subset of its offers forever. Its final subset is uniform on the three nonempty choices. There is a positive probability that all sites offer only clockwise. Every site then believes it has a contact while no reciprocal payload can pass. More unpredictability in the emitted words cannot dislodge this state.

## Results and adverse tests

The [reduction](ring.json) retains 4096 reproducible worlds per size, width and rule. Controls within each size share the schedules of candidate draws. Widths use nested bit masks. Counts describe these prepared trials. They are neither independent between controls nor empirical frequency estimates.

| Twelve sites at epoch 16 | Worlds with all local claims correct | False claims over all sites | Worlds with a clean stable configuration |
|---|---:|---:|---:|
| One private bit | 2023 | 2901 | 1977 |
| Two private bits | 2888 | 1448 | 2837 |
| Four private bits | 3766 | 344 | 3709 |
| Four fixed zero bits, independent substitutes | 3737 | 380 | 3686 |
| Perfect copies | 4 | 21818 | 4 |
| Ignore the comparator | 4 | 21818 | 4 |
| Known zero and matching substitute | 4 | 21818 | 4 |

The last column requires no false claim at that epoch and no adjacent free sites. It is sufficient for a fixed working graph under the ordinary retention rule. Later false claims at isolated sites remain possible. A predictable probe works well against a nonresponsive independent substitute. A responsive copier defeats the comparison. The complete copying, ignored comparison and known matching controls agree on every saved summary at every size and width.

At width four every ordinary 12-site world had at least one working link and more than one component at epoch 16. The synchronized control broadcasting the same proposals and inputs to every socket never formed a partial grouping. For a homogeneous starting state with deterministic, translation-invariant evolution and uniform subsequent input, translating the state commutes with the update. Induction preserves symmetry. No proper nonempty subset of the ring edges can be selected in such a history. A prepared asymmetric deterministic word suffices to break the premise. Fresh physical indeterminacy is unnecessary for that operation.

Forcing continual resampling discarded 285,160 previously working links cumulatively over the 32 epochs in the 12-site four-bit control. Freezing the initial proposals preserved links but failed to seek new ones. Shift, reflection, scalar neighbour routing, paired input replay and the independent payload calculation are retained as checks.

## A local loss can change later membership

After epoch 16 the bench erased both claims at one fixed site, independently of its state. It then supplied exactly the same future alternatives as in the undamaged run. At 12 sites and width four, the reset immediately changed payload reach in 3652 worlds. At epoch 32, 2458 of those had caught up to the undamaged reach and 1194 still differed. Catching up means matching the simultaneous undamaged control, which can itself acquire further links.

In 65 undamaged worlds a payload at epoch 32 could reach a site outside its epoch-16 component. With the local erasure this rose to 795. The comparison uses the same original partition for both. The unperturbed sites had no knowledge of the erasure. The intervention changed which portals would be tried again. Thus the present working boundary is conditional on the future interactions and state changes allowed. Inquiry, a returning record or damage can cross it.
