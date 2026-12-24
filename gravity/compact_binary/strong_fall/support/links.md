# Can neighbouring regions deliver the required speed?

**20 December 2026. Follow-up frozen after the first material results.** [Material assumptions](derivation.md) · [Calculation](links.py) · [Tests](test_links.py) · [Grid](../../../../rip_queue/studies/support-links.json)

A local mechanism needs to carry a signal between different regions. Agreement on the average number of open contacts can give a wrong travel time if a contact can stay blocked. We test this in a static, homogeneous patch. Each opportunity is one unit of the common evolution label. An available region can support one counted operation. The signal is a dilute probe on a prescribed path. All gate states are updated independently of observation.

## Supply at both ends

Let $z$ be the number of neighbours. Give each undirected link a common open bit with probability $p$. To motivate $p=T$, suppose each of $k$ pair opportunities is obstructed only if both end loads occupy the same channel, independently with fraction $x$ per end. Thus $p=(1-x^2)^k$. This identifies two physical uses of the same pair count. It is an assumption. Each region also needs its own open bit with probability $a$. A site is serviced if its private bit and all $z$ incident links are open. Under independent draws the count fraction requires $a=f/p^z$. An adjacent pair shares a link, so its availability is

$$
a^2 p^{2z-1}=f^2/p=s .
$$

This construction is conditional. The private fraction is determined by the target clock and the link rule. It can exceed one. For each law check $z\log T-\log f\ge0$ all the way from zero load through the original critical orbit. Its derivative is $A[1-zku/(2n^2)]$ for finite $n$, so the endpoint check suffices. Failure means the mechanism runs out of available service before it can support that ray.

A more general obstruction also applies. Suppose site service $X$ is any binary function of independent incident link variables and private state. Two neighbours share only one link. For each link $i$, the centered conditional means $E[X\mid i]-E[X]$ are orthogonal. Their squared norms sum to at most $\mathrm{Var}(X)$. With identical, symmetric sites each is at most $\mathrm{Var}(X)/z$. Conditional independence and Cauchy–Schwarz then bound adjacent correlation by $1/z$. Compare this with the required $(s-f^2)/(f(1-f))$. A failure excludes the symmetric independent-input class at that load. Extra shared neighbourhood state, cycles of feedback or time-dependent routing can evade the premise. Passing this bound alone does not construct an implementation.

## Forward transit and a return

At each step retain each link bit with probability $r$ and each private bit with probability $w$, independently. Redraw the others from their stationary law. Use $(r,w)=(0,0),(1/2,0),(9/10,0),(0,1/2),(1/2,1/2)$. These mechanisms have identical single-step frequencies at a fixed load. The source has just received a signal. At step one start trying to move to an unvisited neighbour or return to the previous one. Retry until the two sites are serviced together. Assume no shared links with the history except those incident on the current site. A long straight path through a regular lattice is an example. This is a local delay calculation. It does not choose the first of many competing spatial paths or reproduce a coherent optical wave.

For a return the two sites were both open. The mean first return time is the inverse stationary frequency $1/s$. For a forward transit only the source was open and the new target's other inputs are stationary. Set $g_t=p+(1-p)r^t$ and $b_t=a+(1-a)w^t$. The probability that the pair is open at step $t$ after a known opening is $U_t=g_t^{2z-1}b_t^2$. Starting with the source open gives $V_t=g_t^z b_t p^{z-1}a$. Condition on the first future success. Its generating function is the ratio of $\sum_{t\ge1} V_t y^t$ to $\sum_{t\ge0} U_t y^t$ because every success restores the same open state. Both sums have the same pole $s/(1-y)$. Differentiating the ratio at one gives

$$
E[\text{forward steps}] = \frac{1+\sum_{t\ge1}(U_t-V_t)}s .
$$

Each term is nonnegative. The discarded tail after $m$ terms is bounded before division by $s$ by $(z-1)r^{m+1}/(1-r)+w^{m+1}/(1-w)$. Use 80 steps, or 512 at the highest retention. Require agreement within $2\times10^{-10}$ steps with a separate Markov solution indexed by the counts of open shared and private inputs. Keep the two endpoint preparations distinct. An observed delay in this simulation has no implication of backward physical evolution.

## Decision and external control

Calculate forward minus return at loads 0.025, 0.25, the original critical load and 0.75. Record infeasible points. Check each direction on 262,144 simulated first passages at the original critical load, using 0.25 or 0.025 if required by feasibility. Store seeds and standard errors. Flag deviations over five standard errors for investigation. Use degrees 2, 4, 6 and 12. With $T=1$ the degree and link persistence have no effect, so use one representative for each of the two private settings. Preserve the 15 material laws unchanged.

If the realized mean speed differs from the required $s$, the proposed microscopic implementation fails the energy matching test there. Do not assign the original ray or orbit to it. As a *separate* weak diagnostic assume the mean time per step supplies an isotropic optical index. At first order $p=1+O(u^2)$ and $a=1-u+O(u^2)$, so the index slope is $2+w/(1-w)$. Verify this at two small loads with linear extrapolation. Compare the induced bending with all [five eclipse reductions](../../../solar_deflection/README.md), keeping signed errors, the two-error screen and the common GR control. The [Wyoming determination](https://arxiv.org/pdf/1802.00343#page=16) is 1.752 arcseconds with 3.4% quoted uncertainty. Link persistence alone can pass this weak test while missing the interior signal speed. A constant nonzero private persistence also changes the weak slope. None of the probabilities here was obtained by fitting the eclipse.
