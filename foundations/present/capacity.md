# Can distant changes draw on one unit of work?

[Forecast](protocol.md) · [Single-unit laws](../../simulator/present/capacity.py) · [Evidence](capacity.json)

Suppose two sites separated by $L$ each choose whether to request an update. Each can read its own success or failure before $L/c$ has elapsed. The choice at the other site is still outside its ordinary light cone. Let the common supply grant at most one request, with no grants to an idle site. This is a deliberately small version of Hajduch’s computational capacity hypothesis. A distributed field of local supplies has different constraints.

## A sharp utilization bound

Write $a,b$ for service probabilities when the respective site alone asks. Let $p,q$ be the corresponding marginal probabilities when both ask. Feasibility gives $p+q\le1$. Let $\delta$ be the largest total variation distance between either site’s local record distributions when only the other choice changes. Include silence, timing, remaining energy, all accessible prior records and every probe available before the deadline. The grant bit alone gives $|a-p|,|b-q|\le\delta$. Hence

$$
\boxed{\min(a,b)\le\min(1,\tfrac12+\delta)}.
$$

A fair owner bit allocated in the common past saturates the zero-leakage bound. Only the owner can spend the unit on this occasion. For $0\le\delta\le1/2$ grant the owner priority and grant the other site a lone request with probability $2\delta$ when the owner is idle. If only a grant bit is delivered and the coin remains hidden, the worst local change is $\delta$. This proves sharpness for the declared output. Every positive $\delta$ in this construction is a controllable influence and violates strict early independence. If a losing site knows the priority, serving every lone request permits a perfect distinction conditional on that priority.

For $N$ sites, a single grant and a bound $\delta$ comparing an isolated request with all other sites asking, the same sum gives $1/N+\delta$ capped at one. A bound on **one** remote flip only gives $1/N+(N-1)\delta$ by the triangle inequality. These are bounds under different access assumptions.

The computation exhausted all feasible $(a,b,p,q)$ on grids of denominators 1 through 32. For denominator $n$ there are $(n+1)^3(n+2)/2$ tables, including unused capacity. Across grids the 4,373,368 entries include repeated rational policies. At allowed change $d/n$ the best worst solo numerator was $\min(n,\lfloor n/2\rfloor+d)$ throughout. The proof covers arbitrary probabilities.

| Rule | Worst lone service | Largest remote effect before $L/c$ |
|---|---:|---:|
| Serve the first requester in a fixed order | 1 | 1 |
| Serve the first requester in a secret fair order | 1 | 1/2 |
| Reserve a fair token in the shared past | 1/2 | 0 |
| Send requests to the midpoint and return a decision | 0 before the deadline, 1 at $L/c$ | 0 |

An early reservation can leave a unit idle. With a causal arbiter both requests take $L/(2c)$ to reach the midpoint and each reply the same time to return. The requester can have reliable service in isolation by waiting. A null result on the propagation test always depends on which outputs the site may access.

## Can a later record reveal order despite local independence?

Consider a hypothetical nonlocal device with a hidden order bit $o$, input bits $x,y$ and fresh inaccessible fair mask $r$. Deliver $r$ on the left and $r\oplus oxy$ on the right, with fixed delivery times and no other local outputs. Both local distributions are uniform. At $x=y=1$ the parity brought together later reveals $o$ perfectly. Giving the right site a copy of the mask permits it to read the remote choice at $o=y=1$. The [enumeration](capacity.json) gives local distance zero, joint distance one and distance one with the copy.

This example is a conditional probability table. It supplies neither a local realization nor a claim of quantum implementability. It shows why a check of marginal frequencies and a check of the joint future answer different questions. A viable capacity law needs a physical origin for its resources, a propagation mechanism, a recovery rule and the full observer test.
