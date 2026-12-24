# Which connections make space?

21 December 2026 · [Runs, receipts and handoff](runs.md) · [Material and inertia](../../../gravity/compact_binary/strong_fall/support/elastic/README.md) · [Earlier entanglement tests](../entanglement/connectivity/choice/README.md)

Martin Hajduch proposed that the connections between growing cells give rise to spatial distance. A region can lack matter while retaining the ability to transfer energy. Matter might involve recurring transfers. Two parts of a former interaction might remain neighbours for some processes after becoming far apart for others. A load could change the response of nearby connections. We test these hypotheses separately so that one assumption cannot supply all the answers.

## Growth without coordinates

[Graph generator and instruments](mesh.py) · [Finite-size screen](geometry.py) · [Tests](test_cells.py)

A region contains a list of neighbours, ports with finite availability and a record of past division. A four-cycle seeds the graph. The common event label orders divisions. At each event choose one cell uniformly, replace it by two connected daughters and give each former neighbour to at least one daughter. No lattice, distance, matter profile, preferred direction or dimension enters the division rule. Sampling a cell uniformly is a model of equal division rates. It supplies no cosmological law for expansion.

* **Divide** splits contacts evenly. The seed remains a ring because both daughters of a degree-two parent still have degree two. This exact negative control tests whether growth alone forces 3D space. The same geometry under different port budgets also checks the time convention.
* **Share** and **double** allow one or two old contacts respectively to remain connected to both daughters if the degree cap allows.
* **Cycle** prefers neighbours with more neighbours in common with the parent when choosing which contacts to keep. This is a local loop preference. No return amplitude is amplified.

The caps are 4, 5, 6, 7, 8 and 10. Four matched growth histories are sampled at 4,096, 16,384 and 65,536 cells. They share prefixes within a history. Periodic square, cubic and four-dimensional grids at the nearest integer side length are positive controls. Their dimension is supplied explicitly. All observations below are computed after freezing the graph. Related approaches include [Quantum Graphity](https://arxiv.org/abs/0801.0861) and [Emergent Complex Network Geometry](https://arxiv.org/abs/1412.3405). The specific division rules here are modelling choices.

An event reaching a neighbour costs at least one update. Measure three dimensions separately at eight sampled sources.

1. For the number $B(r)$ of cells reached in $r$ hops, use $\log_2[B(2r)/B(r)]$ while the larger ball holds under 40% of the graph.
2. Measure the scaling of mean graph distance $R$ between successive sizes with $\Delta\log N/\Delta\log R$. Offsets and finite-size effects can bias this.
3. For the return fraction $p(t)$ of an initially concentrated conserved pulse use $2\log_2[p(t)/p(2t)]$ if $p(2t)>5/N$. Put $P=I-L/(2z)$ with the unweighted graph Laplacian $L$ and budget $z$ equal to the cap plus a spare port. Unused service stays local. This is a diffusion diagnostic. It does not derive Maxwell's equations or coherent wave propagation.

The fixed screen requires medians in [2.5, 3.5] in both radius fits, the 4 to 8 hop volume slope and both 32 to 64 and 64 to 128 return slopes at both larger sizes. Require all four samples in each window. If this screen fails to separate the known 3D control from 2D and 4D the automated interpretation is withheld. Inspect every window and the ranges across seeds. Even a match establishes only a finite scale regime.

For the integrated source response $U=\sum_{j=0}^{255}P^j e_i/(2z)$ verify $LU=e_i-P^{256}e_i$. Across each cut report the flux, number of crossing links, flux per link and drop in shell-average potential. An inverse-square field requires more than a ball count. A growth exponent for the cut and an approximately conserved flux must both hold. Report the decay slope only when both fluxes reach 90% and the volume window remains usable.

## Retained neighbours and elapsed changes

[Loaded paths](loaded.py) · [Field and clock checks](test_loaded.py)

A private record of a pair leaves the ordinary graph unchanged by definition. To see the cost of making this record a usable shortcut, add up to one disjoint connection per 64 cells between formerly adjacent daughters that are now separated. Compare with the same count of random non-neighbours. On grids use two random samples. Retain the same pulse budget, roots, distance and diffusion measurements. These contacts stand for possible ordinary paths. The model has no observed physical density for them.

In a second comparison replay the same seeds and sizes 4,096 and 65,536. An outward 32-step walk retraces its steps for 32 more. Compare free walks and walks avoiding immediate reversal when another contact exists. The number $K$ of distinct undirected bonds is measured across 8,192 trials per rule. Under the assumed common obstruction for each bond throughout a return, the probability of clearing all distinct contacts is the average of $(1-x_i x_j)^K$. The generator uses the histogram, without rounding its mean to a stellar parameter. This calculation uses the same endpoint load for the whole internal path. It is an effective local approximation.

Impose unit central load by solving the grounded discrete Poisson problem up to eight hops away. With solution $\phi$ scaled to one at the source, compare $u=0.005\phi$, $0.5\phi$ and $0.5\phi+0.005$. Set $x_i=u_i/(2n)$, $f_i=[(1-x_i)/(1+x_i)]^n$ as in the [stellar study](../../../gravity/compact_binary/strong_fall/support/elastic/README.md). In addition to the walk ensembles, use one transfer, 64 contacts with the same obstruction, and 64 independent obstructions. Compare the product $x_i x_j$ with the alternative $[(x_i+x_j)/2]^2$.

Let $T_{ij}$ be the clearance probability for the edge and $a_i=f_i/\prod_j T_{ij}$ the remaining private probability. If every incident edge and the private gate must clear, simultaneous availability at both ends is $s_{ij}=f_i f_j/T_{ij}$ because the edge is common. A value $a_i>1$ is infeasible. At zero load $f_i=1$ requires every incident clearance to be one. The mean-input rule violates this beside any loaded cell. The product rule avoids that particular boundary failure. Always keep the raised background and separate interior counts.

Refresh gates between attempts, including after arrival. Sum $1/s_{ij}$ along the route minimizing expected wait chosen before travel. Both observers use the same path time. For an immediate echo, multiply the round trip by each endpoint's own $f$. Slower travel can change route and clock record without changing adjacency. No curvature tensor or field dynamics is derived by this calculation. A separate [persistent gate test](../../../gravity/compact_binary/strong_fall/support/links.md) already shows why conditioning on arrival matters.

## Can one end detect that a connection was used?

[Detector rules](bond.py) · [Tests](test_bond.py) · [Parent study](../entanglement/connectivity/choice/README.md)

Two shared unit directions are drawn before the settings. With probability $q$ the sender selects the direction maximizing the absolute projection on its setting and both ends use it. Otherwise both use the first. The inherited [choice construction](https://arxiv.org/abs/quant-ph/0507120) requires access to the chosen index. Merely storing a common past gives the local control. The three-dimensional direction distribution is an independent internal assumption. It gives no evidence that the growing graph has three spatial dimensions.

Keep the receiver fixed. Record its sign, its index, the oriented product, a hypothetical local cost $C=(b\cdot v)^2$, and a second process which succeeds with probability $1-C$ in the same slot. Compare with charging the mean cost of processing **both** candidates, which is independent of the sender. Test the joint record of sign and probe as well as each marginal. Use the same random input across the seven angles and four fractions, with eight independent blocks of 262,144 pairs. The near-complete case uses $q=0.9875$ from the earlier sensitivity analysis. No measured apparatus workload calibrated these costs.

For full shared choice the selected direction has relative density $2|a\cdot v|$ on the sphere. Its second moment along $a$ is $1/2$ and along either orthogonal direction is $1/4$. For angle $\theta$ this gives

$$
\mathbb E[C]=(1-q)/3+q(1+\cos^2\theta)/4.
$$

The sign stays balanced. The predicted spare-slot success rate for parallel minus perpendicular settings is **$-q/4$**. With both costs shared equally it is zero. At 45° and 135° both models give zero contrast, so these two special settings can hide the problem. Any accessible remote-setting response is a failure of operational no-signalling. Equal costs remove this particular leak. The internal directions and selection must themselves remain inaccessible for a fully private implementation. No experiment here establishes a physical nonlocal channel.

Reproduce the two [Delft](https://arxiv.org/abs/1508.05949) runs and three [NIST](https://arxiv.org/abs/1612.01618) series through the archived transfer code. Fix visibility on the first Delft run and separately on each two-link ion control. Retain all signed longer-chain predictions, gain requirements above one, both herald types, and the quantum cosine reference. The predicted oriented product is $q\cos\theta+(1-q)(1-2\theta/\pi)$. Full shared choice and the cosine reference coincide by construction. The pair archive contains no measurement of the hypothetical local probe.
