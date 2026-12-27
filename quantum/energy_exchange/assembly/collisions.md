# What counts as formation?

[Launch parameters](collision-plan.md) · [Full time traces](encounters.json) · [Phase scan](phases.json) · [Launch with pair component removed](nodes.json)

## The detector and the analyst

For three identical particles we evolve one translation sector. Write the wave as $e^{iPx_3} f(r,s)/\sqrt N$ with $r=x_1-x_3,s=x_2-x_3$. Hopping gives four axial and two diagonal neighbours in relative coordinates. An isolated coincidence line costs $U$ and their intersection costs $3U$. The propagator never needs to know which two particles will remain together.

A counter can record the final occupation at each site. A sum of local counts $C=\sum_x n_x(n_x-1)/2$ counts doubles once and triples three times. Its expectation is $3\sum_r|f(r,r)|^2$. A site chosen beforehand suffices for the mean in a translation sector, with a factor $N$ and the corresponding sampling cost. If the third must also be distant, the reading needs several sites and is a three-body measurement. No detector communicates an outcome to the Hamiltonian.

The analyst can do something more demanding. For slots 1 and 2 write $d=r-s,y=s$. Fourier transform $y$ at fixed $d$ and project each $K$ column on $e^{iKd/2}b_K(d)$ from the [two-body solution](selection.md). Transform back to get $p_{12}$. The third momentum is $P-K$. The pair need not be bound merely because it occupied one site. Conversely a bound orbital extends over several sites. The records distinguish

* **projected** — the sum of three channel weights $3\|p_{12}\|^2$. These projections can overlap. The signed cross term in the norm of their sum is $6\Re\langle p_{12},p_{23}\rangle$.
* **separated** — three times the norm squared after restricting the projection to $|d|<L$, $|r|,|s|\ge L$ in shortest ring distances. These three spatial regions are disjoint. The cut is $a/3$ for the original launches and 16 sites in the phase tests. This is a finite-time diagnostic. It does not define an exact asymptotic probability or a single local detector.
* **outward** — the real part of the projected wave against its relative-velocity image on the same region, weighted by $\operatorname{sgn}y$ and summed over the three choices. At $P=0,\pi$ the velocity is $(-4/E_b+2\cos P)\sin K$. Spectator energy uses $-2\cos(P-K)$. These are unnormalized numerators. The energy of a projected subensemble need not equal the initial ensemble mean.

The bound orbital is the infinite-chain exponential, truncated at half a ring and renormalized, with the tail estimate retained. This avoids identifying finite returns as an infinite-line theorem. The seam indicator samples $|r|\ge N/2-4$. It cannot prove the absence of returns. Compare different circumferences at fixed physical times.

## Two alone, then one more

For the isolated pair at $U=-2,q=\pi/2,a=48,N=384$ the recorded contact reaches 0.07788. Its initial band weight is $2.58\times10^{-34}$. Across both signs, all sampled energies and sizes, the largest absolute two-body weight drift was $1.53\times10^{-25}$ or less. Conservation follows exactly for the spectral projector of an unchanged Hamiltonian.

In the registered three-body example with the same $U,q,a,N$, the incident mean energy is −1.97942 with standard deviation 0.28727. The starting projection sum is $3.79\times10^{-20}$. The third packet initially lies between the approaching ones.

| Time in nominal collision times | Local count | Projection sum | Separated weight | Signed overlap |
|---:|---:|---:|---:|---:|
| 1 | 0.17053 | 0.01512 | 0.0001014 | 0.00421 |
| 1.5 | 0.02447 | 0.02751289 | 0.02750858 | $7.39\times10^{-10}$ |
| 2 | 0.01898 | 0.02751289 | 0.0275128900 | $5.33\times10^{-11}$ |
| 2.5 | 0.01905 | 0.02751289 | 0.0275128903 | $1.48\times10^{-11}$ |

At the last reading the spectator's conditional kinetic energy is +0.91116, the outward numerator +0.08252. Actual distant double probability is 0.019046 and the projected distant double contribution is 0.019073. The seam indicator reaches 0.0000936. Increasing the circumference to 512 changes the reported separated weight by less than $2\times10^{-17}$. Moving the centre packet aside gives 0.00014743. Reversing the initial velocities gives $1.90\times10^{-10}$. Moving the launches farther apart while also widening them gives 0.023532. The yield depends on preparation.

For incoming central energy $-2-4\cos q$ the outgoing pair with momentum $K$ and spectator with momentum $-K$ has energy $-\sqrt{u^2+16\cos^2(K/2)}-2\cos K$. Its maximum is $2-u$. The central energy reaches the edge at $u=4(1+\cos q)$. For $q=\pi/2$ the separated readings at $u=3,4,5$ are 0.008902, 0.000545 and $5.64\times10^{-9}$. For $q=\pi/3$ at $u=5,6,8$ they are 0.000469, 0.0000249 and $4.07\times10^{-22}$. The packets have an energy spread. Above the central threshold a tail or a finite cut can matter.

On an even ring, complex conjugation followed by multiplying by $(-1)^{x_1+x_2+x_3}$ maps a solution to one at opposite $U$, opposite energy and $P=\pi$ for the reflected zero-momentum launch. Every occupation statistic is identical. The largest numerical difference over the checked signed energy, projection and position diagnostics was $1.39\times10^{-17}$. Repulsion here exploits the lattice bandwidth.

## Remove the initial band and change only a phase

The first [phase run](phase-plan.md) has nonzero incident bound tails. At $\theta=0.55,U=-2,T=48$ the initial projection is 0.00162637. The even and odd separated readings end at 0.01671452 and 0.00162637. The final unconditioned local count differs by 0.01112386. The cross term in initial contact and projection is below $7\times10^{-18}$. Free evolution keeps the contact cosine term below $4.2\times10^{-17}$. The withheld $\pi/3$ phase and reflection checks have maximum absolute error below $5.5\times10^{-15}$. Conditioning on a distant third particle would spoil the two-body argument.

To challenge this, use an orthonormal basis of unordered momentum triples in the same allowed half of momentum space. At each spectator momentum constrain both the sum of amplitudes and the sum weighted by the two-body orbital's Fourier transform to vanish. These enforce zero launch contact and projection. Slot symmetry imposes the same constraints on all pairs. [The solver](node.py) removes the resolved row space of the constraint matrix twice, discarding Gram eigenvalues below $10^{-12}$ times the largest. It checks the resulting wave independently in coordinates. The two reflected supports remain disjoint. Across cases the largest recorded launch residual was $8.95\times10^{-11}$ or less in amplitude.

For $\theta=0.55,T=96,N=1024$ the norm change is 0.0012524. Both parities have initial band weights below $1.3\times10^{-33}$, and the sum of near-pair weights at distances below five sites is $3.20\times10^{-7}$. At $T$ the even and odd local counts reach 0.11939 and 0.11696. At $2T$ the plain counts are 0.0112966 and $1.06\times10^{-8}$. This observable alone distinguishes the launch phases after interaction. The corresponding separated weights and the two changes at adjacent sites are in the [main table](README.md).

The odd projection sum temporarily reaches 0.000331. Its final value is $8.98\times10^{-22}$ and the far cut gives $3.18\times10^{-31}$. Neither tiny number is an accuracy certificate at that scale. The statement of exact cancellation for the infinite-line wave class rests on the [scattering proof](scattering.md). At $T=48$ changing the ring from 512 to 640 shifts the even reading from 0.01561035 to 0.01561030. At $T=64$ and 96 it is 0.01552896 and 0.01552042. At the second angle 0.40 and $T=96$ it is 0.02301214. An interaction changed only at triples has no effect on the odd records within $6.7\times10^{-16}$.
