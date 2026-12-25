# What the detector remembers when the orientation is unknown

**Relative Infinity™ · Internal numerical record · 25 December 2026 UTC**

Martin Hajduch proposed the finite pilot and the common half-turn control. OpenAI Codex designed the sequence comparison, wrote the scoring code and coordinated the internal mathematical and numerical checks. The [pilot-error forecast](anchor-forecast.md) came first. Its result was known at the [sequence registration](sequence-forecast.md). The single-coordinate search used completed records. The [subsequent transfer](memory-forecast.md) has its own registration.

## Reading the numbers

One trial has three fresh wave shots with fair signs. A trial beginning with $+,-$ shares its first two shots with both possible continuations. Every row below counts distinct prefixes with equal weight. A grid with a bound on angle includes the sampled angles inside it. None of the counts estimate an interval in angle or a probability for untested preparations.

The detector at $x=1$ produces displacement and velocity every $1/8$ from 0 to 6. The fixed rule compares both channels from 2 through 6 with [templates made using timed pulses](transfer-forecast.md), grouped by use and sign. For each sign take the nearest template in maximum norm. Write $\rho=10^{-6}+10^{-10}+4d$, where $d$ is the largest difference of any of the other three meshes from the fine trace in either channel over all 49 times. A decision is robust if the distance advantage exceeds $2\rho$, since each class distance is 1-Lipschitz. Training numbers are fixed. The difference between meshes is an empirical error allowance.

The primary calculation uses Fourier differentiation at 128 cells per unit length and two steps per cell. The checks use 64 cells with two or four steps per cell and a finite difference solver at 64. Use the original fine balance gates on the full prefix, including the installation flows. A blocked prefix contributes zero to the lower count and remains available to the upper count. The raw sample comparisons, timing logs and signed failures are preserved in the [scheduler ledger](runs.md).

## Unknown pilot angle

At normalized incident energy 32 the old apparatus starts at either post-calibration offset $\pm\pi/2$. Add an independent pilot installation angle $k\pi/16$ for $k=0,\pm1,\pm2,\pm4,\pm8$. Keep it through all three uses. Give the reader no angle or state tags.

**The first-use prediction passed all 20 cases through $22.5^\circ$.** The minimum signed distance advantage after allowance was 0.01079463. The rule also passed the wider grid through $45^\circ$. At the two $90^\circ$ endpoints taken together, simultaneous reversal of the offset, pilot and signs gives identical records in the exact model. No decoder has better than chance success on individual signs in that fair pair. This ceiling does not apply to the entire nine-angle mixture.

| Sampled half-width | First use | Minimum signed clearance | First failure on use 1 | Second use | Third-use score interval | Valid third prefixes |
|---|---:|---:|---|---:|---:|---:|
| $0$ | 4/4 | 0.013565 | None | 8/8 | 100% | 16/16 |
| $11.25^\circ$ | 12/12 | 0.012351 | None | 17/24 | 58.33% | 48/48 |
| $22.5^\circ$ | 20/20 | 0.010795 | None | 23/40 | 55–56.25% | 79/80 |
| $45^\circ$ | 28/28 | 0.007107 | None | 31/56 | 42.86–50.89% | 103/112 |
| $90^\circ$ | 32/36 | −0.002376 | `-8_a_p` | 39/72 | 35.42–59.72% | 109/144 |
| Only $\pm90^\circ$ | 4/8 | −0.002376 | `-8_a_p` | 8/16 | 9.38–90.63% | 6/32 |

The third-use intervals describe the numerical exclusions. The exact endpoint symmetry is stronger. The largest opposing-frame trace difference across the three uses was $2.18\times10^{-15}$, with identical availability, work differing by at most $7.11\times10^{-15}$ and relative excursion by at most $1.30\times10^{-12}$. At $22.5^\circ$ the 23/40 second-use score contrasts with complete separation of opposite absolute signs by time 2.625 using the current trace, or 2.5 using the preceding record too. This is a failure of transfer for the fixed decision. The compatible sets of records would permit a different decision on that grid.

The [complete breakdown](anchor_results.json) gives first failures, signed clearances, the old one-sample decision, opposing pairs and unresolved prefixes for every width and use. In the names, a and b are the positive and negative old offsets, and p and n are signs. No appointment was missed. The 35 third-use exclusions concern translation momentum and the associated impulse, including 26 histories at the two endpoints. [Assignments](anchor_jobs.csv) · [Code](anchor.py)

## One common hidden half-turn

The [new input](sequence-forecast.md) uses normalized energy 24. Add $\pm\pi/192$ to the old offset, start the pilot at zero and rotate both apparatus and pilot by either zero or $\pi$ once. Both orientations are integrated. The fixed template rule returns apparent labels $L_i$. Its answers are the products $L_i L_{i+1}$. A known first label permits reconstruction by successive multiplication.

| Prefix length | Robust product vectors | Whole strings correct without label | Correct with first label | Correct with frame fixed at zero | Pairs in different product classes |
|---|---:|---:|---:|---:|---:|
| 2 | 32/32 | 16/32 | 32/32 | 16/16 | 256 |
| 3 | 64/64 | 32/64 | 64/64 | 32/32 | 1,536 |

Every absolute position in the three-sign string scored exactly 32/64. Each of four product classes had 16 members. No record, clock or fine balance failed. The minimum decision clearance over all component decisions was 0.01353328. Maximum error radius per record was $1.012\times10^{-6}$ rounded up. Across all meshes, simultaneous inversion changed the paired trace by at most $2.91\times10^{-15}$. Worst differences in relative excursion, preparation work and timing slack were $5.31\times10^{-13}$, $1.32\times10^{-13}$ and $2.85\times10^{-14}$ respectively.

For two histories define their separation by the largest coordinate difference in magnitude after subtracting the two error radii for that shot. The minimum across opposing product classes was 0.01709455 for two uses and 0.01666586 for three. In the latter case the witness was `a_i_0_ppp` minus `b_d_1_ppn` on velocity during **shot two** at 5.75. Its raw signed difference was +0.01666787. This is where that pair separates most strongly. Both earlier signs agree in that example, and the nuisance parameters differ. The worst pair does not by itself establish the time when the last sign becomes readable.

[All margins and fine histories](sequence_results.json) · [Assignments](sequence_jobs.csv) · [Comparison](sequence.py) · [Blinded proof question](sequence-review-question.md) · [Internal derivation](sequence-review.md)

### Physical account

The controller mass and initial momentum per unit length are both 24 with unit speed. Its kinetic energy per unit length is 12. The two rotors each have inertia one. The following averages include every prefix at that use. The preparation columns integrate work over the full line during passage through the two gates. Positive net work enters the rotors. The replacement column is the signed **net** energy of installing the fresh wave subsystem and removing its predecessor. The ledger also keeps incoming and outgoing contributions separately.

| Use | Gross supplied | Recovered | Net to rotors | Replacement | Minimum deadline slack | Fraction of sites holding throughout |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 8.694008 | 8.652357 | +0.041651 | +0.000000059 | 0.124010 | 0 |
| 2 | 39.185990 | 39.215693 | −0.029703 | +0.000437 | 0.118727 | 0 |
| 3 | 13.513532 | 13.471698 | +0.041835 | +0.003048 | 0.101334 | 0 |

No site remained within $\pi/8$ of its pilot throughout the specified 24-unit interval. The decision still worked. The largest fine preparation drive residual was below $2\times10^{-8}$ and the largest full shot translation residual below $2.1\times10^{-10}$. The controller, the rotor state and the pilot carry over. The actuator, material and detector fields are supplied afresh, and their replacement times are given. This is an open sequence of individually Hamiltonian interactions. The work table cannot price preparing the source, collecting its record or reusing the whole laboratory.

## What remains when earlier records are discarded?

We applied the relational decision retrospectively to the original pilot and free histories. For each pair of histories in different product classes, maximize the coordinate difference in magnitude less the two allowances. Then minimize over pairs. Restricting the first maximization to the final shot asks whether a fresh receiver alone can distinguish every class. A further change in order, first minimizing over pairs for each coordinate and then maximizing over coordinates, selects a **single common scalar** for every class. Positive margins give disjoint closed intervals between classes. These searches use the answers and establish separation on a finite set.

| Three-shot set | Usable | Fixed product rule on usable rows | All records | Last shot alone | Best single margin | Best tap |
|---|---:|---:|---:|---:|---:|---|
| Moving 24, hidden half-turn | 64/64 | 64/64 | 0.01666586 | 0.00057943 | 0.00029271 | Velocity at 5.625 |
| Free, original | 16/16 | 8/16 | 0.03950665 | 0.00126896 | 0.00126896 | Velocity at 6 |
| Pilot grid through $11.25^\circ$ | 48/48 | 24/48 | 0.00240556 | 0.00061930 | 0.00009015 | Displacement at 4.75 |
| Pilot grid through $90^\circ$ | 109/144 | 30/109 | 0.00240556 | 0.00029229 | 0.00000820 | Velocity at 5.375 |

For the last row the original denominator gives a score interval from 30/144 to 65/144. The remaining 35 cases cannot be dropped from a coverage claim. The first two shots on the full pilot grid have 72/72 valid records. All 1,296 different-product pairs separate by time 2.5 with both shots available. Only 43/72 products are correct with the fixed rule. This distinction between what a particular rule reads and what another receiver could read is important even with complete coverage.

On the free histories the first sampled separation using the last detector alone is at 2.375. The strongest common scalar separates `free_b_ppn` from `free_b_npp` at the limiting pair with signed difference +0.0012709944. In these untreated runs only the local rotor fields couple one wave to the next. The supplied replacements are unchanged and any pilot and controller are disconnected. The [new test](memory-forecast.md) fixed this tap before changing the two gaps.

[Archive](sequence_archive.json) · [Untreated comparison](sequence_untreated.json) · [Scalar and work audit](readout_results.json) · [Record comparison code](sequence_archive.py) · [Tap selection code](readout.py)
