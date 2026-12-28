# Can separate springs keep a relation when their rates drift?

[Design](pair-plan.md) · [Reading](pair_read.py) · [All trials](twins.json) · [Next test](work.md)

A common wait preserves a [harmonic pattern](hold.md). Unequal changes of frequency can spoil it. Here the local station unclamps a compressed reference beside each selected mode when it opens the port. The signal and its reference rotate through the same angle within a pair. Angles can differ arbitrarily across pairs. Read both pairs of quadratures at the same local event.

In detector units the signal is $z_j$ at release and the reference is real and positive with amplitude $R$. Write the unrounded observations as $(y,w)=(z_j e^{i\phi_j},R e^{i\phi_j})$. Their combination $y\bar w/|w|=z_j$ has no waiting angle. With the actual instrument we round each real coordinate first, then combine. A zero reference would prevent a read. Use only the signal magnitude for unpaired modes. Keep the same release calibration, mapped to exactly those coordinates.

## Evidence at previously unused distances and strength

Run both histories for each $a=\pm0.06$ and distance 52.375 to 67.875 in increments of 0.5. The mesh is 1/48. The reference columns below use a prefix of the modes in increasing frequency. Each column has 128 decisions. The first three rows bound all common rotations within each pair. The last two are actual rounded readings at a specific wait of 4,096. There the signal rates are multiplied by $1+0.001j/8$. The mismatched references receive a common factor of 1.001.

| Read condition | None | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Guaranteed, $R=16$ | 15 | 22 | 19 | **128** | 128 | 128 | 128 | 128 | 128 |
| Guaranteed, $R=64$ | 15 | 27 | 31 | **128** | 128 | 128 | 128 | 128 | 128 |
| Guaranteed, $R=256$ | 15 | 28 | 46 | **128** | 128 | 128 | 128 | 128 | 128 |
| Matched, $R=64$ | 93 | 123 | 120 | **128** | 128 | 128 | 128 | 128 | 128 |
| Mismatched, $R=64$ | 93 | 66 | 77 | 115 | 110 | 108 | 108 | 109 | 88 |

Three of the weakest references suffice here. Their initial energy is $3(16\times10^{-5})^2/2=3.84\times10^{-8}$. Eight at 64 cost $1.6384\times10^{-6}$. The springs are ideal and lose no energy. This comparison still uses all eight signal modes and the same large calibration. We did not search arbitrary subsets or establish a minimum. An additional reference can even decrease the score when its rate is wrong.

The earlier 256 examples had 251 guarantees with the first three references at 16 and 256 at 64. On the 64 extra examples at $\pm0.03,\pm0.10$, outside calibration, three at 64 certified 40, eight certified 62, and the original harmonic search certified 44 for its own common waits. On the six undriven examples none of these paired readouts gave a guarantee. Resetting the whole preparation gave identical paired records in all six control pairs.

## Rounding bound

Write $\epsilon=0.71$, an upper bound on the norm of the rounding error in a complex coordinate. A reference of length $R$ has a rounded direction error at most $\epsilon/(R-\epsilon)$ in chord length. Integrate the derivative of $w/|w|$ along the error segment, where its operator norm is at most $1/(R-\epsilon)$. A signal's own rounding contributes at most $\epsilon$ and the reference error multiplies its **unrounded** amplitude. A magnitude-only coordinate is 1-Lipschitz. Across eight modes the signal rounding term is at most 2 using the exact component bound of one half.

To audit the result, compute integer squared distances in hundredths of detector units. Each query incurs at most 0.02 in representing the original vector. For magnitude-only coordinates floor each integer radius, verifying both bounding squares. This costs less than 0.03 on each side of a distance. If $s$ bounds the norm of the unrounded referenced subvector, each nearest-class distance can therefore change by at most

$$
2+0.02+0.06+s\frac{0.71}{R-0.71}.
$$

Use the integer square root of the represented subvector's squared norm plus three hundredths for $s$. Omit the final term when there are no references. Round the bound up and demand a lead exceeding twice that allowance using the [integer sign test](hold.md). These are sufficient guarantees for the held numerical inputs. Unresolved examples can still give correct individual readings. The result requires simultaneous local release, matched pair evolution, lossless storage and an external comparison.
