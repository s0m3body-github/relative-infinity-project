# A small independent check

Read **For-my-colleague.md** first. The most useful check would be to regenerate the two example readings with your own propagator before inspecting our arrays. The comparison is retrospective. The enclosed twelve-case forecast uses different preparations and remains prospective.

## Reproduce the linear example

Use i(∂t + ∂x)u = v and i(∂t − ∂x)v = u in dimensionless units. Set both components equal initially. Use the same real compact amplitude exp(−1/(1−(x/4)²)) for |x| < 4 and zero outside. Scale the central packet to integrated |u|² + |v|² of 1.6. Add copies centred at −12 and +12, each multiplied by exp(iθ)/2. Each copy carries 0.4. Use a domain large enough that no boundary returns before 800.

Our mesh spacings are 1/16, 1/32 and 1/64 with equal time steps. Apply an exact local mixing over half a step, shift u right and v left by one cell, then repeat the half mixing. The half-step mixing has diagonal cos(Δt/2) and off-diagonal −i sin(Δt/2). Integrate intensity in [−12,12] with half-weight at both endpoints, divide by 2.4 and multiply by 100. Read at times 200, 400, 600, 800.

At each time let y₀, y₉₀, y₁₈₀, y₂₇₀ be the four measured percentages for common outer phases 0, π/2, π, 3π/2. Then c = (y₀+y₁₈₀)/2, a = y₀−c, b = y₉₀−c. Check y₂₇₀ = c−b. Linearity and the phase-independent total norm imply y(θ) = c+a cos θ+b sin θ. For the example choose the two unit vectors perpendicular to (a,b) at 200. Our reference values are in verified-bits.json.

## Check the fixed-length label bounds

Unpack the files together and run `python3 verify_bits.py` with Python 3.10 or later. No package installation or network connection is required. The script reads circle-margin.json. It checks every incompatibility in the lower bound and every class in the upper bound with exact rational arithmetic on the supplied coefficients. The final example uses floating point. The script does not evolve the field. An independent field calculation is a stronger check of its inputs.

For each observation, the decoder may output any real number. One label must cover every requested reading to within one percentage point, with no later updates. Each distinct label indexes one fixed prediction vector. An explicit partition and a set of pairwise separated phases are included. The proof covers all phases between the rational samples using an angular error allowance. The input uncertainty assumption is 0.05 percentage points per reading, conditional on the fitted response. We do not yet have a certified continuum error.

## Separate prospective test

The frozen protocol and forecast are in frozen.md and forecast.json. The latter records both scan grids, flags and predicted components. Phase indices use units of π/16. The forecast was committed at 457d930a9fb2f7cc35b1abffbe46215d9464279d before the blind study at d948c8b32e6f4be1c8033da1f361e8cbd3ce0dfe. No outcomes of that comparison are in this packet. The listed Python source links in the original protocol refer to the full project. The stand-alone script in this packet verifies only the linear information result.
