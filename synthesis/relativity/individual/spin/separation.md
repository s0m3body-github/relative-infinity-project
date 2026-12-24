# How far apart must the two spin-work assumptions be?

This is a conditional precision bound for J0651 under the [fixed-quarter assumptions](protocol.md). Use one common orbital geometry and the same two stellar responses for each comparison. Only the delayed model uses the returned power fraction p. Both formulas use the original inertia coefficients 0.2. The secular spin-work fraction s lies in [0,1]. It is distinct from an instantaneous measurement of rotation.

Write the decay magnitudes as A = G/(1−fs₁) for GR and B = pG/(1−fs₂) for the delayed law. Exact equality at magnitude U requires

$$
s_2-s_1=\frac{(1-p)G}{fU}\ \ge\ \frac{(1-p)(1-f)}{pf}=R
$$

because U cannot exceed pG/(1−f). For a single geometry this is sharp when R ≤ 1, with s₂ = 1 and s₁ = 1−R. For R > 1 no permitted pair gives equality. The measured survey can impose further restrictions.

If an independent measurement confines both spin-work fractions to an interval of width w, then

$$
\frac BA=p\left(1+\frac{f(s_2-s_1)}{1-fs_2}\right)
\le p\left(1+\frac{wf}{1-f}\right)=Q(w).
$$

For a uniform upper bound q on Q with q < 1, any positive magnitude Y that admits both predictions within the same symmetric error E must satisfy E/Y ≥ (1−q)/(1+q). This follows by comparing Y−E with q(Y+E). No assumption about symmetric errors enters the original survey. These are prospective necessary conditions for fixed geometry, with no claimed independent measurement of w. A comparison that fits different geometries to the two laws requires another error budget.

## Interval protocol

Cover the entire original Brown two-error rectangle in both masses and both radii. Dropping the inclination, velocity and timing cuts enlarges the permitted set. Evaluate 8, 16 and 32 equal subdivisions per coordinate in 64 rectangular mass tiles per resolution. For each tile bound R below and Q above for w = 0, 1/4, 1/2, 3/4, 9/10, 1. Require complete tile and cell coverage and nested refinement bounds. Keep model 577 primary. Repeat with the two cooler primary responses and the old common index-1.5 response. All secondary responses use the original index-1.5 model. These bounds apply to the single return with the archived dimensionless time of each star.

Use 96-bit outward dyadic arithmetic. Treat the archived period, solar mass time and dimensionless stellar times as the specified binary inputs. Convert the radius unit with the exact ratio 695700000/299792458. With x,y the masses, a,h the radii, m = x+y, angular frequency ω, solar time τ and radius unit cᵣ in light seconds, set

$$
f=\frac35 c_r^2 (\omega^2/\tau)^{2/3}m^{1/3}(a^2/y+h^2/x).
$$

Use integer cube root bracketing at both ends. The angles u,v are those of the [earlier certificate](../brown.py). Write D(t)=1−cos(t). Then

$$
1-p=\frac38\frac{yD(u)+xD(v)}m
 +\frac18\frac{xy}{m^2}D(u-v).
$$

Use exact endpoint bounds for y/m, x/m and their product, which decreases with y/m for y> x. Check all angle magnitudes below 2. Bound D on absolute endpoints by the alternating Taylor sums ending at powers 12 and 14. Check independent scalar evaluations at tile centres and the two earlier witness states. Numerical bounds on a material assumption cannot establish that assumption physically.
