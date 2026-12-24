# Pass the same force through the instrument that calibrated G

[Tu et al. 2010](https://doi.org/10.1103/PhysRevD.82.022001) · [Accessible copy, Tables VI–IX](https://mctoon.net/wp-content/uploads/2019/12/new-determination-of-the-gravitational-constant-g-with-time-of-swing-method.pdf#page=28) · [Data](periods.csv) · [Earlier inversion](../protocol.md)

The copy has SHA256 b2839072401731c33c552d016dd4679b79d90213436a6129e8f4fb20919cf4e7. Tables VI and VII give the 54 processed periods, in four consecutive groups of 20, 8, 12 and 14. They have already undergone the authors' aging, temperature and nonlinear corrections. Take near minus far, interpolating the adjacent measurements of the other setting in squared angular frequency at the recorded day. Average these differences in each group and subtract the matching empty-table run. Track the first position of each group. Retain the wrong common starting sign and the equal-spacing approximation as controls. Compare with Table VIII. Eq. 7 still requires −211.80 ppm for fiber anelasticity and +17.54 ppm for the damper. Use the two Table IV couplings and compare with both Eq. 57 values. The quoted errors of the published reductions remain the comparison intervals. The periods, reduced differences and inferred strengths reuse the same data.

## Derive the detector response

Each stainless steel ball has measured radius R and mass M. Distribute each element's response uniformly on a sphere of radius b. By commutativity of spherical convolution the fraction enclosed at distance r from the ball centre equals the fraction of a radius-R ball inside a radius-r ball when their centres are separated by b. Here r > R throughout. The result is one for b ≤ r−R, zero for b ≥ r+R and otherwise

    Q = (r+R−b)² [b² + 2b(r+R) − 3(r−R)²] / (16 b R³).

For a material point (x,y,z) on the pendulum and a ball centre (X,Y,Z), set j = yX − xY and h = xX + yY. The derivative of negative potential under a positive rotation of the pendulum about the vertical is GM j Q/r³. The second derivative divided by GM is

    (h/r³ − 3 j²/r⁵) Q + (j²/r⁴) dQ/dr.

The shell density term matters even when the unsmoothed ball would act exactly like a mass at its centre. Check this by integrating the second derivative over the glass block. Independently, the generator v = (−y,x,0) is divergence free, so its second action integrates to a surface integral of (v·n) j Q/r³ over all six faces. In both calculations use the tilted coordinates in Appendix B and subtract the perpendicular configuration from the aligned one. The readout is the change in angular frequency squared, proportional to the difference of these spring constants divided by the inertia.

Use the measured dimensions, masses, heights and tilts in Table IV, ball diameters in Sec. II D 2 and inertia in Sec. II C. Take the coating mass and Table IV relative thicknesses on the six faces. Normalize to the measured coating mass. Keep a bare glass control and a measured-tilt versus zero-tilt comparison. Account for the three chips as negative masses from Table I. Treat the other small components as contributing inertia through the reported I. This neglects small torques of the mounting parts and material inhomogeneity. Report the absolute error against both published couplings before using the predicted *ratio* of modified to ordinary spring. Do not assign ppm accuracy to a shell response based only on the agreement at b = 0. Check the 3 mrad amplitude by averaging curvature with the semicircle weight of a harmonic swing and dividing by the unmodified response at the same amplitude. This tests sensitivity to the processed nonlinear correction.

## What must transfer

Use the prior optimal atom mixture unchanged before fitting anything. For run i the predicted conventional strength in units of the original Tu value is the sum of each shell's strength times the calculated ratio of near-minus-far stiffness to its original value. Require both reported Tu intervals. Include the same Stanford reference successes, the shared misses separately and the Florence transfer as in the earlier inversion. Test feasibility on nested radius grids, save proposed weights and check them at a second resolution. Retain both the individual Tu estimates and the fitted combined value as calibrations of the same experiment. Do not multiply their likelihoods. Required intervals give conditional feasibility, never a successful forecast selected by the readings.
