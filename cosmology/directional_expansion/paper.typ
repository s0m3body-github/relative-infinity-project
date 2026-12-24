#set document(title: "Directional expansion in the nearest Cosmicflows-4 shell", author: "Relative Infinity Project")
#set page(paper: "a4", margin: (x: 18mm, top: 18mm, bottom: 18mm),
  footer: context [#text(size: 9pt, fill: rgb("#455565"))[Relative Infinity Project #h(1fr) Directional expansion · #counter(page).display()]])
#set text(font: "Libertinus Serif", size: 12pt, fill: rgb("#1e3039"))
#set par(leading: .62em, spacing: .72em)
#show heading.where(level: 1): it => block(below: 7pt, text(font: "Noto Sans", size: 22pt, weight: "bold", it.body))
#show heading.where(level: 2): it => block(above: 9pt, below: 5pt, text(font: "Noto Sans", size: 13pt, weight: "semibold", fill: rgb("#006564"), it.body))
#show link: set text(fill: rgb("#006564"))
#let data = link("https://doi.org/10.26093/cds/vizier.19440094")[Tully et al., Cosmicflows-4 Table 2]
#let pub = link("https://arxiv.org/html/2510.02510v2")[Kalbouneh et al., Figure 2 and Appendix A]
#let sub(body) = text(size:9.5pt, fill:rgb("#425464"),body)

= Directional expansion in the nearest Cosmicflows-4 shell
#sub[Hajduch’s finite local model · Measurement comparison · 29 November 2026]

If galaxies traced a perfectly uniform expansion, their redshift at a given luminosity distance would be independent of direction. We reconstructed that comparison from 11,980 galaxies. The strongest positive axis of the quadrupole, the component that stretches two opposite directions together, lies within about 3° of the published axis. The measured component changes with distance within the sample. The finite model’s homogeneous example gives an exact zero directional contrast at fixed redshift. The physical origin of the observed signal remains open to the finite model.

== What was measured
Cosmicflows-4 gives distances inferred independently of redshift, their quoted errors, Galactic coordinates and systemic velocities referred to the cosmic microwave background. We selected $0.01 < z < 0.03$, formed $nu = log_10(z) + 5 - mu/5$ from redshift and distance modulus, and mapped its residual $eta$ from the fitted sky mean. We fitted 25 spherical harmonics through degree four at the actual galaxy positions. A separate rational calculation enclosed each galaxy’s input to within 0.00000002 dex. The left panel averages the measured residuals into 48 equal-area pixels. The right panel isolates the five fitted coefficients of degree two. #data · #pub

#image("results/sky_map.png",width:100%)
#sub[Galactic longitude increases to the left. Red means higher redshift per unit luminosity distance. Blue means lower. The panels use separate colour scales. Both ends of the fitted quadrupole axis are positive.]

The largest pixel gives $eta = 0.060 plus.minus 0.015$ in base-ten log units (dex), centred at Galactic coordinates (337.5°, 0°). The original analysis reported roughly $0.05 plus.minus 0.01$ near the Galactic plane. A pixel error assumes independent distance errors and a fixed sky mean. Selecting the largest of 48 pixels precludes interpreting that single pixel as a detection statistic.

#pagebreak()
= How stable is the angular pattern?

#table(columns:(2.6fr,1.7fr,1.7fr),inset:6pt,align:left,stroke:.45pt+rgb("#bbc8ca"),
  [*Observable*],[*This reconstruction*],[*Published*],
  [Dipole direction],[(290.4°, +8.1°)],[(292°, +3°)],
  [Quadrupole axis],[(333.8°, +25.7°)],[(331°, +27°)],
  [Common-axis quadrupole (dex)],[0.0104 ± 0.0018],[0.0145 ± 0.0017],
)
#sub[Published directions are the maxima in Table 2. Our common-axis fit fixes the published (295°, +5°) direction and fits Legendre terms to individual galaxies. The authors used a joint likelihood across several shells. The displayed errors use catalogue weights. Both analyses draw on the same measurements.]

The largest and smallest fitted quadrupole values differ by 0.02584 dex. This amounts to a factor of *1.061 ± 0.010* (first-order grouped error) in redshift per unit luminosity distance when only the quadrupole component is retained. The public VizieR edition yields two more galaxies than the published shell after the same velocity cut and named outlier exclusions. The source of that difference remains unverified.

== Distance and sky coverage
On the fixed published axis, the quadrupole is $+0.0184 plus.minus 0.0042$ dex below $z=0.02$ (5,486 galaxies) and $-0.0043 plus.minus 0.0030$ dex above that boundary (6,494 galaxies). These errors allow residuals to correlate among members of the same catalogue group. The far-half coefficient alone is consistent with zero.

A separate comparison uses all five quadrupole coefficients and carries the uncertainty of both halves, including groups shared across the split. Transferring the near-half pattern to the far half gives $chi^2=59.98$ for five degrees of freedom. Its nominal $p=1.2 times 10^(-11)$ assumes independent groups. A whole-shell test of zero quadrupole gives $chi^2=48.16$ for five degrees of freedom under the same assumption. Four separate radial intercepts give 49.73. These are tests of an observed catalogue pattern under a specified error model.

Dropping one of twelve equal-area sky regions at a time moves the whole-shell axial estimate between 0.0027 and 0.0151 dex. The relative mix of distance indicators also matters. The Tully–Fisher and Fundamental Plane selections give 0.0075 ± 0.0030 and 0.0211 ± 0.0071 dex, respectively. Galaxies in different groups can share a flow or a calibration bias. Catalogue errors and within-group correlations alone cannot account for these effects.

#pagebreak()
= What does Hajduch predict?

The project's closed, isotropic dust example has three spatial dimensions, a local reference process, and a single curvature radius $a$ for a given local cycle count. Take two configurations of a small comoving tetrahedron. Every edge length changes by the same factor $s = a_2/a_1$. For any two edges $e$ and $f$ the finite prediction is
$ L_(e,2) L_(f,1) = L_(e,1) L_(f,2). $
This identity needs neither an absolute expansion rate nor synchronized distant clocks. In a region with isotropic emitters and isotropic light propagation, its symmetry implies *zero quadrupole* of the redshift–distance relation at fixed redshift. A common radial dependence can still enter a finite shell with uneven sampling. The radial-intercept check on page 2 addresses this effect approximately.

== Six distances and the missing physical input
For a locally flat tetrahedron, choose ship 0 as one vertex. The six squared distances determine the Gram matrix of its three outgoing edge vectors,
$ G_(i j) = (L_(0 i)^2 + L_(0 j)^2 - L_(i j)^2)/2. $
For a material displacement with edge coordinates $u$, the squared stretch over two configurations is $(u^T G_2 u)/(u^T G_1 u)$. This finite ratio is invariant under a consistent change of basis. Rational squared lengths and rational coordinates give a rational result. Uniform expansion gives $G_2=s^2 G_1$. Anisotropic deformation introduces a trace-free part which appears as a directional quadrupole at first order. The six links determine that deformation once both configurations are supplied. A dynamical prediction must calculate the second configuration from the first and from physical conditions at the boundary.

In the real catalogue we receive light from different emission events. Galaxies retain their own velocities relative to the background radiation. A small line-of-sight velocity $v$ changes $log_10 z$ by approximately $v/(c z ln 10)$ at low redshift. The data therefore constrain the combination of expansion and motion. Ordinary gravity with inhomogeneous matter permits such a pattern.

*Research outcome.* The catalogue provides a measured directional target and rules out transferring one constant observed quadrupole across the two subsamples under the stated errors. Hajduch currently supplies no independently determined field and velocity evolution for this volume or complete transport law for its luminosity distances. A comparison specific to the 5D proposal requires predicting those quantities from independent matter and boundary data and then sampling the predicted sky in the same directions as the catalogue.

#sub[The companion study contains the VizieR extract, exact selection, pixel and coefficient tables, covariance matrices, source code and reproduction instructions. Measurement sources: #data · #pub.]
