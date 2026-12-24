#set document(title:"How fast does a distant supernova age?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:20mm,top:18mm,bottom:20mm),footer:context text(size:9pt,fill:rgb("#506369"))[Relative Infinity Project #h(1fr) Spectral aging · #counter(page).display()])
#set text(font:"Libertinus Serif",size:11.8pt,fill:rgb("#20343a"))
#set par(leading:.58em,spacing:.70em)
#show heading.where(level:1): it => block(below:7pt,text(font:"Noto Sans",size:22pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:7pt,below:4pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#00665c"),it.body))
#show link: set text(fill:rgb("#00665c"))
#let sm(body)=text(size:10pt,fill:rgb("#445960"),body)
#let paper=link("https://arxiv.org/abs/0804.3595")[Blondin et al., 2008]
#let des=link("https://arxiv.org/abs/2406.05050")[White et al., 2024]
#let snid=link("https://people.lam.fr/blondin.stephane/software/snid/")[SNID templates]
#let osc=link("https://arxiv.org/abs/1605.01054")[Open Supernova Catalog]

= How fast does a distant supernova age?
#sm[Hajduch’s finite transport rule tested with measured Type Ia spectra · 29 November 2026]

As a Type Ia supernova evolves, the pattern of absorption features in its spectrum changes. Compare that pattern on two nights with spectra of nearby explosions and one can ask how many days the source appears to have aged. An observer can make this measurement without synchronizing a clock at the explosion with a clock on Earth.

*We recovered 35 dated spectral ages for 13 distant explosions.* After calibration on 22 nearby objects, the finite transport rule predicts their aging rates within the published measurement errors. A model in which distant explosions show no dilation fits poorly. An additional reconstruction starting from flux spectra gives wider uncertainties and illustrates how much precision depends on the age estimator. #paper

#image("results/spectral_aging.png",width:100%)
#sm[*Left.* Each distant point represents one explosion with a rate reconstructed from its published ages. Curves use nearby calibration. *Right.* Each interval comes from assigning new ages to measured spectra without supplying observation dates to the matcher. Zero represents equality of the two mean rates after the indicated stretch correction.]

== What is being tested?
In the project’s homogeneous finite model, two emissions and their receptions give four local events. Each signal traverses the same comoving path. Subtract their finite sums of distance advances and the advance between emissions equals that between receptions. If phase is preserved, propagation is achromatic and endpoint rates are stable over the event, both intervals and individual wave crests acquire the same stretch. The observed optical redshift supplies that factor, $1+z$. With comparable intrinsic evolution the apparent rate is $r=A/(1+z)^b$, with $b=1$. General relativity for homogeneous expansion gives the same observable. The calibration $A$ accounts for the scale of the spectral-age measurement. #paper

#pagebreak()
= From three spectra to one aging rate
SN 2001go has redshift 0.552. Its spectra give a direct example of the information entering the test. Spectral age is measured in days relative to the template’s brightness maximum. The arbitrary origin cancels when estimating elapsed age. #paper

#table(columns:(1.5fr,1fr,1fr,1fr),align:center,inset:6pt,stroke:0.4pt+rgb("#bcc9c8"),
  [*Observer days elapsed*],[0.00],[5.99],[37.47],
  [*Spectral age (days)*],[7.9 ± 2.3],[9.8 ± 1.7],[31.2 ± 1.6])
The slope with a free intercept is *0.651 ± 0.062 spectral days per observer day*. The common-transport prediction with a scale calibrated on nearby events is 0.625. For every distant object we calculate the weighted slope and its conditional variance with exact fractions from the published decimal ages, dates and errors. The 13 computed slopes agree with the published rates to within 0.0024.

== A prediction calibrated nearby
For each fixed exponent we fit one normalization to the 22 nearby rates, then predict all 13 distant rates. The shared variance of that normalization induces covariance between every pair of predictions. The quadratic residual uses the full predictive covariance and has 13 degrees of freedom under the stated Gaussian error model.

#table(columns:(2fr,.85fr,1.2fr,1.0fr),align:left,inset:6pt,stroke:0.4pt+rgb("#bcc9c8"),
  [*Prediction*],[*Exponent*],[*Distant χ²*],[*Upper-tail p*],
  [Finite transport and GR],[1],[4.54],[0.984],
  [Earlier DES direct fit],[0.866],[3.32],[0.997],
  [No dilation],[0],[59.90],[5.47 × 10⁻⁸])
#sm[For the finite rule the nearby normalization is 0.9705 ± 0.0199. The DES figure of 0.866 is the project’s earlier fit to observer-date light curves. The DES collaboration’s published stretch exponent is 1.003 ± 0.005 statistical ± 0.010 systematic. #des]

Fitting the normalization and exponent together gives *b = 0.868*, with a formal 95% profile interval of *0.632 to 1.116*. Both 1 and 0.866 fall inside. Fixing the normalization to unity, as in the publication, gives 0.968 across all objects, reproducing its reported 0.97. Restricting the fixed-prediction test to the ten distant events with host-galaxy redshifts gives χ² = 3.42 for ten degrees of freedom.

The distant residuals are unusually small compared with the published uncertainties. Their full template-induced covariance is unavailable. The table propagates the shared calibration error and treats the other quoted errors as independent. Its probabilities are conditional on those assumptions. #paper

#pagebreak()
= Repeating the test from measured flux
We assigned each spectrum an age using only its flux pattern in the emitted 3900–5200 Å window. Measured redshift converts observed wavelengths into emitted wavelengths. Dates identify exposures and enter the later slope fit. The age matcher itself receives neither the target date nor its elapsed days. Nearby training phases are timed from observed brightness maxima and carry the library’s local redshift correction. #paper · #snid

We excluded all 22 controls and 13 distant targets from the comparison library. The remaining 225 template supernovae supplied 1,679 dated reference spectra. Each template object contributed its single best-matching epoch. The estimated age was the median phase of the five best distinct objects. We required at least two good spectra spanning ten observer days. Archived data met these requirements for 22 nearby and nine distant supernovae, with 282 and 24 spectra respectively. When a nearby object was held out from the rate calibration, the pooled age residual after fitting each object’s origin was 2.52 days RMS. #osc · #snid

== How much do the templates matter?
For each object we multiplied its fitted rate by $(1+z)^b$, then subtracted the nearby group mean from the distant group mean. Comparable intrinsic rates predict a difference of zero. In each of 2,000 bootstrap draws the same resampled library was used for every spectrum. We then resampled explosions within each group. That preserves error correlations from shared template objects.

#table(columns:(1fr,1.5fr,1.5fr),align:left,inset:6pt,stroke:0.4pt+rgb("#bcc9c8"),
  [*Exponent*],[*Rate difference*],[*95% bootstrap interval*],
  [1],[+0.126],[−0.246 to +0.499],
  [0.866],[+0.078],[−0.278 to +0.437],
  [0],[−0.190],[−0.476 to +0.107])
With $b=1$, resampling only template objects gives a standard error of 0.080 on the difference. Including explosion sampling gives 0.193. The recovered flux sample therefore has insufficient precision even to exclude zero dilation by itself. Phase coverage, spectral noise, population changes and common errors in the template labels remain sources of uncertainty. The two analyses share supernovae.

== What the measurements establish
The published spectral ages support the conditional prediction that the separation between two stages of a distant explosion stretches like the light waves carrying their spectra. A locally defined sequence of physical changes is compatible with these data. Which dynamics produced the redshift, and whether a fifth dimension plays any role, remain open.

#sm[Measurements and calibration are credited by exposure in the companion dataset. #link("https://doi.org/10.3847/0067-0049/224/1/3")[ESSENCE spectra] · #link("https://arxiv.org/abs/1203.4832")[CfA spectra] · #osc · #snid. This research has made use of the CfA Supernova Archive, which is funded in part by the National Science Foundation through grant AST 0907903.]
