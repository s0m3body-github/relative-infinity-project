#set document(title:"Do supernova features stretch like light waves?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:19mm,top:20mm,bottom:20mm),footer:context text(size:9pt,fill:rgb("#53666c"))[Relative Infinity Project #h(1fr) Supernova signal spacing · #counter(page).display()])
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#21353a"))
#set par(leading:.62em,spacing:.72em)
#show heading.where(level:1): it => block(below:7pt,text(font:"Noto Sans",size:21pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:8pt,below:4pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#00685f"),it.body))
#show link: set text(fill:rgb("#00685f"))
#let sm(body)=text(size:10pt,fill:rgb("#43565d"),body)
#let paper=link("https://arxiv.org/html/2406.05050v2")[White et al., 2024]
#let data=link("https://github.com/des-science/DES-SN5YR")[DES five-year data release]
#let code=link("https://github.com/ryanwhite1/DES-Time-Dilation/tree/8ebec41f9a4c82dbccd0eaea700ac4ba91e5baca")[Published widths and reference fits]

= Do supernova features stretch like light waves?
#sm[Hajduch’s finite local model and the Dark Energy Survey · 29 November 2026]

An atomic line in a distant galaxy tells us by what factor a light wave has stretched. The rise and decline of a Type Ia supernova in the same galaxy offer a second measure, spanning days instead of optical cycles. A common transport law predicts that both stretch by $1+z$, where $z$ is the measured spectroscopic redshift.

We recovered the published exponent from 1,504 supernovae. A separate analysis of observer-date fluxes from the same survey finds broadening with redshift, with a lower exponent that varies with sample and wavelength selection. Standard relativistic propagation and the finite model under the assumptions on page 2 predict the same exponent. #paper · #data

#table(columns:(2.9fr,0.8fr,1.45fr),align:left,inset:6pt,stroke:0.4pt+rgb("#bac8c8"),
  [*Measurement*],[*Events*],[*Exponent*],
  [Reference-width reproduction],[1,504],[1.003 ± 0.005],
  [Free normalization, same widths],[1,504],[0.984 ± 0.016],
  [Direct observer-date widths],[698],[0.866 ± 0.038],
  [Narrower emitted wavelength range],[377],[0.948 ± 0.048],
)
#sm[Errors shown are statistical or regression errors. The collaboration also quotes a systematic error of 0.010 on its headline exponent. The direct-fit error budget and sample differ.]

#image("results/duration.png",width:100%)
#sm[Left: the observed widths, adjusted only to a common emitted wavelength using the fitted wavelength slope. Right: the released reference-curve dispersion as a function of trial exponent. Its minimum is at 0.966 on a grid spaced by 0.103. The points reuse events and their spacing gives no confidence interval.]

#pagebreak()
= A finite transport prediction

Use the cycles of a material process at the source and of an identical process at the receiver. In the homogeneous finite cosmology, light travels a physical length $ell$ per local cycle. If the spatial scale in a cell is $a$, one cycle advances the ray by $q=ell/a$ in comoving distance. For a finite sequence of stages, add $q$ times the cycle increment at each stage. Call the accumulated comoving advance $F$. The radial rule assumes that the crest of a wave and a change in the source luminosity take the same nondispersive path.

Let $e_1,e_2$ be two emissions and $r_1,r_2$ their arrivals. Each signal crosses the same comoving separation $X$, hence
$ F(r_1)-F(e_1) = X = F(r_2)-F(e_2). $
Subtract the equal path lengths. The total comoving advance during the two endpoint intervals is identical, so
$ (Delta C_r)/(Delta C_e) = (overline(q)_e)/(overline(q)_r). $
The bars denote means over local cycle increments. The subtraction removes any common counter origin. Homogeneity allows the stages to be represented by one history; the calculation uses no synchronized distant clocks. It is exact for rational piecewise-constant rates and rational cycle increments.

If each endpoint rate is effectively constant throughout the transient, two optical crests and two light-curve features acquire the same interval stretch. Conservation of phase relates the optical interval ratio to the observed $1+z$. The predicted width law is $w=(1+z)^b$ with *b = 1*. If an endpoint rate changes, the extrema of $q$ bound the stretch between $q_(e,min)/q_(r,max)$ and $q_(e,max)/q_(r,min)$. Image blending, chromatic delays and evolution of intrinsic supernova widths each affect the comparison.

== What the data supply
DES provides the arrival dates, fluxes and redshifts. It supplies no parallel observation of an individual explosion’s intrinsic duration. A population assumption is therefore necessary. If the mean intrinsic width at matched wavelength also scales as $(1+z)^e$, the measured exponent is $b+e$. The comparison tests the transport relation with redshift given. A theory that predicts the redshift itself would additionally need independent field evolution and matter data.

The companion calculation checked the fixed-exponent statistic with rational arithmetic on all published decimal width records. The resulting $chi^2$ lies in [2166.82078146, 2166.82079650] for 1,504 objects under the supplied per-band errors combined in quadrature. This bounds numerical evaluation, while the uncertainty from correlated reference curves and source diversity remains.

#pagebreak()
= What changes the inferred exponent?

The collaboration matched emitted wavelength bands and scanned the dispersion of reference curves over trial exponents. Its precise target-width fit then compressed those references by $1+z$. Recombining 4,587 released band widths yields $b=1.00288 plus.minus 0.00483$. Letting the dimensionless width normalization float gives $0.9839 plus.minus 0.0160$. The conditional precision fit and the freely scanned dispersion answer related questions. #paper · #code

== A separate width from each dated light curve
We selected the filter closest to a rest-frame central wavelength of 445 nm within 400–490 nm. We fitted the actual measured flux versus observer date near maximum light. A free peak, amplitude and two Gaussian scales for the rising and declining wings determine an observed full width at half maximum. No date interval is divided by $1+z$. Of the 1,542 candidates above the Ia-probability cut, 698 have wavelength, cadence, precision and peak coverage satisfying the specified criteria. They span redshifts 0.106–1.084.

A regression of log width on log$(1+z)$, allowing for wavelength and a free normalization, gives $b=0.866 plus.minus 0.038$. The central value is 3.5 regression standard errors below one. Those errors omit systematic effects from selection, changing source properties and the choice of light-curve shape. Restricting the band centres to 420–470 nm gives $0.948 plus.minus 0.048$. Allowing host stellar mass to affect the mean width gives $0.926 plus.minus 0.040$. The 90 spectroscopically confirmed events give $0.878 plus.minus 0.136$. Broad filters still sample different portions of a changing spectrum even when their centres agree.

== Matching the events and filters
For 697 objects, both methods supply a width in precisely the same filter. With the same free normalization, wavelength adjustment and object weights, the direct exponent is 0.859 and the reference-width exponent is 0.887. The paired difference is $-0.028 plus.minus 0.025$. Changing the published single-band weighted regression from fixed to free normalization on these 697 moves its exponent from 1.039 to 0.895. Thus the lower exponent also arises with the authors’ width measurements under different selection and normalization. These overlapping comparisons cannot establish a separate propagation effect.

*Conclusion.* A finite local propagation rule recovers the shared stretch relation under explicit physical assumptions. The measurements establish supernova broadening and the published precision result is reproducible. A distinct 5D correction would require a derived departure from common transport and an independent constraint on evolving source widths. The archive includes the measured inputs, fitted widths, numerical bounds, the figure and executable calculations.
