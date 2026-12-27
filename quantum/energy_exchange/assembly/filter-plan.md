# Can one local hop suppress association in the even sector too?

The [node experiment](nodes.json) found that adding +2 at the triple reduced the even yield at $U=-2$. Analysis of the six terms of the trial Bethe wave gives the on-site residual per unit amplitude $R=2U^2/(E-2\cos P)$, with total momentum $P$ and energy $E$ in hopping units. For $P=0$, multiply all hops entering or leaving a triple by the same real $g$, and add $W$ on the triple. Adjust the trial amplitude there by $1/g$ to leave every other equation alone. Its residual times $g$ in the original normalization is

$$D=g^2 R+(1-g^2)(3U-E)+W.$$

At $U=-2$, the choices $(g,W)=(1,2)$ and $(\sqrt2,0)$ give $2(E+2)/(E-2)$ and $(E+2)^2/(E-2)$ respectively. Test the latter prediction before tuning anything. Doubling a squared hopping matrix element could broaden a zero of formation while leaving every isolated pair unchanged. The effect would be special to the chosen energy and momentum.

* Independently evaluate the residual on the infinite line at and away from zero momentum. Test the implementation on small rings by an independent exponential, on the odd input and under reversal. Preserve a detuned adverse case.
* Use the even launch of the [phase study](phase-plan.md) with $\theta=0.40$, additionally multiplying its free spectrum by $\exp[-(E-E_c)^2/(4w^2)]$ before normalization. Use $E_c=-2$, $w=0.20,0.12,0.08,0.05$, $T=96,N=1024$ and $T=72,N=768$. Repeat the narrowest with a larger ring and a longer flight. For detuning use $E_c=-1.65$, $w=0.05$. Compare both perturbations to plain dynamics. Retain all initial bound tails. Use the same packets throughout. No fitted compensation or energy read by the evolution.
* Compare the separated weight at $1.5T,2T$ to the plain result at that bandwidth. Expect more rapid suppression for the modified hop as $w$ falls, conditional on a regular radiative response at the zero. Check the actual initial free energy distribution and second and fourth moments about the zero. A double zero of the residual itself makes no claim about the precise exponent for finite packets or about a possible scattering pole.

## Separate check of the printed reference

In the [measured walks](walks.json) the theory row of Fig. 3 differs from the calculation with the printed fitted parameters, especially I. Diagnose only the paper's theory row. Compare rounding, holding $U/J$ fixed, reported durations, and a two-parameter inverse fit to colours with withheld cells. The image constrains $Jt,Ut$ up to ambiguities. No inferred parameter can replace an independent calibration or improve the measured score.
