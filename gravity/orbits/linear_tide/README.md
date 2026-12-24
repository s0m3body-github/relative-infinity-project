# The steady pull the rotating wheel cannot measure

An extra point-mass pull proportional to separation leaves Hanford’s two- and three-tug amplitudes unchanged. In that case the extra force depends only on the source’s centre of mass. That centre stays fixed while the wheel turns. A planetary orbit poses a different question. Its closest approach to the Sun occurs in a slightly different direction on each revolution. A linear pull adds a small drift to that direction. [Hanford experiment and finite radial derivation](../../rotating_source/derivation.md#the-force-law-the-wheel-cannot-see)

## A measurement on a different physical record

Allow an extra relative acceleration $-\lambda\mathbf r$ between a planet and the Sun. We treat $\lambda$ as constant from Mars to Saturn. Positive $\lambda$ is inward. Mars’s estimated supplementary perihelion drift in EPM2011 is **−0.020 ± 0.037 milliarcseconds per century**. Using only Mars to set $\lambda$ gives **−0.314 ± 0.581** in the same units for Saturn. The uncertainty quoted on that prediction propagates the Mars error only. Zero extra force gives zero supplementary drift. Both sit inside each of the published Saturn ranges. [Mars and Saturn estimates, Table 5](https://arxiv.org/pdf/1306.5534#page=13) · [Second Saturn reduction, Table 5](https://arxiv.org/pdf/1108.5546)

| Saturn reduction | Published extra advance, mas/century | Mars forecast minus observed | Zero extra force minus observed | Inferred inward $\lambda$ interval, in $10^{-27}$ s⁻² |
| --- | ---: | ---: | ---: | ---: |
| EPM2011 | −0.32 ± 0.47 | +0.006 | +0.32 | [−1.05, +5.49] |
| INPOP10a | +0.15 ± 0.65 | −0.464 | −0.15 | [−5.55, +3.47] |

EPM2011 estimated its errors by varying the fitted parameter sets. INPOP10a gives a range in which the change in postfit residuals is below 5%. Its half-width is a compatibility tolerance. Both ephemerides use overlapping planetary and spacecraft data, and the Mars and Saturn EPM fits share a dynamical framework. The score asks whether the central forecasts lie in each publication’s stated range. The difference between EPM Saturn and the Mars forecast can have an error between approximately 0.11 and 1.05 mas/century under arbitrary Mars–Saturn error correlation. The reduction that happens to agree to 0.006 supplies no detection. [Published inputs and interval conventions](precession.csv) · [Signed residuals and coefficient ranges](results.csv)

The range archive now supplies a direct follow-up. Fitting the early Saturn orbit and forecasting 86 later Cassini reductions gives median errors of 60.8 m for the Mars coefficient and 58.0 m for zero extra pull. The direct model difference reaches 8.54 m. Both miss the 30 m project criterion and the freely fitted tide depends on the conventional calibrations. [Two-leg reconstruction and sensitivity checks](cassini/README.md)

## How the projection works

For a Kepler orbit of semimajor axis $a$, eccentricity $e$, mean motion $n$ and true anomaly $\nu$, a small radial acceleration $A_r$ gives
$$
 \dot\varpi=-\frac{\sqrt{1-e^2}}{nae} A_r\cos\nu.
$$
Write $r\cos\nu=a(\cos E-e)$ in eccentric anomaly $E$, with time weight $1-e\cos E$. Its orbit average is $-3ae/2$. For $A_r=-\lambda r$, this gives the first-order secular rate
$$
 \langle\dot\varpi\rangle=-\frac{3\lambda}{2n}\sqrt{1-e^2}.
$$
Thus the unusual advance on Mars sets one coefficient and the period and eccentricity of Saturn predict the other rate. For the conversion we use JPL’s approximate J2000 elements and subtract the perihelion rate from the mean longitude rate to obtain the nominal mean motion. The elements enter the first-order transfer factor of 15.69693. They do not substitute for either ephemeris fit. [JPL Table 1 and element definitions](https://ssd.jpl.nasa.gov/planets/approx_pos.html) · [Numbers used](elements.csv) · [Projection and scoring](precession.py)

These are residuals *after* standard relativistic and planetary effects were modeled. The coefficient constrained here is an effective isotropic radial gradient over these orbits. A uniform local mass density would also generate a linear acceleration. In a finite group of bodies with a universal mass-weighted linear pair force, the relative coefficient is the pair coupling times the group’s total mass. Distinguishing those origins, or transferring the coefficient to metre separations, needs further physical input. The Hanford null applies regardless of the coefficient at the wheel. A direct fit to tracking observables with the trial term and correlated background parameters would test how much of a true disturbance the published supplementary advances retain. [Original ephemeris model and density interpretation](https://arxiv.org/abs/1306.5534)

From the project root run the following using the Python standard library.

~~~sh
python3 -S -m gravity.orbits.linear_tide.precession --out build/hanford-rotor/planet-transfer.csv
python3 -S -m simulator check --case saturn-linear-tide --table
~~~
