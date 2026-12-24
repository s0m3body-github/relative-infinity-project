# What a micromirror's terminal capacitance measures

Kashani Ilkhechi, Martell and Zemp used a silicon micromirror with radius 30 µm, nominal vacuum gap 350 nm and bottom oxide thickness 50 nm. Their Fig. 10a gives central optical deflection; Fig. 10b gives six consecutive terminal capacitance sweeps measured with a Keithley 4200. Both use bias divided by the reported pull-in voltage of 29.6 V. This separate device supplies the direct displacement that the cold microwave apparatus lacked. The paper gives the measurement system and six curves but no capacitance test-tone frequency in this description or paired time stamps for the optical trace. [Published paper, §3.1.2 and Fig. 10](https://doi.org/10.3390/mi14010040)

The open PDF contains seven optical vertices and 59 electrical vertices per sweep. Use the plotted optical centers (21–100 nm) throughout. The text also describes a largest stable deflection of 160 nm. Substituting that number for the last Fig. 10a vertex would change the paired comparison. At the final electrical voltage the interpolated optical reading is 99.55 nm. Piecewise linear interpolation stays inside both recorded ranges. Vertical half-stroke widths are about 0.31 nm and 0.35 fF. The optical sampling is coarse near instability. Line widths, the cross-sweep spread and the unknown voltage alignment describe different sources of error. No point-level uncertainty or sampling covariance is published. [Optical coordinates](data/mirror_optical.csv) · [Six capacitance curves](data/mirror_electrical.csv)

## An absolute check on a rigid or bowed plate

Suppose the measured quantity is the geometric capacitance of one circular moving area plus a constant shunt. Let d = 350 + 50/3.9 nm be its effective gap for a nominal oxide relative permittivity of 3.9. Suppose 0 ≤ w(r) ≤ x throughout the disk, with x the optical center displacement. Integrating the local parallel-plate capacitance bounds the change from zero bias,

    ΔC ≤ ε₀πR² [1/(d−x) − 1/d].

The upper bound even grants zero initial deflection and final displacement x across the full disk. At the last common bias it is **26.09 fF**, rising to **28.43 fF** if the whole oxide thickness is omitted. The observed terminal increments over the six sweeps are **87.27–88.76 fF**. A constant shunt cancels from this comparison. The observed growth exceeds what even a uniformly displaced disk can produce under these assumptions. The bound applies to geometric parallel-plate capacitance of the specified area and gap. Fringing fields, moving or voltage-dependent parasitics, electrode coverage, and the electrical measurement protocol affect the mapping to the terminals.

If the small-signal measurement instead follows the mechanical equilibrium, it reads dQ/dV. With Q = V C_geo(x(V)), constant shunt and no built-in voltage, the terminal reading is C_geo + V dC_geo/dV. Integrating each measured trace from zero bias to V then recovers V C_geo(V). The corresponding changes in geometric capacitance are **16.44–16.99 fF**, within the bound. This is a conditional reinterpretation of the *same* electrical sweeps. At fixed potential this moving-capacitance term can grow sharply as the spring softens. The fit and the bound cannot identify the analyzer's actual operating frequency. [Sweep-by-sweep integrations and bounds](results/mirror_geometry.csv)

## Can the readings identify the surface profile?

Compare three fixed, axisymmetric displacement profiles over a full electrode. With a = x/d and z = 1−r²/R², the area average uses dz on [0,1]. A piston has equally moving area and C_geo/(ε₀πR²/d) = 1/(1−a). A parabolic surface w = xz gives −log(1−a)/a. A clamped bending trial profile w = xz² gives atanh(√a)/√a. These formulas include the pressure sag in x and assume an amplitude-independent profile. No moving-area gain is fit in the absolute comparison. The endpoint increments are 21.85, 9.58 and 6.23 fF, respectively. The inferred quasistatic increment lies between the first two. A terminal measurement integrates over the surface and many spatial profiles produce the same integral. [Absolute errors on six intervals and six sweeps](results/mirror_absolute_scores.csv)

For a common measured observable use the mean terminal capacitance between successive optical vertices. The fast-probe calculation averages C_geo on each segment with linearly interpolated x. The quasistatic calculation uses Δ(V C_geo)/ΔV exactly at the endpoints. For a shape comparison allow each candidate a constant baseline and a single gain. The planned lower-half calibration contains only the zero-bias optical vertex. Calibrate instead on zero bias and the first measured interval ending at V/V_pull-in = 0.5445, then score the remaining five intervals of all six sweeps. They share the same optical trace. RMS prediction errors are in fF.

| Assumed geometry | Fixed during the probe | Follows the probe |
| --- | ---: | ---: |
| Rigid piston | 12.92 | 24.49 |
| Parabolic | 14.18 | 18.33 |
| Clamped bending | 14.41 | 17.28 |
| Linear dependence of capacitance on centre displacement | 16.35 | 8.64 |

With a second calibration interval the corresponding RMS values for piston and clamped bending are 4.73 and 6.68 fF for a frozen membrane, 12.33 and 7.39 fF for a quasistatic one. Allowing a fitted gain can imply an effective area different from the optical disk. Profile ranking changes with the assumed readout physics. A calibrated probe frequency relative to the **biased** mechanical mode and an independently recorded surface profile would distinguish the alternatives more directly. In this archive the absolute bound decides more than ranking the fitted profiles. [Measured interval means and signed predictions](results/mirror_predictions.csv) · [Fit parameters and sensitivity](results/mirror_scores.csv)
