# A clock forecast from a measured drive material

A central source sends equal light pulses through two thin graphene sheets. Most of the light reaches the outer masses and gives them opposite kicks. The model assumes each sheet and its frame retain the absorbed energy while the clock can still respond to it. Each sheet also reflects a little light back to the source. Those three outcomes change the gravity experienced by a separate clock whose flash is already on its way to a mirror.

**For the second pulse the flash returns earlier by $0.173374\,GE/c^5$ than with the drive off.** Here $E$ is the energy delivered to **each outer mass**. The forecast range is **−0.173601 to −0.173191** in those units. Changing when the energy is emitted while holding its total fixed makes this return **later than the original pulse’s return by $0.0275334\,GE/c^5$**. Both predictions use the same material calibration. Linearized GR with the same complete material source shares them. [Printable note](Hajduch_Calibrated_Drive.pdf) · [Frozen inputs and tests](protocol.json) · [Derivation](derivation.md)

| Clock observable | Nominal coefficient | Range from optical calibration and finite recoil |
| --- | ---: | ---: |
| Original symmetric pulse, drive on minus off | −0.20090722 | [−0.201172, −0.200698] |
| Second, later-peaking pulse, drive on minus off | **−0.17337379** | **[−0.173601, −0.173191]** |
| Second return minus original return | **+0.02753343** | **[+0.0275067, +0.0275706]** |

The empty clock, geometry, stored-energy law, carrier, transmitted energy and start and stop times are common. The new pulse rises more slowly and peaks later. The table treats the optical uncertainty as shared between the two runs. For a meter at the central output, the second coefficient per unit of **incident** energy is −0.16938619. This second normalization allows a check on how much the central source supplied. [Signed forecasts in both normalizations](results/forecast.json)

With perfectly transmitting sheets and the same energy delivered to the outer masses, changing the pulse alone gives **$+0.02697333\,GE/c^5$**. With the calibrated sheets the increase is **$+0.02753343\,GE/c^5$**. The additional **$+0.00056010\,GE/c^5$** comes from including the sheets and the extra light needed to deliver the same energy. The graph below shows the effect of the sheets on each return separately. [Transparent control and paired coefficients](results/forecast.json)

## What fixes the energy transfer

Nair and colleagues compared light transmitted by suspended monolayer graphene to a clear aperture. They report transmission $0.977\pm0.001$ from a visible-band average and reflectance below 0.001. We apply that band calibration at 633 nm and assume prompt scattering by a passive resistive sheet at normal incidence. Electromagnetic boundary conditions then give the nominal heat and reflection separately. For every $E$ reaching an outer mass, its sheet receives **0.0234045 $E$** as internal energy and sends **0.00013694 $E$** back to the centre. Those are respectively **2.2866% and 0.01338% of incident energy**. Allowing transmission and reflection to vary independently within the stated optical ranges gives retained energy **0.02147–0.02460 $E$** per sheet. These ranges propagate quoted optical information and the stated model assumptions. They carry no assigned confidence level for a new apparatus. [Nair et al., optical calibration](https://arxiv.org/pdf/0803.3718#page=3) · [Sheet law and local energy account](material.py)

An independent experimental check uses the substrate-corrected sheet conductance that Mak and colleagues obtained from other samples at 0.5–1.2 eV. The visible calibration predicts **62.13 μS**, with an optical range of 59.38–64.88 μS. They measured **61 ± 6 μS**. The interband reference gives 60.85 μS. Prediction minus measurement is +1.13 μS for the optical transfer and −0.15 μS for the interband reference. This comparison tests the conductivity transfer across samples and photon energies. The clock outcome remains a forecast. [Mak et al., experiment](https://doi.org/10.1103/PhysRevLett.101.196405) · [Simulator record](results/conductance.json)

![Predicted heat in a sheet for each pulse, alongside the additional return-time advance due to both sheets.](results/drive.png)

## A direct way to falsify the drive

A coating experiment measures steady light-to-heat conversion with an electrical heater. A separate monolayer-on-mica experiment finds an 18.44% change in visible emission when the pulse spacing changes. This constrains a model of the optical readout. The clock forecast assumes total energy stays in the sheet and frame while it can affect the returning flash. [Calorimetry reconstruction and pulse-pair test](photothermal/README.md)

Run each pulse in full and with the light cut at its local midpoint. Use separate electrical heater shots to calibrate a thermometer for the whole sheet and frame. Normalize its reading to the full energy deposited according to the optics. Dividing by the final thermometer reading would reproduce both target percentages even if half of every deposit escaped. The protocol gives the two signed energy comparisons, timing tolerance and the condition under which one late reading bounds all earlier losses. [Heat experiment and public datasets](heat.md)

Halfway through local illumination the sheet and frame should retain **50%** of the independently measured full optical deposit for the symmetric pulse and **1093/8192**, or **13.34%**, for the later pulse. The predicted deposited energies at that local event are 0.0117023 $E$ and 0.00312270 $E$. Integrating incident power and subtracting the transmitted and reflected powers gives the optical energy deposited at the sheet. A calorimetric measurement of the complete sheet and its freely moving frame tests how much actually stays there. The forecast requires containment for at most **$47T/72$ after first absorption**, where $T=L/c$ is the empty arm light time. For a 3 cm arm that is 65.3 ps. Internal transfer from electrons to lattice vibrations counts as retained energy. Measurements on suspended graphene find such carrier cooling within picoseconds. Total energy escaping this particular reservoir during the gate still requires its own measurement. [Timing and conservation proof](derivation.md#what-must-stay-inside-the-drive) · [Suspended graphene carrier cooling, Fig. 4](https://doi.org/10.1021/acsnano.0c10864)

The earlier three-reservoir example gives a sharper test. Halfway through the second pulse its published strength would put **0.05970 $E$** of extra energy in each outer reservoir. By then at most **0.003281 $E$** could have entered from the measured loss of light, even if every missing photon had stayed there. The proposed transfer needs over **18 times** that supply. In fact every positive storage term proportional to instantaneous launch power fails early enough if these passive optical ports are its only supply. This rules out that interpretation for this construction. A separately powered actuator or an independent coupling to curvature would require a different material specification. [Finite proof and numerical witness](derivation.md#a-passive-drive-rules-out-the-old-rate-law) · [Earlier finite-width example](../derivation.md#a-resolved-actuator-with-three-reservoirs)

The uncertainty range in the table covers the declared transmission and reflection ranges and $E/(mc^2)\le10^{-12}$ for each moving body. The calculation uses compact freely recoiling bodies, trapped deposited heat, a flat prompt optical response and first-order gravity. A finite transverse-size correction, external supports, delayed escape and nonlinear gravity require additional inputs for a physical device. In seconds the forecast amounts to about $-4.78\times10^{-54}$ per joule delivered to each end. The optical energy and heating measurements offer the accessible test of the drive. [Numerical bounds and independent integration](derivation.md#finite-recoil-and-numerical-checks)

From the project root the main forecast and the measured control use the standard library.

~~~sh
python3 -S -m unittest simulator.test_absorbing_drive
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.forecast --out build/absorbing-drive/forecast.json
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.optics
uv run --with numpy --with scipy python -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.direct
~~~
