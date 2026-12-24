# What an excited atom can emit on a finite grid

The old extra-channel rule let an atom spend the same transition energy on a second set of photons with a short spatial period. Its predicted lifetimes are almost exactly half the measured values. The project already had an alternative local electromagnetic energy that assigns a large energy to a field alternating from cell to cell. Using that energy for both hydrogen and helium gives **1.596194 ns** for hydrogen and **99.694155 ps** for helium. No lifetime or downstream photon count sets the coupling. The optical comparison uses shared atomic inputs and a weak-coupling emission law. These observations exclude the equal extra width and have insufficient sensitivity to distinguish the revised rule from conventional electrodynamics. [Earlier field actions](derivation.md#changing-the-electromagnetic-field-law) · [Measured and calculated optical readings](quench.md)

| Published preparation | Measured lifetime | Finite field | Finite minus measured, in quoted errors | Ordinary length-form reference |
| --- | ---: | ---: | ---: | ---: |
| H, Bickel–Goodman foil | 1.600 ± 0.004 ns | 1.596194 ns | −0.952 | 1.596194 ns |
| H, Chupp et al. foil | 1.60 ± 0.01 ns | 1.596194 ns | −0.381 | 1.596194 ns |
| H, Kelley gas and electric quench | 1.555 ± 0.021 ns | 1.596194 ns | +1.962 | 1.596194 ns |
| He⁺, Drake et al. optical interference | 99.717 ± 0.075 ps | 99.694155 ps | −0.305 | 99.694152 ps |

The two foil experiments have different cascade and preparation uncertainties. The Kelley lifetime and downstream scans share a campaign. The helium lifetime comes from the same three optical runs that we also predict at detector level. The ordinary length-form values are the original lifetime references in the simulator. The optics study uses the references published for those detector settings. [Bickel and Goodman](https://doi.org/10.1103/PhysRev.148.1) · [Chupp, Dotchin and Pegg](https://doi.org/10.1103/PhysRev.175.44) · [Kelley thesis](https://scholarworks.montana.edu/server/api/core/bitstreams/1688fed3-372b-4ed8-b97f-9037237da4dd/content#page=140) · [Drake, Kwela and van Wijngaarden](https://doi.org/10.1103/PhysRevA.46.113)

## Physical inputs

Take a quiet cubic region with electric field on edges, magnetic flux through each elementary square, and an outgoing boundary. Each square stores energy proportional to the square of the directed circulation around it. The electric field energy is positive and quadratic. The model uses continuous proper time for the free field. At a vertex the electric dipole samples the mean of the two collinear neighbouring links. A magnetic dipole samples the mean of the four adjacent parallel faces. These are choices about what the material samples. The electromagnetic energy reduces to the usual Maxwell normalization at long wavelengths.

Use Coulomb bound states, measured charges and masses, two transverse photon polarizations, and weak emission into a vacuum that carries the photon away. Use the usual electric dipole strength, including the motion of the nucleus. For nuclear charge \(Ze\), nuclear mass \(M_n\), and electron mass \(m\), the relative-coordinate dipole has charge magnitude \(e(M_n+Zm)/(M_n+m)\). Take the point-dipole approximation for this source. The earlier resolved-current calculation gives 1.596215 ns and 99.699458 ps before recoil and a second channel. Its difference from the point-dipole input illustrates a material uncertainty beyond the refinement bound. [Atomic amplitudes and independent constants](../../../gravity/quantum_exchange/hydrogen_source/atom.py) · [Earlier resolved current](hydrogen.py)

Choose the common maximum resolution \(h_C=\hbar/(m_e c)=0.38616\) pm before computing the lifetimes. We also evaluate every spacing through one ordinary Bohr radius, 52.918 pm. These are model choices. The measurements do not identify a physical cell size. We use a bulk density of outgoing modes and a memoryless decay in proper time. A microscopic derivation of exponential decay and a finite-volume bound on returning radiation would require the absorber, box size and observation duration.

## Photon energy and recoil

Write \(K_i=2\sin(k_i h/2)/h\) in the first Brillouin zone. The transverse photon has \(\omega=c|\mathbf K|\). The recoiling ground-state atom has the opposite lattice momentum, with kinetic energy \(\hbar^2|\mathbf K|^2/(2M)\) and \(M=M_n+m\). This last dispersion specifies the motion of a composite body. Both terms are nonnegative. At any \(|k_i h|\geq\pi/2\), the photon alone costs at least \(\sqrt{2}\hbar c/h\). Even at one Bohr radius that exceeds 5.27 keV, while the H and He⁺ releases are 10.2 and 40.8 eV. A second low-energy photon shell cannot occur in this field law.

The material release is \(\Delta=3\mu c^2(Z\alpha)^2/8\) with reduced mass \(\mu\). With \(x=\Delta/(Mc^2)\), energy conservation gives the fraction \(r=\hbar\omega/\Delta=2/(1+\sqrt{1+2x})\). The photon density times the electric matrix element scales as \(\omega^3\). Integrating the energy constraint supplies another factor \(1/(1+xr)\). Thus the stationary electric-dipole width is the calibrated unretarded width times \(r^3 F_E(t)/(1+xr)\), where \(t=(h\omega/2c)^2\).

## Two angular moments and a bound for every direction

Let \(u_i=K_i^2/|\mathbf K|^2\), so \(\sum u_i=1\). Changing from lattice wave vector to \(\mathbf K\) gives \(J=\prod_i(1-tu_i)^{-1/2}\). The transverse projection and the squared mean-link or mean-face vertex give

\[
B_E=\tfrac12\sum_i(1-u_i)(1-tu_i),\qquad
B_M=\tfrac12\sum_i(1-u_i)\prod_{j\ne i}(1-tu_j).
\]

Cubic symmetry makes the integrated tensor proportional to the identity, even for an oriented dipole. Its scalar weights are \(F_E=\langle JB_E\rangle\) and \(F_M=\langle JB_M\rangle\), with uniform angular average in \(\mathbf K\). For \(0\leq t<1\), put \(L=t^3/(1-t)\). Two terms suffice for the bounds

\[
F_E=1+3t/10+7t^2/40+[-L/3,L],\qquad
F_M=1-3t/10-11t^2/280+[-L,5L/4].
\]

To see this, expand \(J\). Its coefficient at order \(n\) lies between zero and one because each single-factor binomial coefficient is at most one and the multinomial expansion of \((\sum u_i)^n\) dominates the product sum. The second coefficient is \(1/8+\sum u_i^2/4\). Electric averaging uses \(\langle\sum u_i^2\rangle=3/5\). For magnetic averaging the second vertex coefficient is \((1-\sum u_i^2)/4-3u_1u_2u_3/2\), and \(\langle u_1u_2u_3\rangle=1/105\). The linear electric vertex coefficient has magnitude at most \(1/3\), the linear magnetic one at most one and the quadratic magnetic one at most \(1/4\). Summing the bounded higher coefficients gives the displayed remainders. For electric emission \(B_E=1-bt\), \(0\leq b\leq1/3\) and \(J'/J\geq1/2\). Consequently \((JB_E)'\geq J(1-t)/6\), so the lifetime endpoints cover every finer grid.

| Maximum cell width | Maximum H lifetime change on subdivision | Maximum He⁺ change |
| --- | ---: | ---: |
| Reduced electron Compton wavelength | \(2.99\times10^{-11}\) relative | \(4.79\times10^{-10}\) relative |
| One Bohr radius | \(5.62\times10^{-7}\) relative | \(8.99\times10^{-6}\) relative |

## Fifteen field-free beam scans

The far detector sees an atom after proper time \(T=\Delta z/(\gamma v)\). The continuum-time survival is \(\exp(-T/\tau)\). The empty regions, position differences, on/off counts, and two independent speed calibrations come from Kelley. The conversion from laboratory speed to proper time is a shared kinematic input. At the quantum-beat speeds both laws explain 14 of 15 scans. On T22 6B the revised rule predicts **22.926%**, the ordinary theory **22.926%**, and the net count ratio is **20.975%** with simultaneous counting interval **19.252–22.781%**. The nominal accelerator setting gives **21.592%** and both theories pass all 15 on that calibration. The frozen doubled width misses all 15 on both. [Kelley, Tables 3–5](https://scholarworks.montana.edu/server/api/core/bitstreams/1688fed3-372b-4ed8-b97f-9037237da4dd/content#page=79) · [Beam speed calibration and counting intervals](beam_test/README.md) · [Every signed result](results/plaquette/beam.csv)

A finite step of duration \(\delta\) keeps the fraction \(1/(1+\delta/\tau)\) of the excited atoms and transfers the complement to the decayed population. This is a positive, probability-conserving numerical update. With \(a=\delta/\tau\), \(0\leq a-\log(1+a)\leq a^2/2\). Across a flight the excess log survival over exponential decay is between zero and \(T\delta_{\max}/(2\tau^2)\), including uneven steps. Steps of at most 1 ps certify every scan decision for every finer partition and every \(h\le h_C\). The largest certified changes are 0.000761 in log survival at beat speeds and 0.000798 at nominal settings. At most 4,063 equal steps suffice for any of the later scans. Unmodelled velocity distributions or geometry errors lie outside this numerical bound.

## Transfer to metastable ions

Hold the preceding fixed-nucleus \(2s\) material currents fixed, including their scalar relativistic correction to electric pair emission. The magnetic form factor depends on the magnitude of the lattice curl momentum. For two electric photons with energy shares \(y,1-y\), integrate each photon direction in turn. Cubic symmetry reduces both transverse tensors to scalars even when the polarizations are correlated. For every allowed frequency, the angular average obeys \(1\leq F_E(t)\leq(1-t)^{-1/2}\). The upper bound follows from \(B_E\leq1\) and \(\prod_i(1-tu_i)\geq1-t\). Since \([1-ty^2][1-t(1-y)^2]\geq1-t\), the product lies between one and \((1-t)^{-1/2}\) for the entire positive spectrum. Combining this with the finite magnetic interval preserves all eight preceding measured ion results at the same two-error criterion. Argon spans **3.4992679–3.4993071 ns** and the krypton magnetic fraction **0.3653542–0.3653872**. The fixed-nucleus approximation and the relativistic pair coefficient remain material assumptions. [Eight measurements, primary sources and earlier currents](../../electromagnetism/two_photon/current.md) · [Numerical intervals and replay](results/plaquette/replay.json)

Run from the project root.

~~~sh
python3 -S -m unittest simulator.test_plaquette_emission simulator.test_quench_readout simulator.test_parity
python3 -S -m simulator check --case helium-plaquette-lifetime --json
python3 -S -m simulator check --case hydrogen-plaquette-beam --json
python3 -S -m simulator check --case helium-quench-detector-ratios --json
~~~


To regenerate the two archived tables from the full reports, use the commands below. Each measurement and priority command returns status 1 while the suite contains open gaps.

~~~sh
mkdir -p build/plaquette-emission
python3 -m unittest discover -s simulator -t . > build/plaquette-emission/unit.log 2>&1
for prep in ideal stage-survival
do
    python3 -S -m simulator check --preparation "$prep" --json > "build/plaquette-emission/check-$prep.json"
    python3 -S -m simulator parity --preparation "$prep" --json > "build/plaquette-emission/parity-$prep.json"
done
python3 -S -m quantum.electron_current.radiation.plaquette_replay build/plaquette-emission build/plaquette-emission/regenerated
~~~
