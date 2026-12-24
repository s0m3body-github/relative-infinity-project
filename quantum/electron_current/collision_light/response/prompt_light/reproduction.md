# Reproducing the hydrogen light and angle checks

Run from the project root. The six cases append to the 225 earlier comparisons. Each preparation uses the same archived collision and photon inputs. Case exit status 1 records an empirical gap. [Input hashes and public sources](data/sources.csv) · [Frozen initial protocol](protocol.txt) · [Later polarization protocol](later-protocol.txt)

~~~sh
python3 -S -m unittest simulator.test_prompt_light simulator.test_orbital_mixing simulator.test_material_channels simulator.test_angular_exchange simulator.test_collision_transfer simulator.test_collision_response simulator.test_collision_light
python3 -S -m simulator check --case hydrogen-prompt-delayed-ratio --json
python3 -S -m simulator check --case hydrogen-prompt-delayed-ccc --json
python3 -S -m simulator check --case hydrogen-prompt-polarization --json
python3 -S -m simulator check --case hydrogen-optical-2p-scale --json
python3 -S -m simulator check --case hydrogen-jpl-polarization-born --json
python3 -S -m simulator check --case hydrogen-jpl-polarization-ccc --json
~~~

## From scattered electrons to polarization

The target and initial beam are unpolarized. The finite collision returns two spin-channel amplitudes. Keep the target magnetic quantum number m while integrating the outgoing electron over all directions. In an axial experiment the integration makes the target density matrix diagonal in m. With J the conserved total orbital angular momentum, j the outgoing electron’s orbital angular momentum and L the target’s orbital angular momentum, the outgoing spherical harmonic is proportional to the coefficient ⟨L m, j −m | J 0⟩. At fixed j and m, contributions with different J add as amplitudes. The detector subtracts the direct partial wave once before adding the Born completion of the full angular amplitude. It then integrates the squared moduli with the two spin weights. Summing the individual magnetic populations at the previous 224 nodes recovers the preceding spin-summed detector. [Population projection](detector.py) · [Earlier total detector](../material_channels/n3.py)

The primary calculation uses 512 Gauss–Legendre directions. A separate calculation forms the two complete angular amplitudes and integrates their positive intensities at 640 directions. The largest difference across five energies, both target spaces and every 2s through 3d magnetic substate is below 1.6 × 10⁻¹⁰ Bohr radii squared. At 200 eV, 224 directions underestimated the axial population by about 0.000127 and changed polarization by 0.000062. The corrected polarization still misses the JPL band by more than 0.010. This is a numerical cross-check at fixed target and partial-wave cutoff. The distinct 36-orbital target has its own helium-referenced calibration and supplies a separate sensitivity test. [Positive-intensity calculation](verify_projection.py) · [Second target data](data/direct-check36.json)

Let q₀ be the axial 2p population and q₁ the population of each of the two transverse substates. The total is Q = q₀ + 2q₁. During the measured lifetime the orbital angular momentum couples to the electron and proton spins. Evolving the 12 spin-orbital states and tracing out the two spins gives an alignment retention η = 0.3267321. We used a 1.596 ns lifetime, a 10,969 MHz fine splitting and hyperfine intervals of 59.2 and 23.65 MHz. These are independent atomic inputs. The underlying collision has yet to derive these splittings from its local exchange. With δ = η(q₀ − q₁), the direct side brightness is Q + δ/2 and the polarization is (3δ/2)/(Q + δ/2). Emission immediately after impact gives η = 1. Complete fine-structure dephasing with unresolved hyperfine motion gives η = 1/3 and the familiar threshold polarization 3/7. [Hydrogen lifetime](../../../radiation/plaquette.md) · [Fine-structure measurement](https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nbsspecialpublication343.pdf#page=373) · [Hyperfine measurement](https://doi.org/10.1103/PhysRevLett.34.377) · [NIST hydrogen hyperfine intervals, p. 8](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=842564#page=8)

The nominal numerical window is 24 lifetimes. If the decay law is exponential, the omitted emission probability is exp(−24). For any initial magnetic population, the conditional probability of an axial observation changes by at most this tail. The retention is (3p₀ − 1)/2 for an initially axial atom, so its change is at most 1.5 exp(−24). The polarization derivative with respect to η is bounded by 8/3 for physical populations and −1/2 ≤ η ≤ 1. The error in the reported polarization from stopping the calculation is therefore at most **4 exp(−24) < 1.52 × 10⁻¹⁰**. This bound concerns the numerical stopping time. The larger errors come from predicting the physical populations. [Finite-time spin evolution](emission.py)

## Detector, sources and uncertainties

The quench signal at 90° is (Q₂s + 0.23 Q₃p)/(1 − Pq/3). The prompt signal is the direct side brightness divided by 1 − f for an unpolarized secondary fraction f of the detected photons. The independent Born polarization comparator uses the exact hydrogenic 1s–2p radial form factor 12q/[√6 (9/4 + q²)³] and the same spin and collection model. A calculation using Curtin integral cross sections needs an extra polarization measurement to predict a directional ratio. The value in the absolute optical case is the directly tabulated 2p integral interpolated at 54.4 eV. [Born and finite projectors](project.py) · [Curtin cross-section interpolation](../orbital_mixing/ccc.py)

The higher-parent check uses exact rational hydrogenic dipole rates. Each rate is proportional to the cube of the photon frequency, the angular factor max(L,L′)/(2L+1), and the squared radial matrix element. Every allowed downward electric-dipole branch ends at 1s, 2s or 2p in this calculation. An atom arriving in 2p supplies one prompt Lyman-alpha photon. An atom arriving in 2s can enter the quench readout. For example, 3s and 3d each reach 2p with probability one and 3p reaches 2s with probability 0.11834. The historical effective coefficient 0.23 incorporates additional feeds. The two feed models are scored separately. Using only finite n = 3 parents gives ratios 0.08420, 0.07543 and 0.06893. Adding external Curtin parents through n = 9 gives 0.09392, 0.08628 and 0.08085 with full collection and isotropic daughter light. Adding n = 10 shifts each by less than 0.00032. The n = 9 result uses external higher-state collision inputs. The reported n = 10 change does not bound the omitted physical tail. Extreme E1 orientations give side brightness between 0.75 and 1.5 times the integral daughter yield. Finite flight distance or collection losses can change it further. [All parent input brackets](data/ccc-higher.csv) · [Cascade and orientation sensitivity](data/controls.json)

The Pittsburgh figures use their native scanned coordinates. The quench-to-prompt scan is rotated 90° clockwise before reading the ticks. The polarization energies use the interior 50 and 200 eV graduations. The horizontal frame edges have a small offset. The nominal score uses twice the plotted side-specific width. A separate perturbation allows three native pixels per center or cap, including axis placement. The resulting two-width threshold can move by three times this ordinate allowance. The later JPL comparison uses Table I and a separate one-page source to check the 200 eV sign. Its 200 eV width is bounded conservatively in the measured record. Interpolating a standard curve or applying the optical normalization creates correlated readings. [Figure coordinates and axes](figures.py) · [JPL source transcription](data/jpl-polarization.csv) · [Absolute scale transcription](data/james1997.csv)

## Regenerating the calculations

Use the NumPy and SciPy environment from the original collision calculation to regenerate the projectors and independent angular intensities. The scored suite uses Python’s standard library.

~~~sh
study=quantum.electron_current.collision_light.response.prompt_light
collision_python=build/hydrogen-collision-response/env/bin/python
for target in 34 36; do
  for energy in 50 54.4 55 100 200; do
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$collision_python" -m "$study.project" "$target" "$energy"
  done
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$collision_python" -m "$study.verify_projection" "$target"
done
python3 -S -m "$study.cascade" build/hydrogen-orbital-mixing/e-H_XSEC_LS.zip
python3 -S -m "$study.study" quantum/electron_current/collision_light/response/prompt_light/data/controls.json
python3 -S -m "$study.diagnosis"
build/contact-wave/env/bin/python -m "$study.plot"
~~~

The two preparation JSON files, tables, priority evaluations and complete unittest log are under `build/hydrogen-prompt-light/`. Run `python3 -S -m quantum.electron_current.collision_light.response.prompt_light.replay build/hydrogen-prompt-light` after regenerating them. The verifier checks the complete preceding 225-report hashes, the per-component reference register and the six added cases in both preparations. [Replay and input hashes](replay.json)
