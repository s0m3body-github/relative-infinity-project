"""Published measurements as ordinary unittest cases for the reference model."""

from unittest import TestCase

from .evidence import evaluate


class PublishedMeasurements(TestCase):
    def test_hydrogen_distorted_returns(self):
        from quantum.electron_current.collision_light.response.distorted_return import CASES
        for case in CASES:
            with self.subTest(case=case):
                self.check_record(case)

    def test_hydrogen_separated_returns(self):
        from quantum.electron_current.collision_light.response.separated_pair import CASES
        for case in CASES:
            with self.subTest(case=case):
                self.check_record(case)

    def test_singlet_contact_optical_and_resolved_counts(self):
        from quantum.electron_current.collision_light.response.pair_contact import CASES

        for case in CASES:
            with self.subTest(case=case):
                self.check_record(case)

    def test_seeded_hydrogen_collision(self):
        from quantum.electron_current.collision_light.response.spectral_target import CASES

        for case in CASES:
            with self.subTest(case=case):
                self.check_record(case)

    def test_white_dwarf_gravity_clock_and_velocities(self):
        for case in ("j1539-junction-surface-gravity", "j0651-quarter-stellar-clock", "j1539-keck-line-velocities"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_hydrogen_collision_counts(self):
        for case in ("hydrogen-elastic-flux", "hydrogen-target-ratio",
                     "hydrogen-target-elastic-flux", "hydrogen-mixture-excitation",
                     "hydrogen-mixture-calibrated-ratio", "hydrogen-calibrated-excitation-angle",
                     "hydrogen-charge-return-excitation", "hydrogen-charge-return-ratio",
                     "hydrogen-charge-return-orbitals", "hydrogen-orbital-return-excitation",
                     "hydrogen-orbital-return-ratio", "hydrogen-orbital-return-orbitals",
                     "hydrogen-orbital-return-correlation", "hydrogen-contact-return-excitation",
                     "hydrogen-contact-return-ratio", "hydrogen-contact-return-orbitals",
                     "hydrogen-contact-return-correlation", "hydrogen-contact-return-50ev",
                     "hydrogen-williams-photon-two-sd", "hydrogen-williams-orbitals-two-sd",
                     "hydrogen-williams-summed-two-sd", "hydrogen-resolved-n3-raw",
                     "hydrogen-resolved-n3-uniform", "hydrogen-resolved-n3-coulomb",
                     "hydrogen-resolved-n3-raw-total", "hydrogen-resolved-n3-uniform-total",
                     "hydrogen-resolved-n3-coulomb-total", "hydrogen-material-s-over-p",
                     "hydrogen-material-p-over-total", "hydrogen-material-p-total",
                     "hydrogen-material-mixed-s-over-p", "hydrogen-metastable-quench-yield", "hydrogen-metastable-quench-ccc",
                     "hydrogen-prompt-delayed-ratio", "hydrogen-prompt-delayed-ccc",
                     "hydrogen-prompt-polarization", "hydrogen-optical-2p-scale",
                     "hydrogen-jpl-polarization-born", "hydrogen-jpl-polarization-ccc"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_cubic_light_field(self):
        for case in ("hydrogen-plaquette-lifetime", "helium-plaquette-lifetime", "hydrogen-plaquette-beam",
                     "helium-quench-asymmetry", "helium-quench-detector-ratios"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_hydrogenic_transition_current(self):
        for case in ("hydrogenic-current-helium-rate", "hydrogenic-current-ion-lifetimes",
                     "hydrogenic-current-heavy-lifetimes", "krypton-magnetic-branch"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_j0348_inclination_and_parkes_orbit(self):
        for case in ("j0348-shapiro-inclination", "j0348-parkes-projected-axis"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_binary_stress_overlaps(self):
        for case in ("j0348-overlap-radiation", "j0651-overlap-radiation",
                     "j0651-overlap-arrivals"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_binary_stellar_profiles(self):
        for case in ("j0651-structured-radiation", "j0348-structured-radiation",
                     "j2222-structured-radiation"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_binary_stellar_loads(self):
        for case in ("j0651-load-radiation", "j0348-load-radiation",
                     "j1012-load-vlbi", "j1012-load-epta"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_binary_source_delay(self):
        for case in ("b1913-crossing-delay", "b1913-calibrated-delay", "j1757-crossing-delay",
                     "j1757-calibrated-delay", "j0348-material-delay", "j0651-material-delay",
                     "j1539-material-surface-gravity", "j0651-ztf-frozen-delay"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_j0348_spectra_and_parallax(self):
        for case in ("j0348-spectrum-decay", "j0348-spectrum-scalar-decay", "j0348-geometric-parallax"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_directional_binary_radiation(self):
        for case in ("j1738-directional-radiation", "j0651-directional-eclipse",
                     "j0737-two-orbits", "j0348-optical-decay"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_binary_scalar_radiation(self):
        for case in ("j1738-scalar-radiation", "j0651-scalar-eclipse"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_relative_shell_and_m87(self):
        for case in ("j0337-ratio-exchange", "m87-ratio-exchange-shadow"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_lunar_log_exchange(self):
        self.check_record("lunar-log-exchange")

    def test_stanford_ring_phase(self):
        for case in ("stanford-ring-wide", "stanford-ring-narrow", "stanford-ring-beyond",
                     "stanford-ring-bragg-wide", "stanford-ring-bragg-narrow", "stanford-ring-bragg-beyond",
                     "stanford-path-population"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_strontium_clock_gradients(self):
        for case in ("boulder-strontium-clock-gradient", "madison-strontium-clock-gradient"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_strong_fall_and_shadow(self):
        for case in ("j0337-reciprocal-fall", "sgra-universal-clock-shadow", "lunar-scalar-inertia"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_mercury_linear_clock(self):
        self.check_record("mercury-linear-clock")

    def test_hydrogen_beam_survival(self):
        self.check_record("hydrogen-beam-survival")

    def test_methanol_electron_history(self):
        self.check_record("methanol-electron-history")

    def test_electron_supplies(self):
        for case in ("rubidium-thermal-photon-work", "quasar-hydrogen-electron-oscillator",
                     "ytterbium-drift-electron-oscillator"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_electron_field_galaxy_growth(self):
        self.check_record("desi-electron-field-growth")

    def test_electron_field_lensing(self):
        self.check_record("act-electron-field-lensing")

    def test_clock_and_differential_fall(self):
        for case in ("optical-fountain-electron-drift", "strontium-solar-electron-field",
                     "microscope-electron-force-drift"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_spt_electron_scale(self):
        self.check_record("spt-electron-scale")

    def test_firas_electron_energy(self):
        self.check_record("firas-electron-energy")

    def test_desi_acoustic_ruler(self):
        self.check_record("desi-acoustic-ruler")

    def test_hydrogen_exchange_ratio(self):
        self.check_record("hydrogen-exchange-ratio")

    def test_hydrogen_exchange_angle(self):
        self.check_record("hydrogen-exchange-angle")

    def test_hydrogen_exchange_lifetime(self):
        self.check_record("hydrogen-exchange-lifetime")

    def test_deuterium_impact_photon_stokes(self):
        self.check_record("deuterium-impact-photon-stokes")

    def test_hydrogen_impact_photon_correlation(self):
        self.check_record("hydrogen-impact-photon-correlation")

    def test_hydrogen_extra_width(self):
        self.check_record("hydrogen-extra-width")

    def test_helium_ion_extra_width(self):
        self.check_record("helium-ion-extra-width")

    def test_hydrogen_impact_angle(self):
        self.check_record("hydrogen-impact-angle")

    def test_hydrogen_impact_ratio(self):
        self.check_record("hydrogen-impact-ratio")

    def test_collective_qubit_coupling(self):
        self.check_record("collective-qubit-coupling")

    def test_s2_moving_clock(self):
        self.check_record("s2-moving-clock")

    def test_microwave_mirror_phase(self):
        self.check_record("microwave-mirror-phase")

    def test_giant_atom_port_lifetime(self):
        self.check_record("giant-atom-port-lifetime")

    def test_sgr_a_shadow_size(self):
        self.check_record("sgr-a-shadow-size")

    def test_mercury_perihelion(self):
        self.check_record("mercury-perihelion")

    def test_mercury_range(self):
        self.check_record("mercury-range")

    def test_lunar_echo_forecast(self):
        self.check_record("lunar-echo-forecast")

    def test_lunar_quadrupole(self):
        self.check_record("lunar-echo-quadrupole")

    def test_spin_detuning_reversal(self):
        self.check_record("spin-detuning-reversal")

    def test_lunar_rigid_rotation(self):
        self.check_record("lunar-rigid-rotation")

    def test_lunar_combined_rotation(self):
        self.check_record("lunar-combined-rotation")

    def test_lunar_interior_rotation(self):
        self.check_record("lunar-interior-rotation")

    def test_gpb_geodetic_drift(self):
        self.check_record("gpb-geodetic-drift")

    def test_microscope_material_fall(self):
        self.check_record("microscope-material-fall")

    def test_seattle_material_free_fall(self):
        self.check_record("be-ti-material-fall")

    def test_rubidium_isotope_free_fall(self):
        self.check_record("rb-isotope-material-fall")

    def test_held_caesium_source_phase(self):
        self.check_record("held-caesium-source-phase")

    def test_pound_snider_stationary_shift(self):
        self.check_record("pound-snider-stationary-shift")

    def test_optical_exchange_bands(self):
        self.check_record("fiber-exchange-bands")

    def test_hd_binding_mass(self):
        self.check_record("hd-molecular-binding-mass")

    def test_h2_binding_mass(self):
        self.check_record("h2-molecular-binding-mass")

    def test_rubidium_potassium_free_fall(self):
        self.check_record("rb-k-shell-fall")

    def test_hydrogen_optical_season(self):
        self.check_record("hydrogen-optical-season")

    def test_hydrogen_6p_seasonal_lines(self):
        self.check_record("hydrogen-6p-seasonal-lines")

    def test_hydrogen_8d_seasonal_line(self):
        self.check_record("hydrogen-8d-seasonal-line")

    def test_hydrogen_8s_8d_repetition(self):
        self.check_record("hydrogen-8s-8d-repetition")

    def test_solar_hydrogen_continuum_window(self):
        self.check_record("solar-hydrogen-continuum-window")

    def test_hydrogen_rydberg_series_spacing(self):
        self.check_record("hydrogen-rydberg-series-spacing")

    def test_hydrogen_circular_ramsey_dates(self):
        self.check_record("hydrogen-circular-ramsey-dates")

    def test_hydrogen_rydberg_stark_centres(self):
        self.check_record("hydrogen-rydberg-stark-centres")

    def test_hydrogen_lamb_season(self):
        self.check_record("hydrogen-lamb-season")

    def test_hydrogen_3s_low_pressure_repeat(self):
        self.check_record("hydrogen-3s-low-pressure-repeat")

    def test_hydrogen_photoionization_cross_section(self):
        self.check_record("hydrogen-photoionization-cross-section")

    def test_hydrogen_maser_caesium_season(self):
        self.check_record("hydrogen-maser-caesium-season")

    def test_galileo_hydrogen_redshift(self):
        self.check_record("galileo-hydrogen-redshift")

    def test_lunar_axis_apache(self):
        self.check_record("lunar-axis-apache")

    def test_lunar_axis_grasse(self):
        self.check_record("lunar-axis-grasse")

    def test_spin_matched_exposure(self):
        self.check_record("spin-matched-exposure")

    def test_spin_pulse_exposure(self):
        self.check_record("spin-pulse-exposure")

    def test_spin_thermal_transfer(self):
        self.check_record("spin-thermal-transfer")

    def test_spin_pulse_recovery(self):
        self.check_record("spin-pulse-recovery")

    def test_finite_source_gravity(self):
        for case in ("gold-sphere-force-shape", "gold-sphere-gravity-transfer", "lead-pendulum-gradient-sum"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_hanford_rotor_and_cross_arm_calibration(self):
        for case in ("hanford-rotor-2f", "hanford-rotor-3f", "hanford-gravity-light"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_saturn_linear_tide(self):
        self.check_record("saturn-linear-tide")

    def test_gw170817_hanford_quadratures(self):
        self.check_record("gw170817-hanford-quadratures")

    def test_virgo_rotor_phase(self):
        self.check_record("virgo-rotor-phase")

    def test_rotating_bars_directional_phase(self):
        self.check_record("rotating-bars-directional-phase")

    def test_j0651_eclipse_arrivals(self):
        self.check_record("j0651-eclipse-arrivals")

    def test_graphene_drive_conductance(self):
        self.check_record("graphene-drive-conductance")

    def test_graphene_photothermal_yield(self):
        self.check_record("graphene-photothermal-yield")

    def test_graphene_pulse_pair_emission(self):
        self.check_record("graphene-pulse-pair-emission")

    def test_laser_calorimeter_guard(self):
        self.check_record("laser-calorimeter-guard")

    def test_gpb_frame_dragging(self):
        self.check_record("gpb-frame-dragging")

    def test_lares_combined_nodes(self):
        self.check_record("lares-combined-nodes")

    def test_earth_moon_differential_fall(self):
        self.check_record("earth-moon-differential-fall")

    def test_cassini_echo_tide(self):
        self.check_record("cassini-echo-tide")

    def test_solar_shell_work(self):
        for case in ("vlba-solar-shell-work", "solar-mass-loss-epm", "solar-mass-loss-messenger"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_material_tides(self):
        for case in ("molten-drop-shape-modes", "lunar-tide-height", "lunar-tide-degree-three", "lunar-tide-angular-orders", "lunar-tide-april-arcs"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_solar_eclipse_deflection(self):
        self.check_record("solar-eclipse-deflection")

    def test_solar_eclipse_star_shifts(self):
        self.check_record("solar-eclipse-star-shifts")

    def test_gravity_probe_a(self):
        self.check_record("gravity-probe-a-clock")

    def check_record(self, case):
        (report,) = evaluate(case=case)
        self.assertEqual(
            report["status"], "PASS", msg=f"{report['criterion']} {report['metrics']}"
        )

    def test_molecular_thermal(self):
        for model in ("shared", "free", "profile-measured", "profile-pulses"):
            with self.subTest(model=model):
                self.check_record("molecular-thermal-" + model)

    def test_molecular_phase_observables(self):
        for case in ("rbcs-population-phase", "rbcs-parity-phase"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_proton_receiver_measurements(self):
        for case in ("proton-phase-readout", "proton-echo-reference", "proton-echo-precession"):
            with self.subTest(case=case):
                self.check_record(case)

    def test_calcium_ion_phase_cycle(self):
        self.check_record("calcium-ion-phase-cycle")

    def test_molecular_mixed_input(self):
        self.check_record("molecular-mixed-input")

    def test_molecular_qutrit(self):
        for case in ("A", "B", "plain", "populations"):
            with self.subTest(case=case):
                self.check_record("molecular-qutrit-" + case)

    def test_diamond_spin_orientation(self):
        self.check_record("diamond-spin-orientation")

    def test_diamond_spin_routes(self):
        self.check_record("diamond-spin-routes")

    def test_diamond_detuning_mirror(self):
        self.check_record("diamond-detuning-mirror")

    def test_diamond_detuning_phase(self):
        self.check_record("diamond-detuning-phase")

    def test_diamond_detuning_ramsey(self):
        self.check_record("diamond-detuning-ramsey")

    def test_diamond_returns_published(self):
        self.check_record("diamond-returns-published")

    def test_diamond_returns_additional(self):
        self.check_record("diamond-returns-additional")

    def test_swap_revival(self):
        self.check_record("swap-revival")

    def test_transferred_phase(self):
        self.check_record("transferred-phase")

    def test_raised_clock(self):
        self.check_record("raised-clock")

    def test_photon_number_timing(self):
        self.check_record("photon-number-timing")

    def test_neutron_rabi_spectrum(self):
        self.check_record("neutron-rabi-2012")

    def test_neutron_commissioning_spectrum(self):
        self.check_record("neutron-spectrum-2018")

    def test_neutron_ramsey_2021(self):
        self.check_record("neutron-ramsey-2021")

    def test_capture_mass_energy(self):
        self.check_record("capture-mass-energy")

    def test_tungsten_source_phase(self):
        self.check_record("tungsten-source-phase")

    def test_three_cloud_gravity_phase(self):
        self.check_record("three-cloud-gravity-phase")

    def test_simultaneous_qubit_phase(self):
        self.check_record("simultaneous-qubit-phase")

    def test_two_photon_yield(self):
        self.check_record("two-photon-yield")

    def test_drive_field_energy(self):
        self.check_record("drive-field-energy")

    def test_drive_power_traces(self):
        self.check_record("drive-power-traces")

    def test_triangle_circulation(self):
        self.check_record("triangle-circulation")

    def test_hydrogen_radiative_lifetimes(self):
        self.check_record("hydrogen-radiative-lifetimes")

    def test_hydrogenic_2s_helium_rate(self):
        self.check_record("hydrogenic-2s-helium-rate")

    def test_hydrogenic_2s_ion_lifetimes(self):
        self.check_record("hydrogenic-2s-ion-lifetimes")

    def test_deuterium_pair_polarization(self):
        self.check_record("deuterium-pair-polarization")

    def test_open_cavity_spectrum(self):
        self.check_record("open-cavity-spectrum")

    def test_pellegrino_cavity_lifetime(self):
        self.check_record("pellegrino-cavity-lifetime")

    def test_caesium_pulse_walk(self):
        self.check_record("caesium-pulse-walk")

    def test_caesium_fountain_power(self):
        self.check_record("caesium-fountain-power")

    def test_caesium_walk_reversal(self):
        self.check_record("caesium-walk-reversal")

    def test_rubidium_polarization(self):
        self.check_record("rubidium-polarization")

    def test_rubidium_intensity_closure(self):
        self.check_record("rubidium-intensity-closure")

    def test_rubidium_return_closure(self):
        self.check_record("rubidium-return-closure")

    def test_rubidium_waveguide_power(self):
        self.check_record("rubidium-waveguide-power")

    def test_rubidium_meridian_transfer(self):
        self.check_record("rubidium-meridian-transfer")

    def test_rubidium_chip_balance(self):
        self.check_record("rubidium-chip-balance")

    def test_rubidium_chip_population(self):
        self.check_record("rubidium-chip-population")

    def test_rubidium_doubled_pulse(self):
        self.check_record("rubidium-doubled-pulse")

    def test_rubidium_doubled_pulse_transfer(self):
        self.check_record("rubidium-doubled-pulse-transfer")
