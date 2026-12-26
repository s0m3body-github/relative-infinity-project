"""Named providers for gravity experiments."""


def register(registry):
    case = registry.provider("gravity.spherical_collapse.shell_work.radio")
    case("vlba-solar-shell-work", "report")

    case = registry.provider("gravity.spherical_collapse.shell_work.solar")
    case("solar-mass-loss-epm", "rate_report", "solar-mass-loss-epm")
    case("solar-mass-loss-messenger", "rate_report", "solar-mass-loss-messenger")

    case = registry.provider("gravity.material_tides.drops")
    case("molten-drop-shape-modes", "report")

    case = registry.provider("gravity.material_tides.lunar")
    case("lunar-tide-height", "spherical_record", "height")
    case("lunar-tide-degree-three", "spherical_record", "third")
    case("lunar-tide-angular-orders", "angular_record")

    case = registry.provider("gravity.material_tides.arc_forecast")
    case("lunar-tide-april-arcs", "report")

    case = registry.provider("gravity.tungsten_phase.curvature.records")
    case("three-cloud-gravity-phase", "report")

    case = registry.provider("gravity.orbits.geodetic.records")
    case("gpb-geodetic-drift", "report")

    case = registry.provider("gravity.orbits.geodetic.material.records")
    case("microscope-material-fall", "free_fall")

    case = registry.provider("gravity.material_universality.records")
    case("be-ti-material-fall", "measured", "Be-Ti")
    case("rb-isotope-material-fall", "measured", "Rb85-Rb87")

    case = registry.provider("gravity.material_universality.exchange_clock.records")
    case("held-caesium-source-phase", "held_atom")
    case("pound-snider-stationary-shift", "pound_snider")
    case("fiber-exchange-bands", "fiber_bands")

    case = registry.provider("gravity.material_universality.charged_binding.records")
    case("hd-molecular-binding-mass", "mass_record", "HD+")
    case("h2-molecular-binding-mass", "mass_record", "H2+")

    case = registry.provider("gravity.material_universality.charged_binding.shells")
    case("rb-k-shell-fall", "rb_k_fall")

    case = registry.provider("gravity.material_universality.charged_binding.hydrogen_height.records")
    case("hydrogen-optical-season", "report", "hydrogen-optical-season")
    case("hydrogen-6p-seasonal-lines", "report", "hydrogen-6p-seasonal-lines")
    case("hydrogen-maser-caesium-season", "report", "hydrogen-maser-caesium-season")
    case("galileo-hydrogen-redshift", "report", "galileo-hydrogen-redshift")

    case = registry.provider("gravity.material_universality.charged_binding.rydberg_transport.records")
    case("hydrogen-8d-seasonal-line", "report")
    case("hydrogen-8s-8d-repetition", "repetition_report")

    case = registry.provider("gravity.material_universality.charged_binding.hydrogen_continuum.records")
    case("solar-hydrogen-continuum-window", "solar_report")
    case("hydrogen-photoionization-cross-section", "lab_report")

    case = registry.provider("gravity.material_universality.charged_binding.seasonal_ionization.records")
    case("hydrogen-rydberg-series-spacing", "series_report")
    case("hydrogen-circular-ramsey-dates", "circular_report")
    case("hydrogen-rydberg-stark-centres", "field_report")

    case = registry.provider("gravity.material_universality.charged_binding.lamb_transport.records")
    case("hydrogen-lamb-season", "report")

    case = registry.provider("gravity.material_universality.charged_binding.lamb_transport.optical")
    case("hydrogen-3s-low-pressure-repeat", "report")

    case = registry.provider("gravity.orbits.lunar_echo.attitude.records")
    case("lunar-axis-apache", "apache")
    case("lunar-axis-grasse", "grasse")

    case = registry.provider("gravity.orbits.lunar_echo.rotation.records")
    case("lunar-rigid-rotation", "report")

    case = registry.provider("gravity.orbits.lunar_echo.attitude.rotation")
    case("lunar-combined-rotation", "report")

    case = registry.provider("gravity.orbits.lunar_echo.interior.records")
    case("lunar-interior-rotation", "report")

    case = registry.provider("gravity.orbits.lunar_echo.records")
    case("lunar-echo-forecast", "report")
    case("lunar-echo-quadrupole", "report", "quadrupole_s")

    case = registry.provider("gravity.solar_deflection.records")
    case("solar-eclipse-deflection", "limb_report")
    case("solar-eclipse-star-shifts", "star_report")

    case = registry.provider("gravity.rotating_source.records")
    case("hanford-rotor-2f", "force_report", 2)
    case("hanford-rotor-3f", "force_report", 3)
    case("hanford-gravity-light", "cross_arm_report")

    case = registry.provider("gravity.orbits.linear_tide.precession")
    case("saturn-linear-tide", "report")

    case = registry.provider("gravity.orbits.linear_tide.cassini.records")
    case("cassini-echo-tide", "report")

    case = registry.provider("gravity.rotating_source.virgo_phase.records")
    case("virgo-rotor-phase", "report")

    case = registry.provider("gravity.rotating_source.rotating_bars.records")
    case("rotating-bars-directional-phase", "report")

    case = registry.provider("gravity.compact_binary.j0651.records")
    case("j0651-eclipse-arrivals", "report")

    case = registry.provider("gravity.compact_binary.strong_fall.records")
    case("j0337-reciprocal-fall", "timing_report")
    case("sgra-universal-clock-shadow", "shadow_report")
    case("lunar-scalar-inertia", "lunar_report")
    case("j0337-ratio-exchange", "ratio_exchange")
    case("lunar-log-exchange", "lunar_log_report")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.m87")
    case("m87-ratio-exchange-shadow", "report")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.kick.radiation")
    case("j1738-scalar-radiation", "pulsar_report")
    case("j0651-scalar-eclipse", "eclipse_report")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.records")
    case("j1738-directional-radiation", "pulsar_report")
    case("j0651-directional-eclipse", "eclipse_report")
    case("j0737-two-orbits", "double_report")
    case("j0348-optical-decay", "chime_report")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.spectra.records")
    case("j0348-spectrum-decay", "directional_report")
    case("j0348-spectrum-scalar-decay", "scalar_report")
    case("j0348-geometric-parallax", "parallax_report")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.delay.records")
    case("b1913-crossing-delay", "b1913_crossing")
    case("b1913-calibrated-delay", "b1913_calibrated")
    case("j1757-crossing-delay", "j1757_crossing")
    case("j1757-calibrated-delay", "j1757_calibrated")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.delay.material")
    case("j0348-material-delay", "j0348_report")
    case("j0651-material-delay", "j0651_report")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.delay.hot_star")
    case("j1539-material-surface-gravity", "gravity_report")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.delay.survey_record")
    case("j0651-ztf-frozen-delay", "report")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.delay.impedance_records")
    case("j0651-load-radiation", "eclipse")
    case("j0348-load-radiation", "j0348")
    case("j1012-load-vlbi", "j1012", "vlbi")
    case("j1012-load-epta", "j1012", "epta")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.study")
    case("j0651-structured-radiation", "j0651")
    case("j0348-structured-radiation", "j0348")
    case("j2222-structured-radiation", "j2222")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap.orbits")
    case("j0348-overlap-radiation", "j0348")
    case("j0651-overlap-radiation", "j0651")
    case("j0651-overlap-arrivals", "arrivals")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.spectra.inclination.orbit")
    case("j0348-shapiro-inclination", "report")
    case("j0348-parkes-projected-axis", "parkes_report")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap.eclipse.clocks")
    case("j1539-junction-surface-gravity", "gravity")
    case("j0651-quarter-stellar-clock", "survey")

    case = registry.provider("gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap.eclipse.spectra")
    case("j1539-keck-line-velocities", "report")
