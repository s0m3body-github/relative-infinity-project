"""Named providers for quantum experiments."""


def register(registry):
    case = registry.provider("quantum.energy_exchange.simultaneous_drives.records")
    case("simultaneous-qubit-phase", "report")

    case = registry.provider("quantum.energy_exchange.simultaneous_drives.detuning.records")
    case("spin-detuning-reversal", "report")

    case = registry.provider("quantum.energy_exchange.simultaneous_drives.temperature.records")
    case("spin-thermal-transfer", "thermal")
    case("spin-pulse-recovery", "recovery")

    case = registry.provider("quantum.energy_exchange.simultaneous_drives.exposure.records")
    case("spin-pulse-exposure", "measured")

    case = registry.provider("quantum.energy_exchange.simultaneous_drives.exposure.drift.records")
    case("spin-matched-exposure", "report")

    case = registry.provider("quantum.electron_current.collision_light.records")
    case("hydrogen-exchange-ratio", "collision", "ratio")
    case("hydrogen-exchange-angle", "collision", "excitation")
    case("hydrogen-exchange-lifetime", "lifetime")
    case("deuterium-impact-photon-stokes", "stokes")
    case("hydrogen-impact-photon-correlation", "corrected")

    case = registry.provider("quantum.electron_current.radiation.beam_test.records")
    case("hydrogen-beam-survival", "report")
    case("hydrogen-plaquette-beam", "report", link_field=True)

    case = registry.provider("quantum.electron_current.radiation.quench")
    case("helium-quench-asymmetry", "report")
    case("helium-quench-detector-ratios", "report", ratios=True)

    case = registry.provider("quantum.electron_current.collision_light.response.experiment")
    case("hydrogen-elastic-flux", "elastic_report")
    case("hydrogen-target-ratio", "ratio_report")
    case("hydrogen-target-elastic-flux", "target_elastic")

    case = registry.provider("quantum.electron_current.collision_light.response.mixture")
    case("hydrogen-mixture-excitation", "report")

    case = registry.provider("quantum.electron_current.collision_light.response.redistribution")
    case("hydrogen-mixture-calibrated-ratio", "report")
    case("hydrogen-calibrated-excitation-angle", "excitation_report")

    case = registry.provider("quantum.electron_current.collision_light.response.channel_transfer.measurements")
    case("hydrogen-charge-return-excitation", "collision", "excitation")
    case("hydrogen-charge-return-ratio", "collision", "ratio")
    case("hydrogen-charge-return-orbitals", "resolved")
    case("hydrogen-orbital-return-excitation", "collision", "excitation", "orbital")
    case("hydrogen-orbital-return-ratio", "collision", "ratio", "orbital")
    case("hydrogen-orbital-return-orbitals", "resolved", "orbital")
    case("hydrogen-orbital-return-correlation", "photon")

    case = registry.provider("quantum.electron_current.collision_light.response.angular_exchange.measurements")
    case("hydrogen-contact-return-excitation", "report", "excitation")
    case("hydrogen-contact-return-ratio", "report", "ratio")
    case("hydrogen-contact-return-orbitals", "report", "orbitals")
    case("hydrogen-contact-return-correlation", "report", "correlation")

    case = registry.provider("quantum.electron_current.collision_light.response.angular_exchange.heldout")
    case("hydrogen-contact-return-50ev", "report")

    case = registry.provider("quantum.electron_current.collision_light.response.angular_exchange.primary")
    case("hydrogen-williams-photon-two-sd", "report", "photon")
    case("hydrogen-williams-orbitals-two-sd", "report", "orbitals")
    case("hydrogen-williams-summed-two-sd", "report", "summed")

    case = registry.provider("quantum.electron_current.collision_light.response.material_channels.measurements")
    case("hydrogen-resolved-n3-raw", "report", "raw")
    case("hydrogen-resolved-n3-uniform", "report", "uniform")
    case("hydrogen-resolved-n3-coulomb", "report", "coulomb")
    case("hydrogen-resolved-n3-raw-total", "report", "raw", total=True)
    case("hydrogen-resolved-n3-uniform-total", "report", "uniform", total=True)
    case("hydrogen-resolved-n3-coulomb-total", "report", "coulomb", total=True)
    case("hydrogen-material-s-over-p", "williams_ratios", "s-over-p")
    case("hydrogen-material-p-over-total", "williams_ratios", "p-over-total")
    case("hydrogen-material-p-total", "williams_ratios", "p-total")
    case("hydrogen-material-mixed-s-over-p", "williams_ratios", "s-over-p", "mixed")

    case = registry.provider("quantum.electron_current.collision_light.response.orbital_mixing.quench")
    case("hydrogen-metastable-quench-yield", "report")
    case("hydrogen-metastable-quench-ccc", "report", "ccc")

    case = registry.provider("quantum.electron_current.collision_light.response.prompt_light.study")
    case("hydrogen-prompt-delayed-ratio", "report", "hydrogen-prompt-delayed-ratio")
    case("hydrogen-prompt-delayed-ccc", "report", "hydrogen-prompt-delayed-ccc")
    case("hydrogen-prompt-polarization", "report", "hydrogen-prompt-polarization")
    case("hydrogen-optical-2p-scale", "report", "hydrogen-optical-2p-scale")

    case = registry.provider("quantum.electron_current.collision_light.response.prompt_light.later")
    case("hydrogen-jpl-polarization-born", "report", "born")
    case("hydrogen-jpl-polarization-ccc", "report", "ccc")

    case = registry.provider("quantum.electron_current.collision_light.response.spectral_target.measurements")
    case("hydrogen-spectral-n3-angular", "registered", "hydrogen-spectral-n3-angular")
    case("hydrogen-spectral-n3-total", "registered", "hydrogen-spectral-n3-total")
    case("hydrogen-spectral-contact-n3-angular", "registered", "hydrogen-spectral-contact-n3-angular")
    case("hydrogen-spectral-contact-n3-total", "registered", "hydrogen-spectral-contact-n3-total")
    case("hydrogen-spectral-uniform-n3-angular", "registered", "hydrogen-spectral-uniform-n3-angular")
    case("hydrogen-spectral-uniform-n3-total", "registered", "hydrogen-spectral-uniform-n3-total")
    case("hydrogen-spectral-19-angular", "registered", "hydrogen-spectral-19-angular")
    case("hydrogen-spectral-19-total", "registered", "hydrogen-spectral-19-total")
    case("hydrogen-seeded-target-ratio", "registered", "hydrogen-seeded-target-ratio")
    case("hydrogen-jpl-polarization-seeded-ccc", "registered", "hydrogen-jpl-polarization-seeded-ccc")

    case = registry.provider("quantum.electron_current.collision_light.response.pair_contact.measurements")
    case("hydrogen-pair-optical-scale", "registered", "hydrogen-pair-optical-scale")
    case("hydrogen-pair-resolved-16", "registered", "hydrogen-pair-resolved-16")

    case = registry.provider("quantum.electron_current.collision_light.response.separated_pair.measurements")
    case("hydrogen-per-encounter-50ev", "registered", "hydrogen-per-encounter-50ev")
    case("hydrogen-separated-phase-16", "registered", "hydrogen-separated-phase-16")

    case = registry.provider("quantum.electron_current.collision_light.response.distorted_return.measurements")
    case("hydrogen-distorted-phase-16", "registered", "hydrogen-distorted-phase-16")
    case("hydrogen-ionization-spin", "registered", "hydrogen-ionization-spin")
