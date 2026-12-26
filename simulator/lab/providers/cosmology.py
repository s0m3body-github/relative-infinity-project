"""Named providers for cosmology experiments."""


def register(registry):
    case = registry.provider("cosmology.expansion_rate.acoustic.records")
    case("desi-acoustic-ruler", "report")

    case = registry.provider("cosmology.expansion_rate.acoustic.recombination.records")
    case("spt-electron-scale", "report")

    case = registry.provider("cosmology.expansion_rate.acoustic.recombination.reservoir")
    case("firas-electron-energy", "report")

    case = registry.provider("cosmology.expansion_rate.acoustic.recombination.scalar.records")
    case("methanol-electron-history", "report")

    case = registry.provider("cosmology.expansion_rate.acoustic.recombination.supplies.records")
    case("rubidium-thermal-photon-work", "report")
    case("quasar-hydrogen-electron-oscillator", "hydrogen")
    case("ytterbium-drift-electron-oscillator", "clock")

    case = registry.provider("cosmology.expansion_rate.acoustic.recombination.supplies.growth.records")
    case("desi-electron-field-growth", "galaxies")
    case("act-electron-field-lensing", "lensing")

    case = registry.provider("cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks.records")
    case("optical-fountain-electron-drift", "drift")
    case("strontium-solar-electron-field", "annual")
    case("microscope-electron-force-drift", "force")
