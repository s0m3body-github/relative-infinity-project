"""Named providers for foundations experiments."""


def register(registry):
    case = registry.provider("foundations.finite_math.two_body_echo.records")
    case("gold-sphere-force-shape", "force_shape")
    case("gold-sphere-gravity-transfer", "gravity_transfer")
    case("lead-pendulum-gradient-sum", "gradient_trace")

    case = registry.provider("foundations.local_dynamics.contact_clock.shell_body")
    case("earth-moon-differential-fall", "lunar_fall")

    case = registry.provider("foundations.local_dynamics.contact_clock.recoil.records")
    case("gpb-frame-dragging", "gyro_report")
    case("lares-combined-nodes", "node_report")

    case = registry.provider("foundations.local_dynamics.contact_clock.waves.network")
    case("gw170817-hanford-quadratures", "report")

    case = registry.provider("foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.optics")
    case("graphene-drive-conductance", "report")

    case = registry.provider("foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.photothermal.study")
    case("graphene-photothermal-yield", "report")

    case = registry.provider("foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.photothermal.emission")
    case("graphene-pulse-pair-emission", "report")

    case = registry.provider("foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.guard.west")
    case("laser-calorimeter-guard", "measurement")

    case = registry.provider("foundations.five_dimensional_model.clock_and_fall.clocks")
    case("boulder-strontium-clock-gradient", "boulder")
    case("madison-strontium-clock-gradient", "madison")

    case = registry.provider("foundations.five_dimensional_model.clock_and_fall.ring.records")
    case("stanford-ring-wide", "wide")
    case("stanford-ring-narrow", "narrow")
    case("stanford-ring-beyond", "beyond")
    case("stanford-ring-bragg-wide", "bragg_wide")
    case("stanford-ring-bragg-narrow", "bragg_narrow")
    case("stanford-ring-bragg-beyond", "bragg_beyond")

    case = registry.provider("foundations.five_dimensional_model.clock_and_fall.ring.timing.population")
    case("stanford-path-population", "report")
