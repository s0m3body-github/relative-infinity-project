"""Recover the existing per-setting or per-group decisions of compound fixtures."""

from collections import defaultdict

from simulator import evidence


# These comparisons specify one pooled score, a common calibration, or one
# designated readout. An individual residual carries no separate pass criterion.
JOINT = {
    "simultaneous-qubit-phase", "spin-pulse-exposure", "spin-matched-exposure",
    "hydrogen-lamb-season", "lunar-interior-rotation", "lunar-echo-forecast",
    "lunar-echo-quadrupole", "caesium-walk-reversal", "rubidium-doubled-pulse",
    "diamond-returns-published", "diamond-detuning-mirror", "molecular-qutrit-plain",
    "cassini-echo-tide", "j0651-eclipse-arrivals", "laser-calorimeter-guard",
    "spt-electron-scale", "act-electron-field-lensing", "stanford-path-population",
}

SIGMA = {
    "hydrogen-ionization-spin": 2,
    "hydrogen-seeded-target-ratio": 3,
    "boulder-strontium-clock-gradient": 1, "madison-strontium-clock-gradient": 1,
    "hydrogen-6p-seasonal-lines": 1.96, "hydrogen-8s-8d-repetition": 1.96,
    "hydrogen-radiative-lifetimes": 2, "deuterium-impact-photon-stokes": 2,
    "hydrogen-impact-photon-correlation": 2,
    "hydrogen-elastic-flux": 2, "hydrogen-target-elastic-flux": 2,
    "hydrogen-calibrated-excitation-angle": 2,
    "hydrogen-charge-return-excitation": 2, "hydrogen-charge-return-orbitals": 2,
    "hydrogen-orbital-return-excitation": 2, "hydrogen-orbital-return-orbitals": 2,
    "hydrogen-orbital-return-correlation": 2,
    "hydrogen-contact-return-excitation": 2, "hydrogen-contact-return-orbitals": 2,
    "hydrogen-contact-return-correlation": 2,
    "hydrogen-williams-photon-two-sd": 2, "hydrogen-williams-orbitals-two-sd": 2,
    "hydrogen-williams-summed-two-sd": 2,
}


def decisions(report):
    """Return (setting, candidate passes, reference passes), or None for a new protocol."""
    case = report["case"]
    points = report["comparison"]["points"]
    metrics = (report["metrics"], report["standard"]["metrics"])
    if case.startswith("stanford-ring-"):
        return [(p["setting"], abs(p["hajduch_z"]) <= 2, abs(p["standard_z"]) <= 2) for p in points]
    if case in JOINT or len(points) == 1:
        return []
    if case in ("j1539-keck-line-velocities", "hydrogen-pair-resolved-16", "hydrogen-separated-phase-16", "hydrogen-distorted-phase-16") or case.startswith(("hydrogen-prompt-", "hydrogen-jpl-polarization-")):
        return [(p["setting"], *(p["acceptance_lower"] <= p[key] <= p["acceptance_upper"]
                                for key in ("hajduch", "standard"))) for p in points]
    if case in ("hydrogen-mixture-excitation", "hydrogen-contact-return-50ev", "hydrogen-per-encounter-50ev", "hydrogen-metastable-quench-yield", "hydrogen-metastable-quench-ccc") or case.startswith(("hydrogen-resolved-n3-", "hydrogen-spectral-")):
        return [(p["setting"], *(2*p["observed_lower"]-p["observed"] <= p[key]
                                <= 2*p["observed_upper"]-p["observed"]
                                for key in ("hajduch", "standard"))) for p in points]
    if case.startswith("hydrogen-material-"):
        from quantum.electron_current.collision_light.response.material_channels.measurements import printed_inside
        return [(p["setting"], *(printed_inside(p[k], p["observed"], p["observed_se"])
                                 for k in ("hajduch", "standard"))) for p in points]
    if case in SIGMA:
        return [(p["setting"], *(abs(p[key] - p["observed"]) <= SIGMA[case] * p["observed_se"]
                                 for key in ("hajduch", "standard"))) for p in points]
    if case == "hydrogen-photoionization-cross-section":
        return [(p["setting"], *(abs((p["observed"] - p[k]) / p[k]) <= 0.20
                                 for k in ("hajduch", "standard"))) for p in points]
    if case in ("hydrogen-impact-angle", "hydrogen-exchange-angle"):
        counts = defaultdict(list)
        for p in points:
            energy = p["setting"].split(",")[0]
            counts[energy].append([abs(p[k] - p["observed"]) <= 2 * p["observed_se"]
                                   for k in ("hajduch", "standard")])
        return [(energy, *(sum(col) * 2 >= len(col) for col in zip(*flags, strict=True)))
                for energy, flags in counts.items()]
    if case in ("hydrogen-beam-survival", "hydrogen-plaquette-beam"):
        inside = "plaquette_inside" if case == "hydrogen-plaquette-beam" else "extra_inside"
        return [(r["run"] + " " + r["set"], r[inside], r["reference_inside"])
                for r in report["beam_controls"]]
    if case == "two-photon-yield":
        return [(p["setting"], *(abs(m[p["setting"] + "_residual"]) <= 3 * (
                    m[p["setting"] + "_residual_block_se"] + m["rate_only_standard_error"])
                    for m in metrics)) for p in points]
    if case == "molten-drop-shape-modes":
        from gravity.material_tides.drops import experiment

        return [(f"{s['material']} {s['sample']}", s["at_scan_steps"], s["at_scan_steps"])
                for s in experiment()["samples"]]
    if case == "spin-thermal-transfer":
        return [(f"Q{i}", ok, ok) for i, ok in enumerate(report["spin_beats_zero"], 1)]
    if case == "drive-field-energy":
        return [(k, *(m[k] <= 1 for m in metrics)) for k in metrics[0]]
    if case == "drive-power-traces":
        from quantum.energy_exchange.drive_energy.traces import analyse

        return [(str(r["angle_pi"]) + "π " + r["observable"], r["finite_nominal"] <= analyse.TARGET,
                 r["standard_nominal"] <= analyse.TARGET)
                for r in analyse.grouped(analyse.rows(), ("angle_pi", "observable"))]
    if case == "rubidium-return-closure":
        return [(k, *(abs(m[k]) <= 1.96 for m in metrics)) for k in metrics[0]]
    if case == "rubidium-chip-balance":
        return evidence.rubidium_chip_balance(parts=True)
    if case == "rubidium-chip-population":
        return evidence.rubidium_chip_population(parts=True)
    if case == "diamond-detuning-ramsey":
        return [(g, *(m[g + "_rms"] < m[g + "_control_rms"] for m in metrics))
                for g in ("ldd", "optimal", "standard")]
    if case == "diamond-spin-routes":
        return evidence.diamond_spin("routes", parts=True)
    if case == "molecular-qutrit-populations":
        return evidence.molecular_qutrit("populations", parts=True)
    if case.startswith("molecular-thermal-"):
        return evidence.molecular_thermal(case.removeprefix("molecular-thermal-"), parts=True)
    if case == "rbcs-population-phase":
        return evidence.rbcs_phase(parts=True)
    if case in ("proton-echo-reference", "proton-echo-precession"):
        from foundations.local_dynamics.motion_phase.molecular_qutrit.proton_phase.fixtures import run

        return run(case.removeprefix("proton-echo-"), parts=True)
    if case == "rotating-bars-directional-phase":
        return [(p["setting"], *(abs(p[k] - p["observed"]) <= width for k in ("hajduch", "standard")))
                for p, width in zip(points, report["widths_degrees"], strict=True)]
    return None
