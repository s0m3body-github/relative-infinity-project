"""Combine the interior Green functions with the archived J=0..112 angular detector."""

import sys
import numpy as np
from quantum.electron_current.collision_light import readout
from .interior_detector import encode
from .interior_intervals import decode
from .parallel_reductions import parents
from .science import evidence, verdict

WAVES = (
    "hydrogen-pair-matrix",
    "hydrogen-pair-matrix-small",
    "hydrogen-pair-matrix-large",
)


def project(wave, columns, angles):
    energy, j = wave["energy"], wave["j"]
    blocks = {str(l): {"columns": []} for l in range(j + 1)}
    blocks[str(j)] = {"columns": columns}
    packet = dict(
        settings=dict(lmax=j), target=wave["target"], partials={str(energy): blocks}
    )
    return np.array(
        [
            [v for _, v in readout.amplitudes(packet, energy, a, topup=False)]
            for a in angles
        ]
    )


def assemble(old, waves):
    model, energy = old["model"], old["energy"]
    if sorted(r["j"] for r in waves) != [0, 1, 2] or any(
        (r["model"], r["energy"]) != (model, energy) for r in waves
    ):
        raise ValueError("Mismatched interior waves")
    angles = sorted(map(float, old["amplitudes"]))
    by_angle = {float(a): v for a, v in old["amplitudes"].items()}
    sectors = []
    defect = 0.0
    for wave in sorted(waves, key=lambda d: d["j"]):
        j = wave["j"]
        n = len(wave["mode_indices"])
        spin = [{k: decode(v) for k, v in r.items()} for r in wave["spins"]]
        green = np.asarray([r["green"] for r in spin])
        incident = np.asarray([r["incident"] for r in spin])
        basis = []
        for m in range(n):
            cols = [
                [a, l, *[encode(r["outgoing"][c, m]) for r in spin], 0.0]
                for c, a, l in wave["visible"]
            ]
            basis.append(project(wave, cols, angles))
        basis = np.moveaxis(np.array(basis), 0, -1)

        def delta(k):
            sources = np.linalg.solve(
                np.eye(n) + k @ green, (k @ incident[:, :, None])
            )[:, :, 0]
            return -np.einsum("acsi,si->acs", basis, sources)

        k = np.full((n, n), 0.19)
        np.fill_diagonal(k, np.linspace(-0.11, 0.16, n))
        direct = project(wave, wave["check"]["columns"], angles) - project(
            wave, wave["base"]["columns"], angles
        )
        defect = max(defect, float(np.max(abs(delta(np.array([k, -k])) - direct))))
        if j < 2:
            k = np.zeros((n, n))
            k[0, 0] = 1.0
            legacy = np.array(
                [decode(by_angle[a]["delta"][("2s", "2p")[j]]) for a in angles]
            )
            defect = max(defect, float(np.max(abs(delta(k) - legacy))))
        sectors.append(
            dict(green=encode(green), incident=encode(incident), basis=encode(basis))
        )
    if defect > 1e-7:
        raise ArithmeticError(
            "Archived or independently solved angular detector mismatch"
        )
    return dict(
        model=model,
        energy=energy,
        rows=old["rows"],
        angles=angles,
        speed=[by_angle[a]["speed"] for a in angles],
        base=[by_angle[a]["base"] for a in angles],
        sectors=sectors,
        detector_defect=defect,
    )


if __name__ == "__main__":
    model, e = sys.argv[1:]
    packets, hashes = parents(
        ("hydrogen-interior-detector", *WAVES), revision_group=lambda p: "j" in p
    )
    (old,) = [f["interior-detector.json"] for p, f in packets if "j" not in p]
    if (model, float(e)) != (old["model"], old["energy"]):
        raise ValueError("Incorrect archive")
    result = assemble(old, [f["pair-matrix.json"] for p, f in packets if "j" in p])
    evidence("matrix-detector", dict(inputs=hashes, **result))
    verdict("diagnostic")
