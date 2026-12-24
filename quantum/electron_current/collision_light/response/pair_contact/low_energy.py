"""Evaluate the reserved independent 16.5 eV experiment after freezing every strength."""

import argparse
from pathlib import Path
from ... import readout, generate
from ..material_channels import measurements, n3
from ..spectral_target import reduce
from . import fit, model, figure


def run(n, work):
    g = readout.archive(fit.DATA / "fit.json")
    cal = readout.archive(reduce.DATA / "fit34-r40.json")["coulomb"]["joint"]
    cfg, direct, data = reduce.load(n, 40, 16.5, work)
    angles = sorted({r["angle_deg"] for r in figure.readings()})
    out = {}
    for name, value in (
        ("raw", 0),
        ("transfer", measurements.calibration(34, "coulomb")),
        ("calibrated", cal),
        ("pair", g["primary"]["strength"]),
    ):
        if name == "pair":
            blocks, flux = model.outgoing(
                model.sectors(data, direct), direct, value, g["scale"]
            )
        else:
            blocks, flux = reduce.outgoing(
                data, direct, "coulomb" if value else "raw", value
            )
        low = reduce.low_columns(data, direct, cfg, blocks)
        rows = {a: n3.angular_readout(direct, blocks, a) for a in angles}
        cut = {a: n3.angular_readout(direct, blocks, a, 96) for a in angles}
        check = 0.0
        for a in angles:
            q = readout.intensities(low, 16.5, a)
            for s, k in (("2s", "two_s"), ("2p", "two_p")):
                check = max(check, abs(rows[a][s] - q[k]))
        if check > 1e-10:
            raise ArithmeticError("Two 16.5 eV detectors disagree")
        out[name] = dict(
            strength=value,
            flux_error=flux,
            crosscheck=check,
            angles=rows,
            angles96=cut,
            angular_cut_change=max(
                abs(rows[a][s] - cut[a][s]) for a in angles for s in ("2s", "2p")
            ),
        )
    return dict(states=n, energy=16.5, sectors=len(direct["born"]), laws=out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("states", type=int, nargs="+")
    p.add_argument(
        "--work", type=Path, default=Path("build/hydrogen-pair-contact/collision")
    )
    args = p.parse_args()
    for n in args.states:
        generate.save_json(fit.DATA / f"n{n}-16.5.json", run(n, args.work))
