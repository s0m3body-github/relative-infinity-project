"""Fit at 100 eV and replay the recorded collision detectors at the other energies."""

import argparse
from ... import readout, generate
from .. import mixture
from ..pair_contact import fit
from ..pair_contact import figure
from ..material_channels import n3
from ..spectral_target import reduce
from . import material as m


def tag(d, orders):
    return f"d{d:g}-r{orders[0]}-a{orders[1]}"


def train(d, orders):
    scale = readout.archive(fit.DATA / "fit.json")["scale"]
    rows = list(mixture.measurements())
    det, *_ = m.prepare(34, 100, [r["angle_deg"] for r in rows], d, orders, scale)
    return dict(
        distance=d,
        orders=orders,
        scale=scale,
        training=rows,
        coarse=fit.fit(det, rows, 512),
        primary=fit.fit(det, rows, 2048),
    )


def calculate(n, e, d, orders, f):
    scale = f["scale"]
    g = f["primary"]["strength"]
    if e == 16.5:
        cfg, direct, data = reduce.load(n, 40, e, m.source(n, e))
        ss = m.eigensystems(data, direct, d, orders, n)
        blocks, defect = m.outgoing(ss, direct, g, scale)
        low = reduce.low_columns(data, direct, cfg, blocks)
        angles = sorted({r["angle_deg"] for r in figure.readings()})
        readings = {a: n3.angular_readout(direct, blocks, a) for a in angles}
        cut = {a: n3.angular_readout(direct, blocks, a, 96) for a in angles}
        disagreement = 0.0
        for a in angles:
            q = readout.intensities(low, e, a)
            disagreement = max(
                disagreement,
                abs(q["two_s"] - readings[a]["2s"]),
                abs(q["two_p"] - readings[a]["2p"]),
            )
        return dict(
            states=n,
            energy=e,
            laws=dict(
                separated=dict(
                    strength=g,
                    flux_error=defect,
                    angles=readings,
                    angles96=cut,
                    low_state_crosscheck=disagreement,
                )
            ),
        )

    def transform(data, direct, strength):
        ss = m.eigensystems(data, direct, d, orders, n)
        return m.outgoing(ss, direct, strength, scale)

    return reduce.calculate(
        n, 40, e, m.source(n, e), {"separated": g}, outgoing_rule=transform
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fit", action="store_true")
    p.add_argument("--states", type=int, default=34)
    p.add_argument("--distance", type=float, default=1.0)
    p.add_argument("--orders", type=int, nargs=2, default=m.PRIMARY)
    p.add_argument("energies", type=float, nargs="*")
    a = p.parse_args()
    key = tag(a.distance, a.orders)
    file = m.DATA / f"fit-{key}.json"
    if a.fit:
        generate.save_json(file, train(a.distance, a.orders))
    f = readout.archive(file)
    for e in a.energies:
        result = calculate(a.states, e, a.distance, a.orders, f)
        generate.save_json(m.DATA / f"n{a.states}-{e:g}-{key}.json", result)
        print(e, flush=True)
