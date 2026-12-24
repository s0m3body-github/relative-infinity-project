"""Generate frozen measured-detector outputs, including the literally transferred strength."""

if __name__ == "__main__":
    from simulator.job_budget import enter

    enter(exclusive=True)


import argparse
from ... import generate, readout
from ..pair_contact import figure
from ..material_channels import n3
from ..spectral_target import reduce
from ..separated_pair import material as shell
from . import model


def calculate(f, n, e, cal, transfer, *, transferred_strength=model.PRIOR_G):
    gs = {"distorted": cal["primary"]["strength"]}
    if transfer:
        gs["transferred"] = transferred_strength
    if e == 16.5:
        cfg, direct, data = reduce.load(n, 40, e, f.source(n, e))
        ss = f.sectors(n, direct, data)
        angles = sorted(
            {r["angle_deg"] for r in figure.readings()} | set(range(20, 141, 20))
        )
        out = {}
        for name, g in gs.items():
            blocks, err = shell.outgoing(ss, direct, g, model.SCALE)
            low = reduce.low_columns(data, direct, cfg, blocks)
            resolved = {a: n3.angular_readout(direct, blocks, a) for a in angles}
            values = {a: readout.intensities(low, e, a) for a in angles}
            diff = max(
                abs(v[s] - values[a][k])
                for a, v in resolved.items()
                for s, k in [("2s", "two_s"), ("2p", "two_p")]
            )
            out[name] = dict(
                strength=g,
                flux_error=err,
                angles=resolved,
                low=values,
                low_state_crosscheck=diff,
            )
        return dict(states=n, energy=e, laws=out)
    cached = None

    def transform(data, direct, g):
        nonlocal cached
        if cached is None:
            cached = f.sectors(n, direct, data)
        return shell.outgoing(cached, direct, g, model.SCALE)

    return reduce.calculate(n, 40, e, f.source(n, e), gs, outgoing_rule=transform)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--field", choices=model.FIELDS, default="channel")
    p.add_argument("--states", type=int, default=34)
    p.add_argument("--fit", action="store_true")
    p.add_argument("energies", nargs="*", type=float)
    args = p.parse_args()
    f = model.FIELDS[args.field]
    if args.fit:
        generate.save_json(model.DATA / f"fit-{f.name}.json", f.train())
    cal = model.load_fit(f)
    for e in args.energies:
        result = calculate(f, args.states, e, cal, args.field == "channel")
        generate.save_json(model.DATA / f"n{args.states}-{e:g}-{f.name}.json", result)
        print(e, flush=True)
