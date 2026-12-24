"""Build the signed 16.5 eV magnetic-state records with frozen collision inputs."""

from quantum.electron_current.collision_light.response.separated_pair import (
    build,
    material as m,
)
from quantum.electron_current.collision_light.response.pair_contact import fit, model
from quantum.electron_current.collision_light.response.spectral_target import reduce
from quantum.electron_current.collision_light import readout, generate


def main():
    out = {}
    for n in (12, 34, 36):
        cfg, d, data = reduce.load(n, 40, 16.5, m.source(n, 16.5))

        def records(blocks):
            low = reduce.low_columns(data, d, cfg, blocks)
            return {a: readout.intensities(low, 16.5, a) for a in range(20, 141, 20)}

        opts = [(1, m.PRIMARY)] + (
            [(1, m.FINE), (0.5, m.PRIMARY), (2, m.PRIMARY)] if n == 34 else []
        )
        out[n] = {"raw": records(reduce.outgoing(data, d, "raw", 0)[0])}
        prev = readout.archive(fit.DATA / "fit.json")
        out[n]["coincident"] = records(
            model.outgoing(
                model.sectors(data, d), d, prev["primary"]["strength"], prev["scale"]
            )[0]
        )
        for dist, order in opts:
            tag = build.tag(dist, order)
            f = readout.archive(m.DATA / f"fit-{tag}.json")
            ss = m.eigensystems(data, d, dist, order, n)
            out[n][tag] = records(
                m.outgoing(ss, d, f["primary"]["strength"], f["scale"])[0]
            )
    generate.save_json(m.DATA / "phase-columns.json", out)


if __name__ == "__main__":
    main()
