"""Invert the reference-passing 140-degree orbital measurements in detector units."""

from fractions import Fraction as F


def intersection(lo, hi):
    return (lo, hi) if lo <= hi else None


def allowed_yields(s_band, p_band, ratio, s, p):
    sl, sh = map(F, s_band)
    pl, ph = map(F, p_band)
    rl, rh = map(F, ratio)
    if not (0 < pl <= ph and 0 < rl <= rh and 0 <= sl <= sh):
        raise ValueError("Invalid orbital measurement")
    lowest_p, highest_p = max(pl, sl / rh), min(ph, sh / rl)
    if lowest_p > highest_p:
        raise ValueError("The absolute and ratio windows have no common point")
    minimum = lowest_p + max(sl, rl * lowest_p)
    maximum = highest_p + min(sh, rh * highest_p)
    total = s + p
    return dict(
        minimum_total=minimum,
        maximum_total=maximum,
        shortfall=minimum - total,
        p_at_fixed_total=intersection(
            max(pl, total - sh, total / (1 + rh)), min(ph, total - sl, total / (1 + rl))
        ),
        s_at_fixed_p=(
            intersection(max(sl, rl * p), min(sh, rh * p)) if pl <= p <= ph else None
        ),
        p_at_fixed_s=(
            intersection(max(pl, s / rh), min(ph, s / rl)) if sl <= s <= sh else None
        ),
    )


def analyse(panel):
    rows = {r["label"]: r for r in panel if r["angle"] == 140}
    labels = ("2s method 1", "2s method 2", "2p", "2s/2p")

    def band(label):
        r = rows[label]
        y, w = (F(str(r[k])) for k in ("observed", "printed_width"))
        return y - w, y + w

    for label in labels:
        lo, hi = band(label)
        if not lo <= F(str(rows[label]["standard"])) <= hi:
            raise ValueError("The 140-degree reference controls changed")
    s1, s2 = map(band, labels[:2])
    s, p = (F(str(rows[k]["prediction"])) for k in (labels[0], labels[2]))
    if (
        abs(float(s + p) - rows["summed"]["prediction"]) > 1e-12
        or abs(float(s / p) - rows["2s/2p"]["prediction"]) > 1e-10
    ):
        raise ValueError("Detector total or ratio differs from its absolute yields")
    result = allowed_yields(
        (max(s1[0], s2[0]), min(s1[1], s2[1])), band("2p"), band("2s/2p"), s, p
    )
    return dict(
        frozen_s=float(s),
        frozen_p=float(p),
        printed_total=list(map(str, band("summed"))),
        readings={k: rows[k] for k in (*labels, "summed")},
        **{
            k: (
                [str(x) for x in v]
                if isinstance(v, tuple)
                else str(v) if v is not None else None
            )
            for k, v in result.items()
        }
    )


def run():
    from .parallel_reductions import parents
    from .science import evidence, verdict
    from .spin_energy import ORIGIN

    packets, hashes = parents(
        ("hydrogen-paired-phases", "hydrogen-frozen-target-transfer"),
        revision_group=lambda p: bool(p),
    )
    frozen = "a3b29794be384e7b9d0b20841d19f177"
    if set(hashes) != {ORIGIN, frozen}:
        raise ValueError("The two frozen detector preparations are required")
    panels = {}
    for params, files in packets:
        if params:
            panels.update(files["joint-orbital-phases.json"]["panels"])
        else:
            panels.update(
                {
                    m: t["rows"]
                    for m, t in files["frozen-transfer.json"]["targets"].items()
                }
            )
    if set(panels) != {"34", "36", "radial", "angular"}:
        raise ValueError("Expected four atoms")
    evidence(
        "backward-budget",
        dict(
            units="Bohr^2/sr",
            inputs=hashes,
            targets={m: analyse(p) for m, p in panels.items()},
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run()
