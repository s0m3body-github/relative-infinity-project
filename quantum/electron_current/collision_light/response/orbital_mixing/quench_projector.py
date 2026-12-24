"""Generate matched, angle-integrated 2s and 3p detectors for an electron energy."""

import argparse
import json
from ..material_channels import born, integrals
from .contact import DATA


def generate(count, energy):
    d = json.loads(json.dumps(born.calculate(count, DATA, energy)))
    keys = [k for k, v in d["targets"].items() if v in ([0, 1], [1, 1])]
    d["targets"] = {k: d["targets"][k] for k in keys}
    d["born"] = {
        J: [row for row in rows if str(row[0]) in keys] for J, rows in d["born"].items()
    }
    proj = {str(n): integrals.generate_projector(d, n) for n in (144, 224)}
    return {k: d[k] for k in ("targets", "born", "ki", "energy")} | {"projectors": proj}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int, choices=(34, 36))
    p.add_argument("energy", type=int, choices=(55, 100, 200))
    a = p.parse_args()
    (DATA / f"quench{a.count}-{a.energy}.json").write_text(
        json.dumps(generate(a.count, a.energy), separators=(",", ":"), allow_nan=False)
        + "\n"
    )
