"""Compare the five resolved integrals against the same finite model and independent CCC tables."""

import json
from ..material_channels import model, measurements, n3
from ... import records
from . import ccc, quench
from .contact import DATA


def comparison():
    reference = ccc.interpolation(54.4)
    observations = {
        "2p": dict(
            observed=2.79,
            lower=2.55,
            upper=3.03,
            kingston=2.8526,
            source="Williams (1981), Table 2, two-standard-deviation limits",
        )
    }
    for row in records.rows(model.DATA / "williams2006_totals.csv"):
        observations[row["orbital"]] = {
            k: float(row[k]) for k in ("observed", "lower", "upper", "ccc", "pecs")
        }
        observations[row["orbital"]][
            "source"
        ] = "Williams et al. (2006), Fig. 5, one statistical bar, separate shared 25% scale"
    result = {}
    for n in (34, 36):
        result[n] = {}
        for kind in ("raw", "coulomb", *model.DIPOLE_CONTACTS):
            g = measurements.calibration(n, kind)
            q = n3.totals(n, kind, g)
            result[n][kind] = dict(
                integrals=q,
                quench_at_54_4=quench.yield_in_plot_units(q),
                quench_at_55=quench.predictions(n, kind, g, (55,))[0]["quench"],
            )
    return dict(observed=observations, curtin=reference, finite=result)


if __name__ == "__main__":
    (DATA / "integrated54.json").write_text(
        json.dumps(comparison(), indent=2, allow_nan=False) + "\n"
    )
