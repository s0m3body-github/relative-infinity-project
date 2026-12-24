"""Weighted linear refit. The last column is the deformation under test."""

import numpy as np
from .verify import BUILD


def project(d, y, sigma):
    d = d / sigma[:, None]
    y = y / sigma
    norm = np.linalg.norm(d, axis=0)
    if min(norm) <= 0:
        raise ValueError("unidentifiable design")
    u, s, v = np.linalg.svd(d / norm, full_matrices=False)
    if min(s) < 1e-10:
        raise ValueError("rank")
    inv = (v.T / s) / norm[:, None]
    cov = inv @ inv.T
    pars = inv @ (u.T @ y)
    shift = -cov[:-1, -1] / cov[-1, -1]
    conditional = pars[:-1] + shift * pars[-1]
    cc = cov[:-1, :-1] - np.outer(shift, shift) * cov[-1, -1]
    residuals = [y - d[:, :-1] @ conditional, y - d @ pars]
    return dict(
        estimate=pars,
        conditional=conditional,
        cov=cov,
        cc=cc,
        shift=shift,
        cond=max(s) / min(s),
        chi=[float(v @ v) for v in residuals],
        rms=[np.linalg.norm(v) / np.linalg.norm(1 / sigma) * 1e6 for v in residuals],
    )


def verified(raw, coarse, fine, factor=4.9254909476412675e-6):
    def rel(x):
        return np.linalg.norm(x - fine) / np.linalg.norm(fine)

    if rel(coarse) > 2e-6 or min(rel(raw), rel(raw * factor)) > 2e-6:
        raise ValueError("distinct derivative")
    return fine


def profiles():
    a = np.load(BUILD / "arrivals.npz")
    labels = list(a["names"])
    d = a["d"]
    sigma = a["sigma"]
    year = np.floor((a["mjd"] - 57405) / 365.25)
    all_rows = np.ones(len(year), bool)
    settings = {
        "main": all_rows,
        "unscaled": all_rows,
        "gbt": np.char.startswith(a["group"], "GBT_"),
    }
    settings.update({f"omit{j+1}": year != j for j in range(6)})
    out = {}
    cols = ["GAMMA", "DTH", "STIGMA", "H3", "PBDOT"]
    scale = np.array([1e6, 1e6, 1, 1e6, 1e15])
    for key, mask in settings.items():
        w = sigma if key == "unscaled" else sigma * a["weights"]
        indices = [j for j, k in enumerate(labels) if k != "DTH" and np.any(d[mask, j])]
        if np.all(
            d[mask][:, [j for j in indices if labels[j].startswith("JUMP")]].any(axis=1)
        ):
            indices.remove(
                next(j for j in reversed(indices) if labels[j].startswith("JUMP"))
            )
        indices.append(labels.index("DTH"))
        names = [labels[j] for j in indices]
        z = project(d[mask][:, indices], a["y"][mask], w[mask])
        order = [names.index(k) for k in cols]
        priors = a["params"][indices]
        cov = z["cov"][np.ix_(order, order)] * np.outer(scale, scale)
        est = (priors + z["estimate"])[order] * scale
        exc = [j for j in order if j != len(names) - 1]
        factors = np.delete(scale, 1)
        fixed = (priors[:-1] + z["conditional"])[exc] * factors
        error = np.sqrt(np.diag(z["cc"]))[exc] * factors
        out[key] = dict(
            count=int(sum(mask)),
            cols=cols,
            center=est.tolist(),
            cov=cov.tolist(),
            chi=z["chi"],
            rms=z["rms"],
            rank=len(names),
            fixed=fixed.tolist(),
            error=error.tolist(),
            bias=(z["shift"][exc] * factors / 1e6).tolist(),
        )
    return out


if __name__ == "__main__":
    import json
    from pathlib import Path

    result = profiles()
    reference = json.loads(Path(__file__).with_name("profiles.json").read_bytes())
    if set(reference) != set(result):
        raise ValueError("timing profiles")
    for key, row in result.items():
        for label, value in row.items():
            if label == "cols":
                if value != reference[key][label]:
                    raise ValueError("parameter order")
            else:
                np.testing.assert_allclose(
                    value, reference[key][label], rtol=2e-7, atol=2e-10
                )
    (BUILD / "replayed-profiles.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    for k, r in result.items():
        print(
            k,
            *np.round(
                [*r["center"][:2], r["bias"][0], *np.sqrt(np.diag(r["cov"]))[:2]], 4
            ),
        )
