"""CF4a directional expansion, using published distance moduli and CMB redshifts."""

import argparse
import csv
import gzip
import json
from dataclasses import dataclass
from pathlib import Path

import healpy as hp
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.special import sph_harm_y
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
C_KMS = 299792.458
OUTLIERS = {5037, 10302, 12384, 31586, 32512, 43423, 53805, 59808}
COLUMNS = ["pgc", "group", "velocity", "mu", "error", "lon", "lat", "tf", "fp", "sn"]


def read_catalogue():
    with gzip.open(HERE / "cf4_vizier.tsv.gz", "rt") as stream:
        for line in stream:
            if line.startswith("PGC\t"):
                break
        else:
            raise ValueError("missing VizieR column header")
        next(stream)  # units
        next(stream)  # column widths
        data = np.genfromtxt(stream, delimiter="\t", names=COLUMNS, dtype=float)
    if len(np.unique(data["pgc"])) != len(data):
        raise ValueError("duplicate PGC identifiers")
    redshift = data["velocity"] / C_KMS
    shell = data[(0.01 < redshift) & (redshift < 0.03)]
    removed = sorted(OUTLIERS.intersection(map(int, shell["pgc"])))
    sample = shell[~np.isin(shell["pgc"], removed)]
    for col in COLUMNS[:7]:
        assert np.isfinite(sample[col]).all(), col
    assert (sample["error"] > 0).all()
    return sample, len(shell), removed


def harmonics(lon, lat, lmax=4):
    lon, lat = np.broadcast_arrays(lon, lat)
    phi = np.radians(lon)
    theta = np.radians(90.0 - lat)
    cols = []
    for ell in range(lmax + 1):
        for m in range(-ell, ell + 1):
            y = sph_harm_y(ell, abs(m), theta, phi)
            if m == 0:
                cols.append(y.real)
            else:
                component = y.real if m > 0 else y.imag
                cols.append(np.sqrt(2) * component)
    return np.stack(cols, axis=-1)


def directions(lon, lat):
    lon, lat = np.radians(lon), np.radians(lat)
    return np.stack(
        [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1
    )


def galactic(vector):
    x, y, z = vector / np.linalg.norm(vector)
    return [float(np.degrees(np.arctan2(y, x)) % 360), float(np.degrees(np.arcsin(z)))]


def response(data):
    return np.log10(data["velocity"] / C_KMS) + 5 - data["mu"] / 5


@dataclass
class Fit:
    coef: np.ndarray
    cov: np.ndarray
    clusters: np.ndarray
    influence: np.ndarray

    @property
    def clustered_cov(self):
        return self.influence.T @ self.influence


def fit(data, design):
    sigma = data["error"] / 5
    x = design / sigma[:, None]
    y = response(data) / sigma
    q, r = np.linalg.qr(x, mode="reduced")
    coef = np.linalg.solve(r, q.T @ y)
    r_inv = np.linalg.inv(r)
    cov = r_inv @ r_inv.T
    resid = y - x @ coef
    groups, index = np.unique(data["group"], return_inverse=True)
    scores = np.zeros((len(groups), len(coef)))
    np.add.at(scores, index, resid[:, None] * x)
    # Cluster sandwich, with independent group scores and CR1 finite-sample factor.
    n, k = x.shape
    correction = len(groups) / (len(groups) - 1) * (n - 1) / (n - k)
    return Fit(coef, cov, groups, np.sqrt(correction) * (scores @ cov))


def wald(vector, covariance):
    statistic = float(vector @ np.linalg.solve(covariance, vector))
    return {
        "chi2": statistic,
        "df": len(vector),
        "p": float(chi2.sf(statistic, len(vector))),
    }


def tensor_axes(coef):
    """Convert the fitted l=1 and l=2 sky functions to a vector and a symmetric tensor."""
    basis = np.eye(3)
    vectors = np.vstack(
        (
            basis,
            (basis[0] + basis[1]) / np.sqrt(2),
            (basis[0] + basis[2]) / np.sqrt(2),
            (basis[1] + basis[2]) / np.sqrt(2),
        )
    )
    coords = np.array([galactic(v) for v in vectors])
    y = harmonics(*coords.T, lmax=2)
    dip = y[:3, 1:4] @ coef[1:4]
    quad = y[:, 4:9] @ coef[4:9]
    tensor = np.diag(quad[:3])
    for value, (i, j) in zip(quad[3:], [(0, 1), (0, 2), (1, 2)]):
        tensor[i, j] = tensor[j, i] = value - (quad[i] + quad[j]) / 2
    eig, axes = np.linalg.eigh(tensor)
    direction = axes[:, -1]
    if direction @ dip < 0:
        direction = -direction
    assert abs(np.trace(tensor)) < 1e-12
    contrast_coords = np.array([galactic(direction), galactic(axes[:, 0])])
    y_max, y_min = harmonics(*contrast_coords.T, lmax=2)[:, 4:9]
    return galactic(dip), galactic(direction), eig.tolist(), y_max - y_min


def rows_csv(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def pixel_map(data, result, out):
    nside = 2
    pix = hp.ang2pix(nside, data["lon"], data["lat"], lonlat=True)
    count = np.bincount(pix, minlength=48)
    weight = (5 / data["error"]) ** 2
    weights = np.bincount(pix, weights=weight, minlength=48)
    monopole = result.coef[0] / np.sqrt(4 * np.pi)
    sums = np.bincount(pix, weights=weight * (response(data) - monopole), minlength=48)
    measured = np.full(48, np.nan)
    error = np.full(48, np.nan)
    np.divide(sums, weights, where=weights > 0, out=measured)
    np.divide(1, np.sqrt(weights), where=weights > 0, out=error)
    lon, lat = hp.pix2ang(nside, np.arange(48), lonlat=True)
    rows_csv(
        out / "pixels.csv",
        ["ring_pixel", "l_deg", "b_deg", "galaxies", "eta_dex", "formal_error_dex"],
        zip(range(48), lon, lat, count, measured, error),
    )
    assert sum(count) == len(data)
    peak = np.nanargmax(measured)
    return measured, {
        "peak_eta": float(measured[peak]),
        "peak_error": float(error[peak]),
        "peak_lb": [float(lon[peak]), float(lat[peak])],
        "occupied": int(np.count_nonzero(count)),
        "monopole": float(monopole),
    }


def draw_map(measured, result, out):
    fig, axs = plt.subplots(
        1, 2, figsize=(10, 3.1), subplot_kw={"projection": "mollweide"}
    )
    lon_edges = np.linspace(-np.pi, np.pi, 361)
    lat_edges = np.linspace(-np.pi / 2, np.pi / 2, 181)
    x, y = np.meshgrid(
        (lon_edges[1:] + lon_edges[:-1]) / 2, (lat_edges[1:] + lat_edges[:-1]) / 2
    )
    lon, lat = -np.degrees(x), np.degrees(y)
    pixels = hp.ang2pix(2, lon, lat, lonlat=True)
    quad = harmonics(lon, lat, lmax=2)[..., 4:9] @ result.coef[4:9]
    for ax, values, title, limit in zip(
        axs,
        [measured[pixels], quad],
        ["Measured redshift–distance residual", "Fitted quadrupole alone"],
        [0.052, 0.025],
    ):
        im = ax.pcolormesh(
            lon_edges,
            lat_edges,
            values,
            cmap="RdBu_r",
            vmin=-limit,
            vmax=limit,
            shading="flat",
            rasterized=True,
        )
        ax.set_title(title, fontsize=11)
        ax.set_xticks(
            np.radians([-120, -60, 0, 60, 120]), ["120°", "60°", "0°", "300°", "240°"]
        )
        ax.set_yticks(
            np.radians([-60, -30, 0, 30, 60]), ["−60°", "−30°", "0°", "30°", "60°"]
        )
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.35)
        fig.colorbar(
            im,
            ax=ax,
            orientation="horizontal",
            shrink=0.72,
            pad=0.07,
            aspect=32,
            label="log₁₀ residual (dex)",
        )
    fig.subplots_adjust(left=0.03, right=0.98, bottom=0.08, top=0.89, wspace=0.13)
    fig.savefig(out / "sky_map.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def main(out):
    out.mkdir(exist_ok=True, parents=True)
    data, shell_count, removed = read_catalogue()
    z = data["velocity"] / C_KMS
    y = harmonics(data["lon"], data["lat"])
    result = fit(data, y)
    measured, summary = pixel_map(data, result, out)
    summary.update(
        n=len(data), raw_shell=shell_count, removed=removed, groups=len(result.clusters)
    )
    dip, quad, eig, contrast_gradient = tensor_axes(result.coef)
    summary.update(dipole_lb=dip, quadrupole_lb=quad, quadrupole_eigenvalues_dex=eig)
    rows_csv(
        out / "harmonics.csv",
        ["ell", "m", "coefficient_dex", "formal_error", "group_error"],
        (
            (
                ell,
                m,
                result.coef[i],
                np.sqrt(result.cov[i, i]),
                np.sqrt(result.clustered_cov[i, i]),
            )
            for ell in range(5)
            for m in range(-ell, ell + 1)
            for i in [ell * ell + ell + m]
        ),
    )
    np.savetxt(out / "covariance.csv", result.cov, delimiter=",", fmt="%.12g")
    np.savetxt(
        out / "group_covariance.csv", result.clustered_cov, delimiter=",", fmt="%.12g"
    )
    selector = slice(4, 9)
    summary["quadrupole_test_formal"] = wald(
        result.coef[selector], result.cov[selector, selector]
    )
    summary["quadrupole_test_group"] = wald(
        result.coef[selector], result.clustered_cov[selector, selector]
    )
    cos_angle = directions(data["lon"], data["lat"]) @ directions(295, 5)
    axial = legvander(cos_angle, 4)
    controls = {
        "whole shell": np.ones(len(data), bool),
        "near half": z < 0.02,
        "far half": z >= 0.02,
        "TF only (of TF, FP, SN)": np.isfinite(data["tf"])
        & ~np.isfinite(data["fp"])
        & ~np.isfinite(data["sn"]),
        "FP only (of TF, FP, SN)": np.isfinite(data["fp"])
        & ~np.isfinite(data["tf"])
        & ~np.isfinite(data["sn"]),
    }
    rows = []
    for name, mask in controls.items():
        sub = fit(data[mask], axial[mask])
        for ell in range(1, 5):
            rows.append(
                (
                    name,
                    mask.sum(),
                    ell,
                    sub.coef[ell],
                    np.sqrt(sub.cov[ell, ell]),
                    np.sqrt(sub.clustered_cov[ell, ell]),
                )
            )
    rows_csv(
        out / "axial_controls.csv",
        ["sample", "count", "ell", "coefficient_dex", "formal_error", "group_error"],
        rows,
    )
    # Hold the near-half quadrupole fixed and test it against the far half.
    # Groups can cross the split. Combine their two influence vectors before squaring.
    near = z < 0.02
    a, b = fit(data[near], y[near]), fit(data[~near], y[~near])
    group_ids = np.union1d(a.clusters, b.clusters)
    scores = np.zeros((len(group_ids), 5))
    scores[np.searchsorted(group_ids, a.clusters)] = a.influence[:, selector]
    scores[np.searchsorted(group_ids, b.clusters)] -= b.influence[:, selector]
    summary["near_far_quad_test_group"] = wald(
        a.coef[selector] - b.coef[selector], scores.T @ scores
    )
    # Profile four radial intercepts while retaining common angular coefficients.
    shell_id = np.searchsorted([0.015, 0.020, 0.025], z)
    stratified = fit(data, np.column_stack([y, np.eye(4)[shell_id, 1:]]))
    summary["radial_intercepts_quad_test_group"] = wald(
        stratified.coef[selector], stratified.clustered_cov[selector, selector]
    )
    # Diagnose dependence on coherent angular regions beyond a single galaxy group.
    regions = hp.ang2pix(1, data["lon"], data["lat"], lonlat=True)
    omission = []
    for region in np.unique(regions):
        keep = regions != region
        sub = fit(data[keep], axial[keep])
        omission.append((region, keep.sum(), sub.coef[2]))
    rows_csv(
        out / "omit_region.csv",
        ["omitted_ring_pixel", "retained", "axial_quad_dex"],
        omission,
    )
    values = [row[2] for row in omission]
    summary["omit_region_axial_quad_range"] = [float(min(values)), float(max(values))]
    summary["quadrupole_max_min_ratio"] = float(10 ** (eig[-1] - eig[0]))
    variance = (
        contrast_gradient @ result.clustered_cov[selector, selector] @ contrast_gradient
    )
    summary["max_min_ratio_group_se"] = float(
        np.log(10) * summary["quadrupole_max_min_ratio"] * np.sqrt(variance)
    )
    summary["axial_quad"] = list(map(float, rows[1][3:]))
    (out / "results.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    draw_map(measured, result, out)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    main(parser.parse_args().out)
