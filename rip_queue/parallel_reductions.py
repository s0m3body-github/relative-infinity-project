"""Join completed Brain attempts on their frozen physical and numerical inputs."""

import json
from math import pi, sqrt
from pathlib import Path
import sys
import numpy as np
from .data import sha
from .science import evidence, verdict


def verified_steps(run, receipts):
    # A resumed step can have an earlier operational failure in its audit trail.
    last = {r["step"]: r["ok"] for r in receipts}
    return run["step"] == run["total"] and last == dict.fromkeys(range(run["total"]), True)


def parents(recipe, revision_group=None):
    allowed = (recipe,) if isinstance(recipe, str) else tuple(recipe)
    seen = set()
    revisions = {}
    packets = []
    hashes = {}
    for path in sorted(Path("/parents").glob("*.json")):
        d = json.loads(path.read_bytes())
        r = d["run"]
        if (
            r["recipe"] not in allowed
            or r["status"] != "completed"
            or path.stem != r["id"]
            or not verified_steps(r, d["receipts"])
        ):
            raise ValueError(f"Invalid parent evidence {path.name}")
        key = json.dumps(r["parameters"], sort_keys=True)
        if key in seen:
            raise ValueError("Duplicate calibration or sector")
        seen.add(key)
        group = revision_group(r["parameters"]) if revision_group else None
        revisions.setdefault(group, set()).add(r["revision"])
        hashes[r["id"]] = sha(path)
        packets.append((r["parameters"], {k: v["data"] for k, v in d["files"].items()}))
    if not revisions or any(len(group) != 1 for group in revisions.values()):
        raise ValueError("Missing or inconsistent physical revision")
    return packets, hashes


def cosmic(scale, exp, curv, level):
    from cosmology.expansion_rate.acoustic import distances, records as acoustic
    from cosmology.expansion_rate.acoustic.recombination.supplies.growth import records
    from cosmology.expansion_rate.acoustic.recombination.evolve import PARAMETERS

    packets, hashes = parents("cosmic-common-history")
    shifts = {}
    fine = None
    for p, files in packets:
        if (p["scale"], p["exponent"], p["curvature"], p["level"]) != (
            scale,
            exp,
            str(curv),
            level,
        ):
            raise ValueError("Mismatched cosmic parameters")
        for r in files["cosmic-joint.json"]["rows"]:
            if r["refined"]:
                fine = r
            else:
                shifts[r["shift"]] = r
    expected = {"central"} | {f"{k}{s:+d}" for k in PARAMETERS for s in (-1, 1)}
    if set(shifts) != expected or fine is None:
        raise ValueError("Missing paired cosmic controls")
    centre = shifts["central"]
    obs = records.archive()["observations"]
    rows, dcov = distances.observations()
    panels = {}
    for who in ("candidate", "standard"):
        scores = {}
        for k in ("acoustic", "desi", "act"):

            def reading(r):
                return (
                    r["acoustic" if who == "candidate" else "standard_acoustic"]
                    if k == "acoustic"
                    else r[who + "_sky"][k]
                )

            record = reading(centre)
            units = np.asarray(dcov if k == "acoustic" else record["measurement_cov"])
            slopes = np.array(
                [
                    (
                        np.subtract(
                            reading(shifts[n + "+1"])["prediction"],
                            reading(shifts[n + "-1"])["prediction"],
                        )
                    )
                    / 2
                    for n in PARAMETERS
                ]
            )
            total = units + slopes.T @ slopes
            residual = np.array(record["residual"])
            chi = float(residual @ np.linalg.solve(total, residual))
            threshold = acoustic.THRESHOLD if k == "acoustic" else records.LIMIT
            scores[k] = dict(
                chi2=chi,
                threshold=threshold,
                passes=chi <= threshold,
                residual=residual.tolist(),
                fixed_input_chi2=record["chi2"],
                external_covariance=(slopes.T @ slopes).tolist(),
                refinement_shift=np.subtract(
                    reading(fine)["prediction"], record["prediction"]
                ).tolist(),
            )
        for k in ("methanol", "ytterbium"):
            rec = centre[k]
            field = "predicted" if who == "candidate" else "reference"
            v = rec[field]
            vals = [s[k][field] for s in shifts.values()]
            pull = (v - rec["measured"]) / rec["se"]
            scores[k] = dict(
                nominal=v,
                signed_measurement_errors=pull,
                passes=abs(pull) <= 1.96,
                refined=fine[k][field],
                sampled_external_range=[min(vals), max(vals)],
            )
        firas = centre["firas"]
        y = firas["total_micro_y" if who == "candidate" else "reference"]
        scores["firas"] = {
            "value": y,
            "limit": firas["limit"],
            "passes": abs(y) <= firas["limit"],
        }
        panels[who] = scores
    evidence(
        "joint-score",
        dict(
            scale=scale,
            exponent=exp,
            curvature=curv,
            initial_excess=level / 40,
            panels=panels,
            six_central_criteria=all(v["passes"] for v in panels["candidate"].values()),
            conditional_thermal_recipient_micro_y=centre["firas"][
                "conditional_full_release_z50_micro_y"
            ],
            inputs=hashes,
        ),
    )
    verdict("diagnostic")


def cloud(law, n):
    from . import exit_campaign as campaign, exit_williams
    from .cloud_contact import CloudField, strengths
    from quantum.electron_current.collision_light.response.distorted_return import (
        measurements,
        coupled_replay,
        spin,
    )
    from quantum.electron_current.collision_light.response.pair_contact import figure
    from quantum.electron_current.collision_light.response.separated_pair import (
        phase,
        controls,
    )

    packets, hashes = parents("hydrogen-cloud-contact")
    results = {}
    fits = []
    for p, files in packets:
        if (p["law"], p["target"]) != (law, str(n)):
            raise ValueError("Mismatched encounter parents")
        fits.append(files["calibration.json"]["fit"])
        for k, v in files.items():
            if k.startswith("cloud-"):
                results[float(k[6:-5])] = v
    if len(packets) != 3 or any(f != fits[0] for f in fits):
        raise ValueError("The 100 eV training changed across shards")

    def lookup(target, r, e):
        if target != n or r != 40:
            raise ValueError("Incorrect target")
        return results[e]

    old = controls.shell(
        n,
        mode="distorted",
        lookup=measurements.result,
        phase_report=lambda count: measurements.phase(count, "distorted"),
    )
    field = CloudField(law, mesh=campaign.GRIDS["primary"][0])
    g = fits[0]["primary"]["strength"]
    summary = {}
    if n in (34, 36):
        campaign.stage(campaign.groups()[f"n{n}-e54.4"])
    for mode, s in zip(("distorted", "transit"), strengths(g, 54.4), strict=True):

        def phases(count):
            return phase.measured_panel(
                "cloud-phase", results[16.5]["laws"][mode]["low"]
            )

        panel = controls.shell(n, mode=mode, lookup=lookup, phase_report=phases)
        panel["both_phase_curves"] = phases(n)["comparison"]["points"]
        panel["two_reference_curves"] = list(figure.readings())
        changes = coupled_replay.coverage(old, panel)
        panel["changes"] = changes
        fletcher = []
        for r in measurements.ion_rows():
            val = results[r["energy_eV"]]["laws"][mode]["finite"]["asymmetry"]
            diff = val - r["combined"]
            fletcher.append(
                dict(
                    **r,
                    predicted=val,
                    reversed_pull=(val - r["rev"]) / r["rev_error"],
                    combined_pull=diff
                    / r["combined_plus" if diff >= 0 else "combined_minus"],
                )
            )
        panel["fletcher"] = fletcher
        if n == 34:
            rs = [results[e]["laws"][mode]["finite"] for e in (55.4, 57, 58.6)]
            panel["3.2_eV_beam"] = spin.asymmetry(
                *(
                    sum(w * r[k] for w, r in zip((0.25, 0.5, 0.25), rs, strict=True))
                    for k in ("singlet", "triplet")
                )
            )
        if n in (34, 36):
            panel["wave_audit"] = exit_williams.audit_field(n, 54.4, field, s)
        low = results[54.4]["laws"][mode]["low"]
        summary[mode] = dict(
            summed=low["100"]["excitation"],
            ratio=low["100"]["two_s"] / low["100"]["two_p"],
            two_s_20=low["20"]["two_s"],
            counts=panel["counts"],
            gains=len(changes["gained"]),
            losses=len(changes["lost"]),
        )
        evidence("panel-" + mode, panel)
    evidence(
        "joint-score",
        dict(target=n, law=law, strength=g, results=summary, inputs=hashes),
    )
    verdict("diagnostic")


def incident_waves(packets, grid, through):
    waves = {
        p["j"]: f["hex-incident.json"]["rows"] for p, f in packets if p["grid"] == grid
    }
    if set(waves) != set(range(through + 1)) or len(packets) != through + 1:
        raise ValueError("Incomplete independent partial-wave set")
    # The outgoing optical theorem fixes the elastic sign in S = 1 - 2 pi i k T.
    raw = next(r for r in waves[0] if (r["target"], r["spin"]) == ("1s", 0))["bray_T"]
    sign = -1 if raw[1] > 0 else 1
    return waves, sign


def replace_incident(group, vis, energies, ki, waves, js, sign):
    """Replace the visible incoming amplitudes using the elastic optical-theorem sign."""
    for j in js:
        index = {(r["target"], r["spin"], r["ell"]): r for r in waves[j]}
        for col in group[str(j)]["open"]:
            a, ell = col[:2]
            if a not in vis:
                continue
            target = vis.index(a)
            kf = sqrt(ki * ki + 2 * (energies[0] - energies[target]))
            name = ("1s", "2s", "2p")[target]
            for s in (0, 1):
                t = sign * complex(*index[name, s, ell]["bray_T"])
                z = (1 if target == 0 else 0) - 2j * pi * sqrt(ki * kf) * t
                col[2 + s] = [z.real, z.imag]


def hex_detector(grid, n, through=16):
    from . import exit_campaign as camp
    from .hex_incident import EV
    from quantum.electron_current.collision_light import readout
    from quantum.electron_current.collision_light.response.distorted_return import (
        model,
        band_phase,
    )
    from quantum.electron_current.collision_light.response.angular_exchange import (
        primary,
    )
    from quantum.electron_current.collision_light.response.separated_pair import (
        material,
    )
    from quantum.electron_current.collision_light.response.spectral_target import reduce

    packets, hashes = parents("hex-incident", revision_group=lambda p: p["j"] > 16)
    waves, sign = incident_waves(packets, grid, through)
    calibration = {}
    for ref in ("70", "80"):
        delta = [
            sign * complex(*r["bray_T"]) - complex(*r[ref]["reference"])
            for j in range(5)
            for r in waves[j]
        ]
        calibration[ref] = dict(
            complex_RMS=float(np.sqrt(np.mean(np.abs(delta) ** 2))),
            maximum=float(max(abs(x) for x in delta)),
            signed=[[z.real, z.imag] for z in delta],
        )
    field = camp.Field("primary", mesh=camp.GRIDS["primary"][0])
    camp.restore(camp.groups()[f"n{n}-e54.4"], field)
    cfg, direct, data = reduce.load(n, 40, EV, field.source(n, EV))
    vis = data["visible"]
    ki = direct["ki"]
    ekey = str(EV)
    group = data["partials"][ekey]
    g = json.loads(
        (Path(__file__).parent / "datasets/coupled-exit-fit.json").read_bytes()
    )["fit"]["primary"]["strength"]
    observations = (
        list(primary.points("summed"))
        + list(primary.points("orbitals"))
        + list(primary.points("photon"))
    )

    def readings(cols, **options):
        vals = {
            a: readout.intensities(cols, EV, a, **options)
            for a in sorted({p.angle for p in observations} | {100, 20})
        }
        ratio = vals[100]["two_s"] / vals[100]["two_p"]
        y, w, ref = band_phase.ratio_rows()[100]
        return dict(
            summed=vals[100]["excitation"],
            ratio=ratio,
            two_s_20=vals[20]["two_s"],
            ratio_residual=ratio - y,
            ratio_ref_residual=ref - y,
            printed_ratio_width=w,
            panel=[
                dict(
                    angle=p.angle,
                    component=p.label,
                    observed=p.observed,
                    width=p.two_sd,
                    predicted=vals[p.angle][p.channel],
                    standard=p.reference,
                    residual=vals[p.angle][p.channel] - p.observed,
                )
                for p in observations
            ],
        )

    def propagate(strength):
        sectors = field.sectors(n, direct, data)
        blocks, flux = material.outgoing(sectors, direct, strength, model.SCALE)
        return reduce.low_columns(data, direct, cfg, blocks), flux

    runs = {}
    base, _ = propagate(0.0)
    energies = base["target"]["energies"]
    replacements = [("original", ()), ("J5-16", range(5, 17)), ("J0-16", range(5))]
    if through >= 24:
        replacements.append(("J0-24", range(17, 25)))
    if through == 32:
        replacements.append(("J0-32", range(25, 33)))
    for label, js in replacements:
        replace_incident(group, vis, energies, ki, waves, js, sign)
        for mode, st in [("incident", 0.0), ("calibrated_exit", g)]:
            cols, flux = propagate(st)
            runs[label + "_" + mode] = dict(flux_defect=flux, **readings(cols))
            if label.startswith("J0-") and mode == "incident":
                limit = int(label.removeprefix("J0-"))
                runs[f"ECS_through_{limit}"] = readings(cols, lmax=limit, topup=False)
                runs[f"ECS_through_{limit}_with_Born_tail"] = readings(cols, lmax=limit)
    evidence(
        "joint-score",
        dict(
            target=n,
            grid=grid,
            through=through,
            elastic_sign=sign,
            low_wave_controls=calibration,
            results=runs,
            inputs=hashes,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    mode, *p = sys.argv[1:]
    if mode == "cosmic":
        cosmic(p[0], *map(int, p[1:]))
    elif mode == "cloud":
        cloud(p[0], int(p[1]))
    elif mode == "hex":
        hex_detector(p[0], *map(int, p[1:]))
