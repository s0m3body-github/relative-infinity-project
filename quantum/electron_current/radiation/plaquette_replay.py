"""Write the finite-emission archive from the two full simulator and parity replays."""

import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from math import exp
from pathlib import Path

from simulator import parity

from . import plaquette

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]
ION_DATA = PROJECT / "quantum/electromagnetism/two_photon"


def canonical_hash(data):
    raw = json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(raw.encode()).hexdigest()


def bounds(interval):
    return [float(interval.low), float(interval.high)]


def archive(replay_dir, destination):
    previous_path = parity.HERE / "replay.json"
    previous = json.loads(previous_path.read_text())
    output = {"previous_case_count": 187, "json_digest": previous["json_digest"], "preparations": {}}
    for preparation in parity.PREPARATIONS:
        reports = json.loads((replay_dir / f"check-{preparation}.json").read_text())["cases"]
        gate = json.loads((replay_dir / f"parity-{preparation}.json").read_text())
        prior_hash = canonical_hash(reports[:187])
        if prior_hash != previous["preparations"][preparation]["reports_sha256"]:
            raise ValueError(f"Earlier {preparation} reports changed")
        if gate != parity.assess(reports, preparation):
            raise ValueError(f"{preparation} priority register and saved results disagree")
        output["preparations"][preparation] = {
            "cases": len(reports), "prior_reports_sha256": prior_hash, "reports_sha256": canonical_hash(reports),
            "verdicts": dict(sorted(Counter(r["status"] + "/" + r["standard"]["status"] for r in reports).items())),
            "reference_passing_cases": gate["reference_passing_cases"], "open_entries": gate["open_targets"],
            "priority_entries": len(gate["targets"]), "protocols_to_review": gate["protocols_to_review"],
            "by_scope": {scope: dict(sorted(Counter(t["status"] for t in gate["targets"]
                                                   if t["scope"] == scope).items()))
                         for scope in ("case", "component", "calibration")},
        }
        if preparation == "ideal":
            output["new_reports"] = reports[187:]
        elif output["new_reports"] != reports[187:]:
            raise ValueError("The atomic studies differ between preparations")
    unit = (replay_dir / "unit.log").read_text()
    if not unit.strip().endswith("OK"):
        raise ValueError("The complete implementation suite must pass")
    output["implementation_tests"] = int(re.search(r"Ran (\d+) tests", unit)[1])
    output["spatial_refinement"] = [{
        "Z": z, "maximum_spacing": label, "relative_to_compton": float(h),
        "lifetime_ns": bounds(plaquette.dipole(z, h).lifetime_ns),
        "maximum_t": float(plaquette.dipole(z, h).shell_t.high),
    } for z in (1, 2) for label, h in (("reduced Compton wavelength", 1), ("Bohr radius", 1/plaquette.atom.ALPHA))]
    ion_files = [ION_DATA / "ion_measurements.csv", ION_DATA / "heavy_ions.csv"]
    inputs = [HERE / "data/quench.csv", HERE / "data/quench_optics.csv", HERE / "beam_test/scans.csv",
              HERE / "data/kelley_t18.csv", PROJECT / "gravity/quantum_exchange/hydrogen_source/lifetimes.csv",
              *ion_files, parity.HERE / "priority.csv"]
    collision = HERE.parent / "collision_light"
    inputs.extend([HERE / "data/impact_ratios.csv", collision / "data/nominal.json", collision / "results/aperture.csv"])
    output["metastable_controls"] = []
    for path in ion_files:
        with path.open(newline="") as stream:
            for r in csv.DictReader(stream):
                interval = plaquette.metastable(int(r["Z"]), r["observable"])
                observed, error = float(r["observed"]), float(r["quoted"])
                lo, hi = bounds(interval)
                output["metastable_controls"].append(dict(
                    ion=r["ion"], observable=r["observable"], bounds=[lo, hi], observed=observed, error=error,
                    reference=float(r["standard"]), signed_bounds_in_errors=[(lo-observed)/error, (hi-observed)/error],
                    source="https://doi.org/"+r["measurement_doi"]))
    output["inputs_sha256"] = {str(p.relative_to(PROJECT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    destination.mkdir(parents=True, exist_ok=True)
    beam = next(r for r in reports if r["case"] == "hydrogen-plaquette-beam")
    with (destination / "beam.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["run","set","speed_input","beat_cm_per_ns","nominal_keV","separation_cm",
                         "observed_far_near","count_lower","count_upper","finite","standard",
                         "finite_minus_observed","standard_minus_observed","time_steps","log_lower","log_upper",
                         "finite_inside","standard_inside"])
        for r in beam["beam_controls"]:
            for name, suffix in (("quantum beats", ""), ("accelerator energy", "_at_setting")):
                h, s = exp(r["plaquette_log"+suffix]), exp(r["reference_log"+suffix])
                writer.writerow([r["run"],r["set"],name,r["beat_speed_cm_per_ns"],r["nominal_energy_keV"],
                                 r["delta_cm"],r["survival"],r["lower"],r["upper"],h,s,h-r["survival"],
                                 s-r["survival"],r["time_steps"+suffix],*r["time_log_bounds"+suffix],
                                 r["plaquette_inside"+suffix],r["reference_inside"+suffix]])
    (destination / "replay.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay_dir", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    archive(args.replay_dir, args.destination)
