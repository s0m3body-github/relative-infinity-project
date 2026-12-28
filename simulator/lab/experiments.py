"""Explicit adapters. No import paths, shell commands or code taken from the manifests."""
from math import isclose

from .binding import frames, interval, metric, pitch, splitting, stability, stress, transport
from . import bound, cavity, collective, dressing, maxwell, radial, receiver, shell, signals, transverse
from .catalogue import ROOT, read
from .clock_memory import CHECKS as CLOCK_STUDIES, origin, sweep
from .ions import clocks
from .validation import compare


def directions(catalogue, item):
    """Reintegrate the partition. Only the calibration inputs come from the parent."""
    from .direction import audit, trial

    ions = read(ROOT/item.spec["inputs"][0])["ions"]
    calibration = catalogue.studies["emitter-ring.v1"].record["audit"]["clocks"]
    runs, settings = {}, []
    for label, ion, clock in zip(("hydrogen", "lithium", "rest"),
                                 [*ions, None], [*calibration, None], strict=True):
        for rule in ("gauss", "simpson"):
            key = label+"-"+rule
            row = runs[key] = trial(ion, clock, rule)
            saved = item.record["results"][key]
            if row["flags"] or abs(row["direction"]["distance"]-saved["direction"]["distance"]) > 1e-9:
                raise ValueError(f"Changed angular response {key}")
            for a, b in zip(row["settings"], saved["settings"], strict=True):
                if a["setting"] != b["setting"] or a["unit"] != b["unit"]:
                    raise ValueError("Mismatched rest preparation")
                for name, result in a["models"].items():
                    prior = b["models"][name]
                    if (result["verdict"] != prior["verdict"] or
                            any(abs(result[k]-prior[k]) >= 1e-7
                                for k in ("predicted", "signed", "scale", "margin", "linear_margin"))):
                        raise ValueError(f"Changed {key} lifetime for {name}")
        settings.extend(runs[label+"-gauss"]["settings"])
    result = audit(runs)
    if result["flags"] or result["calibrations"] != 5:
        raise ValueError("Incomplete or inconsistent direction test")
    return dict(rows=settings, directions=result["comparisons"], observations=result["observations"],
                comparison=compare(catalogue, item, settings, "comoving", "uniform"))


def microwave(data):
    from simulator import hoi
    decisions = {}
    for case in hoi.CASES:
        live = hoi.report(case)
        prior = data["results"][case]["report"]
        decisions[case] = [live["status"], live["standard"]["status"]]
        for x, y in zip(live["comparison"]["points"], prior["comparison"]["points"], strict=True):
            for name in ("observed", "hajduch_minus_observed", "standard_minus_observed"):
                if not isclose(x[name], y[name], rel_tol=1e-10, abs_tol=1e-10):
                    raise ValueError(f"Changed signed microwave reading in {case}")
    if decisions != data["audit"]["decisions"]:
        raise ValueError("Changed microwave outcomes")
    return dict(decisions=decisions)


FRESH = {"emitter-ring": clocks, "emitter-angle": directions}
ARCHIVES = {**CLOCK_STUDIES, "emitter-transport": transport, "emitter-stability": stability, "emitter-frame": frames,
            "emitter-stress": stress, "emitter-splitting": splitting, "emitter-interval": interval,
            "emitter-pitch": pitch, "bound-beat": bound.beat, "bound-fall": bound.fall,
            "bound-source": bound.source, "radial-exterior": radial.verify,
            "transverse-stress": transverse.verify, "bound-dressing": dressing.contact,
            "internal-transfer": collective.internal, "scale-direction": collective.direction,
            "scale-doublet": collective.doublet, "scale-odd": signals.odd,
            "scale-plane": signals.plane, "scale-arrival": signals.arrival,
            "scale-cavity": cavity.carrier, "scale-flow": cavity.flow, "scale-fringe": cavity.fringe,
            "scale-resolution": cavity.resolution, "scale-chain": shell.chain,
            "scale-pump": shell.pump, "scale-copies": shell.copies}


def replay(catalogue, name):
    item = catalogue.studies[name]
    spec = item.spec
    study = spec["study"]
    if study in ARCHIVES:
        mode = "archive_verification"
        result = ARCHIVES[study](item.record)
    elif study == "present-sweep":
        mode = "archive_verification"
        result = sweep(item.record, catalogue.studies["present-internal.v1"].record)
    elif study == "present-origin":
        mode = "archive_verification"
        result = origin(item.record, catalogue.studies["present-guide.v1"].record)
    elif study == "scale-uniform":
        mode = "archive_verification"
        result = shell.uniform(item.record, name.endswith(".v1"))
    elif study == "scale-transfer":
        mode = "archive_verification"
        result = shell.transfer(item.record, name.endswith(".v1"))
    elif study == "scale-recoil":
        mode = "archive_verification"
        result = cavity.recoil(item.record, catalogue.studies["scale-arrival.v1"].record)
    elif study == "scale-wait":
        mode = "archive_verification"
        result = signals.wait(item.record, catalogue.studies["scale-arrival.v1"].record)
    elif study == "scale-medium":
        mode = "archive_verification"
        result = collective.medium(item.record, catalogue.studies["internal-transfer.v1"].record)
    elif study == "bound-components":
        mode = "archive_verification"
        result = dressing.components(item.record, catalogue.studies["maxwell-pitch.v1"].record)
    elif study == "interval-readout":
        mode = "archive_verification"
        result = dressing.readout(item.record, catalogue.studies["bound-components.v1"].record)
    elif study == "interval-switch":
        mode = "archive_verification"
        result = dressing.switch(item.record, catalogue.studies["interval-readout.v1"].record)
    elif study == "maxwell-clock":
        mode = "archive_verification"
        result = maxwell.verify(item.record, catalogue.studies["emitter-interval.v1"].record)
    elif study == "maxwell-pitch":
        mode = "archive_verification"
        result = maxwell.refine(item.record, catalogue.studies["maxwell-clock.v1"].record)
    elif study == "bound-receiver":
        mode = "archive_verification"
        result = receiver.verify(item.record, catalogue.studies["bound-source.v1"].record)
    elif study == "bound-refine":
        mode = "archive_verification"
        result = receiver.refine(item.record, catalogue.studies["bound-receiver.v1"].record)
    elif study == "bound-interval":
        mode = "archive_verification"
        result = bound.interval(item.record, catalogue.studies["emitter-interval.v1"].record)
    elif study == "emitter-metric":
        mode = "archive_verification"
        result = metric(item.record, catalogue.studies["emitter-splitting.v1"].record)
    else:
        mode = "fresh_calculation"
        result = microwave(item.record) if study == "mirror-hoi" else FRESH[study](catalogue, item)
    return dict(id=name, kind=spec["kind"], mode=spec["mode"], scope=spec["scope"],
                evidence_mode=mode, archive=spec["sha256"], flags=item.record["flags"], **result)
