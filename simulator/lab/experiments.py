"""Explicit adapters. No import paths, shell commands or code taken from the manifests."""
from math import isclose

from .binding import frames, interval, pitch, splitting, stability, stress, transport
from .ions import clocks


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


ARCHIVES = {"emitter-transport": transport, "emitter-stability": stability, "emitter-frame": frames,
            "emitter-stress": stress, "emitter-splitting": splitting, "emitter-interval": interval,
            "emitter-pitch": pitch, "mirror-hoi": microwave}


def replay(catalogue, name):
    item = catalogue.studies[name]
    spec = item.spec
    if spec["mode"] == "continuum":
        result = clocks(catalogue, item)
    else:
        result = ARCHIVES[spec["study"]](item.record)
    return dict(id=name, kind=spec["kind"], mode=spec["mode"], scope=spec["scope"],
                archive=spec["sha256"], flags=item.record["flags"], **result)
