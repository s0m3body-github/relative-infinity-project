"""Controlled changes on a fixed set of inputs. No assumptions are deleted from history."""
from math import isclose

from .catalogue import SPECS, read, versioned
from .experiments import replay
from .validation import compare


def same_inputs(a, b):
    for field in ("observed", "observed_se", "setting", "standard", "standard_minus_observed"):
        if a[field] != b[field]:
            raise ValueError(f"Changed comparison input {field}")


def widths(cases):
    from simulator.evidence import hydrogen_extra_width
    from .providers import routes

    comparisons = []
    for prep in read(SPECS/"register.json")["preparations"]:
        for name in sorted(cases):
            before = routes(prep)[name].evaluate()
            after = hydrogen_extra_width(helium=name == "helium-ion-extra-width",
                                         additional_width=False)
            if (any(before[k] != after[k] for k in ("case", "criterion", "standard", "source"))
                    or before["comparison"]["unit"] != after["comparison"]["unit"]):
                raise ValueError(f"Changed calibration or criterion for {name}")
            points = []
            for a, b in zip(before["comparison"]["points"], after["comparison"]["points"], strict=True):
                same_inputs(a, b)
                if not isclose(b["hajduch"], 2*a["hajduch"], rel_tol=1e-12):
                    raise ValueError("The ordinary width moved")
                points.append(dict(setting=a["setting"], observed=a["observed"],
                                   observed_se=a["observed_se"], standard=a["standard"],
                                   standard_minus_observed=a["standard_minus_observed"],
                                   before=a["hajduch"], after=b["hajduch"],
                                   signed_before=a["hajduch_minus_observed"],
                                   signed_after=b["hajduch_minus_observed"],
                                   margin_before=2*a["observed_se"]-abs(a["hajduch_minus_observed"]),
                                   margin_after=2*b["observed_se"]-abs(b["hajduch_minus_observed"])))
            comparisons.append(dict(case=name, preparation=prep, points=points,
                                    criterion=before["criterion"], source=before["source"],
                                    unit=before["comparison"]["unit"], reference=before["standard"],
                                    before=before["status"], after=after["status"],
                                    evidence_mode="fresh_calculation"))
    return comparisons


def intervene(lab, original, replacement=None):
    """List the full declared impact even when only some observables have an adapter."""
    term = versioned(original)
    other = versioned(replacement) if replacement else None
    if term not in lab.assumptions or (other and other not in lab.assumptions) or term == other:
        raise ValueError("Expected distinct, declared assumptions")
    impact = lab.impact([term])
    remaining = set(impact["measurements"]) | set(impact["experiments"])
    report = dict(original=term, replacement=other, impact=impact, comparisons=[], credit=False,
                  scope="Declared links only. Unlisted dependencies have not been excluded.",
                  limitations=["No validated intervention for this combination."])
    if (term, other) == ("second-width.v1", None):
        cases = {"hydrogen-extra-width", "helium-ion-extra-width"}
        if not cases <= remaining:
            raise ValueError("Missing second-width dependencies")
        report.update(comparisons=widths(cases),
                      limitations=["Ordinary current retained. Both preparations reuse the same data.",
                                   "No test of a changed current or an unequal additional width."])
        remaining -= cases
    elif term == "boost-vertex.v1" and other in ("uniform-lab.v1", "lab-vertex.v1"):
        run = replay(lab, "emitter-angle.v1")
        alt = "uniform" if other == "uniform-lab.v1" else "laboratory"
        rows = run["rows"]
        report.update(comparisons=[
            dict(setting=r["setting"], unit=r["unit"], evidence_mode=run["evidence_mode"],
                 before=r["models"]["comoving"], after=r["models"][alt],
                 reference=r["models"]["standard"]) for r in rows],
            tradeoffs=compare(lab, lab.studies[run["id"]], rows, "comoving", alt),
            limitations=["Only continuum rates at the two measured beams. No new hard-mode calculation.",
                         "No measured hemispheric counts or priced angular detector."])
        if alt == "uniform":
            report["directions"] = run["directions"]
        else:
            report["limitations"].append("No laboratory-only angular partition in this trial.")
        remaining -= {"emitter-ring.v1", "emitter-angle.v1"}
    elif (term, other) == ("volume-contact.v1", None):
        run = replay(lab, "emitter-metric.v1")
        report.update(comparisons=[dict(setting="strain-null-48-128", before=run["strain"],
                                        after=run["frozen"], evidence_mode=run["evidence_mode"],
                                        criterion="Absolute strain below 2e-6")],
                      limitations=["Only the central strain comparison has a frozen-contact control.",
                                   "The flat binding interaction remains present."])
        # The other grids and the lapse sequence have no paired control.
    report["unimplemented"] = sorted(remaining)
    return report


def equivalences(lab):
    """Only assert equality on named observables. A new measurement can split each pair."""
    ion = intervene(lab, "boost-vertex", "uniform-lab")
    grav = replay(lab, "emitter-stress.v1")
    rows = lab.studies[grav["id"]].record["results"]["stress"]["rows"]
    forward, central = rows[0], rows[6]
    if not (forward["Q"] == 0 and abs(forward["minimal"]-forward["half"]) < 1e-9
            and abs(central["minimal"]-central["half"]) > .08):
        raise ValueError("Unresolved metric witness")
    return [
        dict(experiment="emitter-angle.v1", models=["boost-vertex.v1", "uniform-lab.v1"],
             same="Angular integral of the soft emission rate, and the lifetime at each calibration.",
             controls="Rest and balanced untagged beams", distinguishing="Tagged positive hemisphere",
             predictions=ion["directions"]["hydrogen"]["positive"],
             evidence_mode="fresh_calculation", angular_measurement=False),
        dict(experiment=grav["id"], models=["scalar-curvature.v1 at 0", "scalar-curvature.v1 at 1/2"],
             same="Flat preparation and forward gravitational normalization",
             controls="Retain the failed volume check on the improved tensor at high transfer.",
             distinguishing="Signed response to external conformal field", Q=central["Q"],
             predictions={k: central[k] for k in ("minimal", "half")},
             evidence_mode=grav["evidence_mode"], gravitational_measurement=False)
    ]
