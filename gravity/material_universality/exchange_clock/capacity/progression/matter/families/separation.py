"""Can the archived S2 observations separate opposite signs of the 3/2 term?"""
import json
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from ... import star, composition
from .. import compare
from .paired import PAIR

CASES=("primary","correlated")


def read_blocks():
    plan=json.loads(Path(__file__).with_name("paired.json").read_text())
    sections={k:[] for k in CASES}
    inputs={}
    for path in Path("/parents").glob("*.json"):
        packet=json.loads(path.read_bytes())
        r=packet["run"]
        if r["recipe"]!=plan["study"]:
            continue  # The two scored references are separately checked by compare.verified.
        if (r["id"]!=path.stem or r["revision"]!=plan["revision"] or
                r["status"]!="completed" or not verified_steps(r,packet["receipts"])):
            raise ValueError("unverified resample block")
        tag=star.GRID[int(r["parameters"]["block"])][0]
        sections[tag].append((r["parameters"],{"star.json":packet["files"]["star.json"]["data"]}))
        inputs[r["id"]]=sha(path)
    return sections,inputs


def assess():
    sections,inputs=read_blocks()
    refs=[]
    for group,study in (("comparators","progress-star-0"),("studies","progress-motion")):
        item,=filter(lambda q:q["study"]==study,compare.PLAN[group])
        data,inputs[item["score"]]=compare.verified(item)
        refs.append(data["panels"])
    cases={}
    for tag in CASES:
        # star.reduce requires the exact full block index set and the paired scores.
        panel=star.reduce(sections[tag],None,laws=PAIR,case_only=tag)[tag]
        steps=[compare.match_inputs(panel,ref[tag]) for ref in refs]
        models={"gr":refs[0][tag]["gr"],"quadratic":refs[1][tag]["smooth"],
                **{law:panel[law] for law in PAIR}}
        if not all(q["scored"] and not q["missing"] for q in models.values()):
            raise ValueError("incomplete calibration")
        result=compare.compare_scores(models)
        delta=np.subtract(*(models[k]["prediction"] for k in PAIR))
        # Descriptive forecast separation in four alternative metrics, not a significance.
        distances={k:composition.distance(delta,composition.metric(q)) for k,q in models.items()}
        cases[tag]=dict(scores=result,covariance_ulps=steps,positive_minus_negative=delta.tolist(),
                        maximum_spectral_difference_kms=float(np.max(abs(delta[-19:]))),
                        maximum_sky_difference_mas=float(np.max(abs(delta[:-19]))),
                        forecast_separation=distances)
    return dict(cases=cases,inputs=inputs)


if __name__=="__main__":
    evidence("separation",assess())
    verdict("diagnostic")
