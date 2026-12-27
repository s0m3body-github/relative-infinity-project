"""Audit the chosen ten-to-eleven lap transfer without a Pauli propagation rule."""
from fractions import Fraction as F
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .ring_study import FILES as BASE, D
from . import handoff as h

FILES = [*BASE, *(D/f for f in ("ring_study.py", "ring.json", "handoff-plan.md",
                                "handoff-push.json", "test_handoff.py", "handoff.py")),
         f"rip_queue/studies/memory-handoff.json", f"rip_queue/recipes/memory-handoff-run.json",
         f"rip_queue/recipes/memory-handoff-score.json"]
RATIOS = [F(x, 100) for x in (50, 99, 100, 101, 200, 400)]
SCALE = (0., .0001, .001, .003, .01, .03, .05, .1, .2)
PARTS = ["tests", "reference", "axes", *(k+str(j) for j in range(len(RATIOS))
         for k in ("positions", "velocity", "both")), *("one"+str(i) for i in range(13)),
         *("change"+str(i) for i in range(len(SCALE)))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_handoff")
    if part == "axes":
        return dict(**h.axes(), flags=[])
    if part == "reference":
        edges, times = h.route()
        u = h.motion(edges)
        return dict(contacts=edges, times=list(map(str, times)),
                    runs={kind: {action: h.reference(u, kind, action)
                          for action in ("none", "copy", "flip", "blank")}
                          for kind in ("mixed", "correlated")}, flags=[])
    if part.startswith("one"):
        return dict(values=[h.pulse(error=.1, one=13*j+int(part[3:])) for j in range(12)],
                    flags=[])
    if part.startswith("change"):
        a = SCALE[int(part[6:])]
        return dict(delta=a, rotation=h.pulse(error=a), phase=h.pulse(phase=a),
                    both=h.pulse(error=a, phase=a), noise=h.pulse(noise=a),
                    coherence=h.reference(h.motion(h.route()[0], a, a), "mixed"), flags=[])
    return h.cube(part[:-1], RATIOS[int(part[-1])])


def review(rows):
    radius, plane = h.margin()
    drift = []
    def visit(data):
        if isinstance(data, dict):
            for k, v in data.items():
                if k in ("error", "drift"):
                    drift.append(v)
                elif isinstance(v, (dict, list)):
                    visit(v)
        elif isinstance(data, list):
            for v in data:
                visit(v)
    visit(rows)
    flags = ["numeric"] if max(drift) > 1e-10 else []
    scores = [v["read"] for k, z in rows.items() if k.startswith("one") for v in z["values"]]
    return dict(flags=flags, tests=rows["tests"]["tests"], error=max(drift),
                radius=str(radius), wall=plane, axes=rows["axes"]["axes"],
                reference=rows["reference"]["runs"],
                effects={str(z["delta"]): [*(z[key]["read"] for key in ("rotation", "phase",
                                "both", "noise")), z["coherence"]["score"]]
                         for k, z in rows.items() if k.startswith("change")},
                pulse_range=[min(scores), max(scores)],
                corners={k: [[rows[k+str(i)][q] for q in (
                            "total", "same", "correct", "simultaneous", "minimum")]
                            for i in range(len(RATIOS))] for k in ("positions", "velocity", "both")})


if __name__ == "__main__":
    run("memory-handoff", PARTS, FILES, evaluate, review)
