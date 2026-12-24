"""Audit matched preparation, replay unchanged controls, and compare the external phase."""
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from rip_queue.study_inputs import load
from .review import read,HERE
from . import identity as i


def evaluate():
    plan = read("identity-jobs")
    expected = {r["id"]:r for r in plan["controls"]}
    study, = plan["studies"]
    expected[study["score"]] = dict(recipe=study["study"]+"-score",revision=study["revision"],
        parameters={},count=study["total"]-1,after=study["inputs"])
    packets, hashes = load(expected)
    prior = {r["recipe"]:packets[r["id"]] for r in plan["controls"]}
    if prior["recurring-followup"]["comparison.json"]!=read("second"):
        raise ValueError("formation review changed")
    freq = prior["recurring-frequency"]["comparison.json"]
    if freq!=read("frequency") or freq["reported"]!=sha(HERE/"reported.json"):
        raise ValueError("frequency comparison changed")
    if prior["recurring-identity-check"]["checks.json"]["tests"]!=3:
        raise ValueError("missing checks")
    current = packets[study["score"]]["summary.json"]
    if current["archive"]!=i.archive():
        raise ValueError("different source")
    earlier = read("formation")["groups"]
    data = current["groups"]
    error = {}
    for d in (*i.m.D,"linear"):
        for tag in ("equal1.4","plain2.8"):
            label = d+"/"+tag
            old = earlier[d+"/2.4/smooth/"+tag[5:]]["grid"]
            new = data[label+"/0"]["grid"]
            error[label] = max(max(abs(x["late"]["observed"]-y["first"]["local"]["rate"]),
                                    abs(x["late"]["inside"]-y["first"]["core"]["inside"]))
                for x,y in zip(old,new,strict=True))
    if max(error.values())>1.e-6:
        raise ArithmeticError("unmatched formation control")
    profiles = {}
    for d in i.m.D:
        for k in i.GRID["coupling"]:
            series = []
            for name in sorted(v for v in i.WIDTHS if v.startswith("equal")):
                r = data[d+"/"+name+"/"+k]
                w = r["fine"]
                series.append(dict(width=name[5:],initial=r["grid"][-1]["initial"],
                    issues=r["issues"],**{j:w[j] for j in ("inside","retained","outer",
                    "local","observed","slope","drift","aperture","emitted")}))
            profiles[d+"/"+k] = series
    return dict(inputs=hashes,archive=current["archive"],control_errors=error,
        profiles=profiles,comparisons=current["comparisons"],flags=current["flags"],
        phase_transfer=freq["transfer"],parity_change=False)


if __name__=="__main__":
    evidence("comparison",evaluate())
    verdict("diagnostic")
