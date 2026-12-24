"""Cross the undisturbed equal-energy runs with pre-evolution Lax data. Keep every miss."""
from rip_queue.science import evidence, verdict
from rip_queue.study_inputs import load
from .review import read
from . import identity, scattering


def evaluate():
    plan = read("spectral-jobs")
    expected = {r["id"]:r for r in plan["controls"]}
    for s in plan["studies"]:
        expected[s["score"]] = dict(recipe=s["study"]+"-score",revision=s["revision"],
            parameters={},count=s["total"]-1,after=s["inputs"])
    packets, hashes = load(expected)
    tests = {r["recipe"]:packets[r["id"]]["checks.json"]["tests"] for r in plan["controls"]}
    if sorted(tests.values())!=[3,4]:
        raise ArithmeticError("missing checks")
    dynamics,spectrum = (packets[s["score"]]["summary.json"] for s in plan["studies"])
    if dynamics["archive"]!=identity.archive() or spectrum["archive"]!=scattering.archive():
        raise ValueError("unmatched source")
    rows = {}
    for w in identity.WIDTHS:
        case = dynamics["groups"]["0/"+w+"/0"]
        mode = spectrum["groups"]["gauss/"+w]
        fine = case["grid"][-1]
        if max(abs(fine["initial"][k]-mode["initial"][j]) for k,j in
               (("norm","Q"),("energy","E"),("momentum","P")))>1.e-8:
            raise ValueError("different initial integrals")
        delta = None
        if len(mode["roots"])==1 and mode["step"] is not None and mode["step"]<1.e-6:
            pole = mode["roots"][0]
            omega = pole["frequency"]
            delta = dict(first=fine["first"]["local"]["rate"]-omega,
                         final=case["fine"]["local"]-omega,
                         receiver=None if case["fine"]["observed"] is None else case["fine"]["observed"]-omega,
                         norm12=case["fine"]["inside"]-pole["Q_branch"],
                         energy12=case["fine"]["retained"]-pole["E_branch"])
        rows[w] = dict(initial=mode["initial"],roots=mode["roots"],root_step=mode["step"],
                       change=delta,final=case["fine"],mesh=case["step"],issues=case["issues"])
    return dict(inputs=hashes,tests=tests,groups=rows,separated=spectrum["phases"],
                issues=spectrum["flags"],historical=spectrum["historical"],
                arc_only=True,parity_change=False)


if __name__=="__main__":
    evidence("comparison",evaluate())
    verdict("diagnostic")
