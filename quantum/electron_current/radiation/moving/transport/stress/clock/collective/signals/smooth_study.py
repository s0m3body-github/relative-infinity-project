"""Compare operating histories at fixed source, receiver, rise and gain."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import smooth as s
from .wait_study import FILES as EARLIER, HERE

FILES = [*EARLIER, *(HERE/f for f in ("wait_study.py", "delays.json", "switch.md",
                                      "switch-push.json", "smooth.py", "test_smooth.py"))]
PARTS = ["tests", "control"]+[f"{kind}-{held}-{tau}-{cut}" for kind in ("local", "internal")
        for held in (0, 1) for tau in s.a.RISES for cut in (16, 32)]


def evaluate(part):
    if part in ("control", "tests"):
        return tests(__package__+(".test_smooth" if part == "tests" else ".test_wait"))
    kind, held, tau, cutoff = part.split("-")
    return s.trial(kind, int(held), int(tau), int(cutoff))


def review(rows):
    flags, comparison, selected = [], {}, {}
    residual = energy = 0.
    for key in PARTS[2:]:
        if key.endswith("-32"):
            for mode in s.MODES:
                a, b = [rows[key[:-2]+cut]["arms"][mode] for cut in ("16", "32")]
                energy = max(energy, max(abs(x-y) for x, y in zip(a["excess"], b["excess"])))
                for p, q in zip(a["pairs"], b["pairs"]):
                    residual = max(residual, max(abs(x-y) for x, y in zip(p["series"], q["series"])))
    if residual >= 1e-6:
        flags.append("resolution")
    for mode in s.MODES:
        comparison[mode] = {}
        for tau in s.a.RISES:
            arms = [r["arms"][mode] for r in rows.values() if r.get("cutoff") == 32 and r["tau"] == tau]
            pairs = [p for a in arms for p in a["pairs"]]
            samples = [v for p in pairs for v in p["series"]]
            comparison[mode][tau] = dict(peak=arms[0]["peak"], samples=len(samples),
                    bound=max(p["envelope"] for p in pairs),
                    total=max(p["envelope"]+abs(p["target"]-1) for p in pairs),
                    maximum=max(map(abs, samples)), misses=sum(abs(v) >= .01 for v in samples),
                    check=max(p["check"] for p in pairs), detector=max(p["detector"]["error"] for p in pairs),
                    energy=arms[0]["excess"], max_energy=max(max(a["excess"]) for a in arms))
        point = rows["local-1-128-32"]["arms"][mode]["pairs"][2]
        selected[mode] = dict(spectral=point["series"][188], direct=point["direct"]["188"],
                              bit=point["detector"]["value"]-point["target"])
    if abs(selected["cosine"]["bit"]+.01841058) > 1e-6:
        flags.append("lost-failure")
    return dict(comparison=comparison, selected=selected, residual=residual, energy=energy, flags=flags)


if __name__ == "__main__":
    run("scale-smooth", PARTS, FILES, evaluate, review)
