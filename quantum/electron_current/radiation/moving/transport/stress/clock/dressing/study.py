"""Independent forward and adverse tests of the same matched interaction."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import contact, signed

HERE = Path(__file__).parent
CLOCK = HERE.parent
FILES = [*(HERE/n for n in ("protocol.md", "forecast-push.json", "contact.py",
                            "signed.py", "test_contact.py")),
         *(CLOCK/n for n in ("poles.py", "neutral.py", "source_study.py", "test_source.py",
                             "response/source.py", "response/certificate.py", "response/receiver.py",
                             "response/test_response.py", "records/source.json", "beat.py")),
         CLOCK.parent/"rule.py"]
PARTS = ["tests", "controls", "cert-free", "cert-induced", "fit-free", "fit-induced"]
PARTS += [f"{key}-{n}" for n in (1, 2, 3) for key in ("stability", *contact.TRANSFERS)]
PARTS += [f"field-{n}-{j}" for n in (1, 2, 3) for j in range(2*n)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_contact")
    if part == "controls":
        clock = __package__.rsplit(".", 1)[0]
        return tests(clock+".test_source", clock+".response.test_response")
    key, p, *extra = part.split("-")
    if key in ("cert", "fit"):
        return (signed.certificate if key == "cert" else signed.linear_program)(p)
    if key == "stability":
        return contact.stability(int(p))
    if key == "field":
        return contact.variation(int(p), int(extra[0]))
    return contact.probe(int(p), key)


def review(rows):
    flags, bounds, baseline = [], {}, {}
    for mode in ("free", "induced"):
        cert, estimate = rows["cert-"+mode], rows["fit-"+mode]
        a, b = cert["lower"], cert["upper"]
        if not (0 < a <= b and b-a < 1e-8 and a-1e-7 <= estimate["value"] <= b+1e-7
                and max(map(abs, estimate["errors"])) < b+1e-7):
            flags.append("bounds-"+mode)
        bounds[mode] = [a, b]
    if bounds["free"][0] > bounds["induced"][1]:
        flags.append("nested")
    for n in (1, 2, 3):
        data = rows[f"zero-{n}"]["groups"]
        baseline[str(n)] = {mode: r["ratios"][0] for mode, r in data.items()}
        for s in range(2*n):
            a, b = rows[f"field-{n}-{s}"]["predicted"], data["induced"]["potential"][s]
            if max(abs(x-y) for x, y in zip(a, b, strict=True)) >= 1e-9:
                flags.append(f"source-{n}-{s}")
    return dict(bounds=bounds, ratios=baseline, flags=flags)


if __name__ == "__main__":
    run("bound-dressing", PARTS, FILES, evaluate, review)
