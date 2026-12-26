"""Reproduce the two covers after adding the analytic sign proof."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import clock_sign_audit as audit

PARTS = ["tests", "rational", "arb", "identity", "coefficients"]
FILES = [audit.HERE/name for name in (
    "clock_signs.md", "clock_sign_audit.py", "test_clock_sign_audit.py", "clock_bounds.py",
    "clock_fourth.py", "clock_fourth_results.json", "clock_bounds_results.json",
    "clock_directions_results.json")]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_clock_sign_audit")
    fn = {"arb": audit.arb_cover, "rational": audit.rational,
          "coefficients": audit.coefficients, "identity": audit.identities}[part]
    return dict(flags=[], **fn())


def review(rows):
    flags = []
    a, r = rows["arb"], rows["rational"]
    if len(a["fixed_lower"]) != r["cells"] or a["original_leaves"] != 20:
        flags.append("coverage")
    if set(r["tones"]["unresolved"]) != {"0.005", "0.0025"}:
        flags.append("tail")
    if rows["identity"]["points"] != 151 or len(rows["coefficients"]["coefficients"]) != 6:
        flags.append("comparison")
    return dict(flags=flags, lower_thousandths=r["lower_thousandths"], arb_cells=len(a["fixed_lower"]))


if __name__ == "__main__":
    run("clock-signs", PARTS, FILES, evaluate, review)
