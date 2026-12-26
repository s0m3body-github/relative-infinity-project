"""Pin every trial, including the zero bracket and the signed adverse controls."""
from pathlib import Path
import json

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ...clock.interval import combine
from . import electric, interval

HERE = Path(__file__).parent
STRESS = HERE.parents[1]
CLOCK = STRESS/"clock"
PREVIOUS = STRESS/"records/interval.json"
FILES = [PREVIOUS, *(HERE/f for f in ("protocol.md", "forecast-push.json", "electric.py",
                                      "interval.py", "test_maxwell.py")),
         *(HERE.parent/f for f in ("coulomb.py", "scalar.py", "test_response.py")),
         *(STRESS/f for f in ("spectrum.py", "rule.py", "metric.py")),
         *(CLOCK/f for f in ("interval.py", "beat.py", "poles.py", "neutral.py",
                              "source_study.py", "packets.py", "test_clock.py", "test_source.py",
                              "test_fall.py", "test_interval.py", "records/source.json")),
         *(CLOCK/"response"/f for f in ("certificate.py", "receiver.py", "source.py",
             "refinement.py", "test_response.py", "test_refinement.py", "results.json"))]
PARTS = ["tests", "controls", "limits", "continuum"]
PARTS += [f"field-{m}-{n}" for n in electric.ORDERS for m in electric.MASSES]
PARTS += [f"{tag}-{n}-{r}-{j}" for n, r in interval.GRIDS for tag in interval.RATIOS
          for j in (99, 101)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_maxwell")
    if part == "controls":
        root = __package__.rsplit(".", 2)[0]
        return tests(root+".transverse.test_response", root+".clock.response.test_response",
                     root+".clock.response.test_refinement",
                     *(root+".clock.test_"+k for k in ("source", "clock", "fall", "interval")))
    if part == "limits":
        return electric.limits()
    if part == "continuum":
        return interval.continuum()
    if part.startswith("field-"):
        _, mass, order = part.split("-")
        return electric.trial(int(mass), int(order))
    tag, *nums = part.split("-")
    return interval.spectrum(tag, *map(int, nums))


def errors(point):
    reading, ref = point["reading"], point["reference"]
    return dict(photon=abs(reading["photon"]-ref["photon"]),
                total=abs(reading["total"]-ref["total"]), ward=abs(reading["balance"]),
                trace=0. if point["trace"] is None else abs(reading["total"]-point["trace"]))


def review(rows):
    flags, grids = [], {}
    for n in electric.ORDERS:
        points = [p for m in electric.MASSES for p in rows[f"field-{m}-{n}"]["points"]]
        grids[str(n)] = {k: max(errors(p)[k] for p in points) for k in errors(points[0])}
    fine = grids["384"]
    for key in ("photon", "total", "trace", "ward"):
        if fine[key] >= (1e-9 if key == "ward" else 1e-6):
            flags.append(key)

    def difference(m, other, n):
        group = rows[f"field-{m}-384"]["points"]
        check = rows[f"field-{other}-{n}"]["points"]
        return max(abs(a["reading"][k]-b["reading"][k]) for a, b in zip(group, check, strict=True)
                   for k in ("photon", "total"))

    change = max(difference(m, m, 192) for m in electric.MASSES)
    exchange = max(difference(m, 10-m, 384) for m in electric.MASSES)
    if change >= 1e-5 or exchange >= 1e-6:
        flags.append("refinement")
    sample = rows["field-5-384"]["points"][1]
    ref, raw = sample["reference"], sample["reading"]
    if not (ref["printed"] < -89 and 2.62 < raw["total"] < 2.63 and raw["noSelf"] < 0
            and abs(raw["selfL"]) < 1e-10 and raw["matterL"] > .3):
        flags.append("adverse")

    earlier = json.loads(PREVIOUS.read_bytes())["audit"]
    predictions = rows["continuum"]["points"]
    old = {k: earlier["intervals"][k]["fine"]["fine"]-predictions[k]["closed"]["beat"]
           for k in ("bare", "half")}
    if earlier["flags"] != ["bare", "half"]:
        flags.append("previous")
    ring = {}
    for tag in interval.RATIOS:
        point = predictions[tag]["closed"]
        values = {}
        for n, r in interval.GRIDS:
            pair = [rows[f"{tag}-{n}-{r}-{j}"] for j in (99, 101)]
            if any(row["q"] != point["q"] for row in pair):
                raise ValueError("different intervention")
            values[f"{n}-{r}"] = combine(*pair)
        slope = values["96-4"]["slope"]
        error = slope-point["beat"]
        if abs(error) >= .01:
            flags.append("pitch-"+tag)
        ring[tag] = dict(values=values, slope=slope, target=point["beat"], error=error,
                         pitch=slope-values["64-4"]["slope"],
                         volume=values["64-8"]["slope"]-values["64-4"]["slope"])
    if not ring["left"]["slope"] > 0 > ring["right"]["slope"]:
        flags.append("flanks")
    return dict(grids=grids, change=change, exchange=exchange, old=old, ring=ring, flags=flags)


if __name__ == "__main__":
    run("maxwell-clock", PARTS, FILES, evaluate, review)
