"""Combine the figure audit, bounded-memory optimizations and design checks."""
import json
from . import design, memory
from .panel import HERE

PARTS = [*[f"window-{n}" for n in memory.WINDOWS], *[f"states-{n}" for n in (1, 2, 3, 4)],
         "means", "controls", "no-ceiling"]


def evaluate(key):
    panel = json.loads((HERE/"panel.json").read_text())
    if key == "means":
        return memory.compare(panel)
    if key == "controls":
        return design.controls()
    if key == "no-ceiling":
        return memory.sensitivity(panel)
    kind, n = key.split("-")
    if kind == "window":
        return memory.evaluate(panel, int(n))
    if kind == "states":
        return design.evaluate(int(n))
    raise ValueError(key)


if __name__ == "__main__":
    print(json.dumps({key: evaluate(key) for key in PARTS}, indent=2, allow_nan=False))
