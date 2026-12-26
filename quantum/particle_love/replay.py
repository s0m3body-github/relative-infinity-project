"""Reproduce the two-direction study against the saved numerical integration."""
import json
import math
from pathlib import Path

from .model import HERE, reproduce


def verify(actual, saved, path=""):
    if isinstance(saved, dict):
        if actual.keys() != saved.keys():
            raise ValueError(f"{path} keys differ")
        for key in saved:
            verify(actual[key], saved[key], f"{path}/{key}")
    elif isinstance(saved, list):
        for i, (a, s) in enumerate(zip(actual, saved, strict=True)):
            verify(a, s, f"{path}/{i}")
    elif isinstance(saved, float):
        # The archive integrated over directions. The replay uses the exact cosine.
        tolerance = 1e-6 if path.endswith("_cost") else 1e-8
        if not math.isclose(actual, saved, rel_tol=0., abs_tol=tolerance):
            raise ValueError(f"{path} gave {actual}, expected {saved}")
    elif actual != saved:
        raise ValueError(f"{path} gave {actual}, expected {saved}")


def archive_view(result):
    """Compare the archived block scatter in its original columns."""
    old = dict(result)
    se = old.pop("block_se")
    old["event"] = {k: [v[0], se[k]] for k, v in result["event"].items()}
    old["local_chsh"] = [result["local_chsh"][0], se["local_chsh"]]
    return old


def main():
    actual = reproduce()
    verify(archive_view(actual), json.loads((HERE / "results.json").read_text()))
    out = Path("build/particle-love/replay.json")
    out.parent.mkdir(exist_ok=True, parents=True)
    out.write_text(json.dumps(actual, indent=2, allow_nan=False) + "\n")
    print("Means and independent-pair standard errors")
    for key in ("first", "independent", "send_a", "send_b", "order_delta",
                "index_changed", "record_changed"):
        value, error = actual["event"][key]
        print(f"{key}  {value:.8f} ± {error:.8f}")
    for key, fit in actual["fits"].items():
        print(key, fit["q"], fit["range_at_cut"], f'{fit["best_cost"]:.3f}')
    print("Be–Be plus lower and upper requirements", actual["contrast"]["plus"])
    print("Reproduced", actual["trials"], "pairs and six fits in", out)


if __name__ == "__main__":
    main()
