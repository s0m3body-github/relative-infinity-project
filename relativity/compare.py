"""Score derived PSR J1757−1854 estimates. This does not fit arrival times."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIMIT = 19.67513757268249
READINGS = {
    "earlier": (3587.2, 1.5),
    "fixed": (3586.0, 0.9),
    "free": (3593.1, 3.3),
    "theta": (5.0, 2.3),
}


def compare():
    clocks = json.loads((HERE / "clock-fits.json").read_text())
    visits = json.loads((HERE / "visit-scores.json").read_text())
    for name in ("alternate", "gr"):
        rows = clocks[name]
        estimates = dict(rows["rows"]["nominal"], earlier=rows["earlier"])
        print(name)
        for key, (centre, sigma) in READINGS.items():
            value = estimates[key]
            residual = (value-centre)/sigma
            print(f"  {key:10s} {value:9.3f}  {residual:+.3f} quoted errors")
            if abs(residual) > 2:
                raise ValueError("the original clock comparison changed")
        scores = visits[name]
        for trend in ("constant","linear","quadratic"):
            print(f"  {trend:10s} {scores[trend]:9.3f}  "
                  f"{'pass' if scores[trend] <= LIMIT else 'gap'}")
        if not scores["quadratic"] < LIMIT < scores["linear"] < scores["constant"]:
            raise ValueError("check the adverse trend comparison")


if __name__ == "__main__":
    compare()
