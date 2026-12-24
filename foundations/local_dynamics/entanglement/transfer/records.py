"""Archived data tables, stripped only of instrument path comments and trailing spaces."""
from pathlib import Path
import csv
from rip_queue.data import sha

DATA = Path(__file__).with_name("data")


def inputs():
    return {f.name: sha(f) for f in sorted(DATA.glob("*.csv"))}


def table(name):
    with (DATA / (name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def residual(prediction, observed):
    y, u = observed
    return dict(observed=y, width=u, predicted=prediction, delta=prediction-y,
                widths=(prediction-y)/u, inside=bool(abs(prediction-y) <= 2*u))
