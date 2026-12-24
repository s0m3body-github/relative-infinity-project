"""Read the numerical graphics records, never evaluate figure callbacks."""
from pathlib import Path
import numpy as np
from scipy.io import loadmat

DATA = Path(__file__).with_name("data")


def objects(x):
    if isinstance(x, dict):
        if "type" in x and "properties" in x:
            yield x["type"], x["properties"]
        yield from objects(x.get("children"))
    if isinstance(x, (list, tuple, np.ndarray)):
        for y in x:
            yield from objects(y)


def read(path):
    art = loadmat(path, simplify_cells=True)
    return list(objects(next(v for k, v in art.items() if k.startswith("hgS_"))))


def main():
    from rip_queue.science import evidence, verdict
    rows = {}
    for f in sorted(DATA.glob("*.fig")):
        row = []
        for typ, p in read(f):
            if isinstance(p, dict) and any(k in p for k in ["XData","String","YData","CData"]):
                row.append([str(typ), {k: [list(np.shape(v)),str(np.asarray(v).ravel()[:4])[:100]]
                                       for k,v in p.items() if k.endswith("Data") or k in
                                       ("DisplayName","String","Color","Marker","LData","UData",
                                        "YNegativeDelta","YPositiveDelta")}])
        rows[f.name] = row
    evidence("graphics", rows)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
