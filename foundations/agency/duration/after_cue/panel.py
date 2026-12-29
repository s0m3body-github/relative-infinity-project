"""Read the two scales and connecting lines in panel 4a of Shen et al. v2."""
from itertools import product
from pathlib import Path
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).parent
FILES = ("fig4-000.ppm", "fig4-001.ppm")
# X coordinates of the centers of the two item positions, in original raster pixels.
PANELS = {"short-early": (187, 292), "short-late": (435, 540),
          "long-early": (858, 963), "long-late": (1106, 1211)}
RECTANGLES = {"short-early": ((392, 461), (402, 476)), "short-late": ((382, 460), (405, 478)),
              "long-early": ((260, 339), (237, 333)), "long-late": ((258, 350), (286, 385))}
LABELS = {"short": (1.8, 1.5, 1.2, .9), "long": (1.1, 1., .9, .8, .7, .6)}
TARGET = {"short": 1.04, "long": 2.08}
COLORS = {"wide": (205, 25), "central": (215, 36), "tight": (225, 46)}
FITS = [f"{c}-{b}" for c, b in product(COLORS, (16, 22, 28))]


def read(root):
    if root.is_dir():
        blobs = [(root / f).read_bytes() for f in FILES]
    else:
        with ZipFile(root) as z:
            blobs = [z.read(f) for f in FILES]
    planes = []
    for blob in blobs:
        if not blob.startswith(b"P6\n1379 1493\n255\n"):
            raise ValueError("Expected the two native PPM planes from page 23")
        planes.append(np.frombuffer(blob, np.uint8, offset=len(b"P6\n1379 1493\n255\n"))
                      .reshape(1493, 1379, 3)[:600].astype(float))
    rgb, alpha = planes
    return (rgb*alpha + 255*(255-alpha))/255


def runs(rows):
    if not len(rows):
        return []
    return [float(r.mean()) for r in np.split(rows, np.flatnonzero(np.diff(rows) > 1)+1)]


def axes(rgb):
    black = rgb.max(axis=2) < 140
    results = {}
    for key, x in (("short", 125), ("long", 794)):
        ticks = {}
        for j in range(x-11, x+2):
            rows = runs(np.flatnonzero(black[155:570, j])+155)
            if len(rows) == len(LABELS[key]) and rows[-1]-rows[0] > 300:
                ticks[str(j)] = rows
        if not ticks:
            raise ValueError(("Missing ticks", key))
        marks = np.median(list(ticks.values()), axis=0).tolist()
        targets = LABELS[key]
        residuals = [ratio(y, marks[0], marks[-1], targets)-label
                     for y, label in zip(marks, targets)]
        # Reference dashes in the center of the two subpanels.
        dash = runs(np.flatnonzero(black[190:530, x+12:x+215].sum(axis=1) > 55)+190)
        results[key] = dict(tick_columns=ticks, ticks=marks, residuals=residuals, dashes=dash,
                            dashed_values=[ratio(y, marks[0], marks[-1], targets) for y in dash])
    return results


def ink(rgb, series, cutoff):
    red, green, blue = np.moveaxis(rgb, -1, 0)
    split, threshold = cutoff
    chroma = (red - np.maximum(green, blue) > threshold) & (abs(green-blue) < 32)
    return chroma & ((red >= split) if series == "single" else (red < split))


def line(rgb, ends, series, margin, cutoff):
    x0, x1 = ends
    start, stop = x0+margin, x1-margin+1
    mask = ink(rgb[218:500, start:stop], series, cutoff)
    points = [(x+start, np.median(np.flatnonzero(col))+218)
              for x, col in enumerate(mask.T) if col.any()]
    if len(points) < 2:
        return dict(columns=len(points), accepted=False)
    x, y = np.array(points).T
    # Median pair slope, followed by median intercept. A crossing can obscure some columns.
    i, j = np.triu_indices(len(x), k=1)
    slope = np.median((y[j]-y[i])/(x[j]-x[i]))
    intercept = np.median(y-slope*x)
    residual = float(np.median(abs(y-intercept-slope*x)))
    return dict(columns=len(x), coverage=len(x)/(stop-start), median_residual=residual,
                accepted=len(x) >= .5*(stop-start) and residual <= 3,
                ends=[float(slope*k+intercept) for k in ends])


def ratio(y, top, bottom, labels):
    return labels[0]+(labels[-1]-labels[0])*(y-top)/(bottom-top)


def differences(means):
    short, long = means
    return [long[j]-short[j] for j in (0, 1)]


def evaluate(root, part):
    rgb = read(root)
    if part == "axes":
        return dict(flags=[], axes=axes(rgb))
    color, margin = part.split("-")
    fits = {series: {k: line(rgb, ends, series, int(margin), COLORS[color])
                     for k, ends in PANELS.items()} for series in ("single", "sequence")}
    return dict(flags=[], fits=fits)


def rectangle(axes, cue, factor):
    bounds = []
    for kind in ("short", "long"):
        ticks = axes[kind]["ticks"]
        top, bottom = ticks[0], ticks[-1]
        intervals = []
        for lo, hi in RECTANGLES[kind+"-"+cue]:
            values = [TARGET[kind]*ratio((lo+hi)/2+r*factor*(hi-lo)/2,
                                         top+3*factor*t, bottom+3*factor*b, LABELS[kind])
                      for r, t, b in product((-1, 1), repeat=3)]
            intervals.append([min(values), max(values)])
        bounds.append(intervals)
    gap = [[bounds[1][k][0]-bounds[0][k][1], bounds[1][k][1]-bounds[0][k][0]] for k in (0, 1)]
    return dict(seconds=bounds, contrast=gap)


def combine(rows):
    cal = rows["axes"]["axes"]
    windows = {cue: {str(i): rectangle(cal, cue, i) for i in (1, 2)}
               for cue in ("early", "late")}
    result = {}
    for series, cue in product(("single", "sequence"), ("early", "late")):
        reads, skipped = {}, []
        for fit in FITS:
            lines = rows[fit]["fits"][series]
            means = []
            for kind in ("short", "long"):
                key = kind+"-"+cue
                if not lines[key]["accepted"]:
                    skipped.append([fit, key])
                    continue
                ticks = cal[kind]["ticks"]
                means.append([TARGET[kind]*ratio(y, ticks[0], ticks[-1], LABELS[kind])
                              for y in lines[key]["ends"]])
            if len(means) == 2:
                reads[fit] = dict(seconds=means, contrast=differences(means))
        if not reads:
            raise ValueError(("No complete reading", series, cue))
        spread = np.array([z["contrast"] for z in reads.values()])
        result[series+"-"+cue] = dict(reads=reads, skipped=skipped,
                                      range=np.stack((spread.min(0), spread.max(0)), axis=1).tolist())
    raw = result["single-late"]
    passed = all(lo > 0 for lo, hi in windows["late"]["1"]["contrast"] + raw["range"])
    return dict(axes=cal, windows=windows, fits=result, positive=passed)


if __name__ == "__main__":
    import json
    import sys
    root = Path(sys.argv[1])
    print(json.dumps(combine({p: evaluate(root, p) for p in ["axes", *FITS]}),
                     indent=2, allow_nan=False))
