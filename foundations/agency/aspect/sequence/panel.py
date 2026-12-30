"""Read the plotted X/O marks, independently of the manual path list."""
from collections import Counter
import json
from pathlib import Path
import sys


def extract(path):
    import gzip
    with gzip.open(path, "rb") as f:
        if (f.readline(), f.readline(), f.readline()) != (b"P6\n", b"1033 1506\n", b"255\n"):
            raise ValueError("use Netpbm with the large PNG or original TIFF from PLOS")
        rgb = f.read()
    if len(rgb) != 1033*1506*3:
        raise ValueError("unexpected pixel count")
    # Pixel coordinates for Fig. 2A only. Classify local red marks. Require grey for a miss.
    checks = []
    for threshold in (60, 120, 180):
        for size in (5, 7):
            counts, red_hits, red_misses, grey_misses = Counter(), [], [], []
            for i in range(32):
                y = round(210+i*(798-210)/31)
                row = ""
                for x in (430, 648, 782, 912, 1000):
                    offsets = (3*(j*1033+k) for j in range(y-size, y+size+1)
                               for k in range(x-size, x+size+1))
                    pixels = [rgb[k:k+3] for k in offsets]
                    red = sum(r-max(g, b) > threshold for r, g, b in pixels)
                    grey = sum(max(rgb)-min(rgb) < 10 and 130 < rgb[0] < 235 for rgb in pixels)
                    if red >= 15:
                        row += "1"
                        red_hits.append(red)
                    elif grey >= 5:
                        row += "0"
                        red_misses.append(red)
                        grey_misses.append(grey)
                    else:
                        raise ValueError("unreadable cell")
                counts[row] += 1
            checks.append(dict(radius=size, threshold=threshold, paths=dict(counts),
                               min_red=min(red_hits), max_false_red=max(red_misses),
                               min_grey=min(grey_misses)))
    return checks


if __name__ == "__main__":
    print(json.dumps(extract(Path(sys.argv[1])), indent=2))
