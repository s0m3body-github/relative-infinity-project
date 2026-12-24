"""Read the four published theory ribbons from the vector PDF of Overstreet et al.

Usage: python3 -m foundations.five_dimensional_model.clock_and_fall.ring.digitize paper.pdf
Requires pdftocairo. Output is CSV on stdout. Coordinates are page points.
"""

import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from .phase import readings

# Zero ticks, size of one unit in page points, and the band colour on each axis.
AXES = {
    'wide': (346.5697, 420.6310, 271.290, '98.431396%', (405, 502)),
    'upper': (346.6777, 544.7841, 1659.70/13, '80.784607%', (495, 610)),
    'lower': (346.6777, 544.7841, 1659.70/13, '69.804382%', (545, 611)),
    'beyond': (346.6777, 642.4515, 271.294, '83.921814%, 83.921814%', (610, 715)),
}
X_SCALE = 390.1815


def segments(d):
    words = iter(d.split())
    start = end = None
    for command in words:
        if command in ('M', 'L'):
            point = (float(next(words)), float(next(words)))
            if command == 'M':
                start = point
            else:
                yield end, point
            end = point
        elif command == 'C':
            q, r, s = [(float(next(words)), float(next(words))) for _ in range(3)]
            p = end
            for i in range(1, 33):
                t = i/32
                point = tuple((1-t)**3*a+3*(1-t)**2*t*b+3*(1-t)*t*t*c+t**3*d
                              for a,b,c,d in zip(p,q,r,s))
                yield end, point
                end = point
        elif command.upper() == 'Z':
            yield end, start
            end = start
        else:
            raise ValueError(f'Unrecognized path operator {command}')


def envelope(edges, x, limits):
    ys = [y1+(x-x1)*(y2-y1)/(x2-x1) for (x1,y1),(x2,y2) in edges
          if min(x1,x2) <= x < max(x1,x2) and limits[0] <= y1 <= limits[1]
          and limits[0] <= y2 <= limits[1]]
    if len(ys) < 2:
        raise ValueError(f'Could not recover both sides of the ribbon at {x}')
    return min(ys), max(ys)


def extract(pdf):
    with TemporaryDirectory() as work:
        svg = Path(work)/'figure.svg'
        subprocess.run(['pdftocairo', '-f', '2', '-l', '2', '-svg', pdf, str(svg)], check=True)
        paths = ElementTree.parse(svg).findall('.//{*}path')
    bands = {}
    for name,(x0,y0,scale,colour,limits) in AXES.items():
        edges = [edge for p in paths if p.get('fill','').startswith('rgb('+colour)
                 and not p.get('transform') for edge in segments(p.get('d'))]
        for height in sorted({r.height for r in readings()}):
            x = x0+X_SCALE*height
            # Reconstruct each edge across the marker with a cubic interpolant
            # through four unmasked slices. Symmetry cancels odd powers at x.
            inner, outer = 1.65, 2.25
            averages = []
            for gap in (inner, outer):
                lhs, rhs = [envelope(edges, x+offset, limits) for offset in (-gap, gap)]
                averages.append([(a+b)/2 for a,b in zip(lhs,rhs)])
            edges_at_x = [(outer**2*a-inner**2*b)/(outer**2-inner**2)
                          for a,b in zip(*averages)]
            band = [(y0-y)/scale for y in edges_at_x]
            bands.setdefault(height, {})[name] = sorted(band)
    return bands


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['height_m', *(c+'_'+k for c in AXES for k in ('low','high'))])
    for height, bands in extract(sys.argv[1]).items():
        writer.writerow([height, *(f'{v:.7f}' for name in AXES for v in bands[name])])
