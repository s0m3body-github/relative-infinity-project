"""Extract the published S1 time traces (browser raster) or 2023 Fig. 2 (vector PDF).

python3 -m foundations.five_dimensional_model.clock_and_fall.ring.timing.digitize s1 methods-5.png
python3 -m foundations.five_dimensional_model.clock_and_fall.ring.timing.digitize population paper.pdf
"""

import csv
import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree


def time_traces(path):
    from PIL import Image
    im = Image.open(path).convert('RGB')
    if im.size != (937, 1064):
        raise ValueError('Use the published page at the archived raster scale.')
    yield ['cloud','time_s','upper_rad','lower_rad','column_px','upper_row_px','lower_row_px']
    for cloud, origin in [('upper', 223.593), ('lower', 492.250)]:
        for step in range(15, 41):  # .60–1.60 s, .04 s apart
            column = round(origin + 122.55*step*.04)
            groups = []
            for row in range(380,493):
                red,green,blue = im.getpixel((column,row))
                if red-green < 20 or abs(green-blue) >= 8:
                    continue
                if not groups or groups[-1][-1][0] != row-1:
                    groups.append([])
                groups[-1].append((row,red-green))
            if len(groups) != 2:
                continue  # obscured or unresolved traces
            hi,lo = [sum(y*w for y,w in g)/sum(w for _,w in g) for g in reversed(groups)]
            yield [cloud, f'{(column-origin)/122.55:.8f}',f'{(380.155-hi)/155.04:.8f}',
                   f'{(380.155-lo)/155.04:.8f}',column,f'{hi:.5f}',f'{lo:.5f}']


def population_points(path):
    with TemporaryDirectory() as work:
        f = Path(work)/'figure.svg'
        subprocess.run(['pdftocairo','-f','5','-l','5','-svg',path,str(f)],check=True)
        paths = ElementTree.parse(f).findall('.//{*}path')
    red = 'rgb(92.941284%, 13.33313%, 14.117432%)'
    markers = sorted(tuple(map(float,p.get('d').split()[1:3])) for p in paths if p.get('fill')==red)
    bars, = [p for p in paths if p.get('stroke')==red and p.get('d','').count('M')==9]
    lines = re.findall(r'M ([-.\d]+) ([-.\d]+) L ([-.\d]+) ([-.\d]+)',bars.get('d'))
    a, _, _, d, tx, ty = map(float,bars.get('transform')[7:-1].split(','))
    vertical = sorted((tx+a*float(x1), sorted([ty+d*float(y1),ty+d*float(y2)]))
                      for x1,y1,x2,y2 in lines if x1==x2)
    dashed, = [p for p in paths if p.get('stroke-dasharray')=='2.88 2.88']
    y_dashed = float(dashed.get('transform')[7:-1].split(',')[-1])
    # Native figure points from the -0.1 and -0.5 rad ticks in this author PDF.
    scale = (188.909476-107.768441)/.4
    zero = 107.768441 - .1*scale
    yield ['upper_probability','observed_rad','statistical_se_rad','standard_rad','appendix2_rad']
    for p,(x,y),(xb,(lo,hi)),alt in zip((.25,.5,.75), markers, vertical,(-.198,-.374,-.394),strict=True):
        if abs(x-xb)>1.34 or abs(y-(lo+hi)/2)>.02:
            raise ValueError('Error bar and marker do not coincide.')
        yield [p, f'{(zero-y)/scale:.8f}',f'{(hi-lo)/(2*scale):.8f}',f'{(zero-y_dashed)/scale:.8f}',alt]


if __name__ == '__main__':
    source, path = sys.argv[1:]
    extract = {'s1':time_traces, 'population':population_points}[source]
    csv.writer(sys.stdout,lineterminator='\n').writerows(extract(path))
