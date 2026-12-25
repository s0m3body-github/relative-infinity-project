"""Recreate the raw input CSV files from the two Poppler 24.02 SVG pages.

No fitted path is evaluated. Fail on layout changes rather than searching
for points near a reference curve. See hoi-protocol.md for the tick scales.
"""
from pathlib import Path
import re
import sys


def power(svg):
    rows = ["x_pt,y_pt"]
    for path in svg.splitlines()[9062:9103]:
        if "rgb(93.022156%, 11.964417%, 13.954163%)" not in path:
            raise ValueError("unexpected marker colour or page revision")
        m = re.search(r'M [0-9.]+ ([0-9.]+) C (?:[0-9.]+ ){4}([0-9.]+) ',path)
        if m is None:
            raise ValueError("not a circular marker")
        rows.append(f"{m[2]},{m[1]}")
    if len(rows)!=42:
        raise ValueError("missing power markers")
    return "\n".join(rows)+"\n"


def spectra(svg):
    lines = svg.splitlines()
    rows = ["channel,dbm,x,y"]
    for channel, starts in (("magnitude",[766,771,774,779,782]),("phase",[690,694,699,702,706])):
        for dbm,start in zip((-141,-129,-123,-117,-110),starts,strict=True):
            initial = len(rows)
            for path in lines[start-1:start+2]:
                if 'stroke-width="5"' not in path:
                    raise ValueError("missing cross markers")
                strokes = re.findall(r'M ([0-9.]+) ([0-9.]+) L ([0-9.]+) ([0-9.]+)',path)
                for vertical,horizontal in zip(strokes[::2],strokes[1::2],strict=True):
                    x,_,x2,_ = vertical
                    _,y,_,y2 = horizontal
                    if x!=x2 or y!=y2:
                        raise ValueError("unexpected cross orientation")
                    rows.append(f"{channel},{dbm},{x},{y}")
            if len(rows)-initial!=201:
                raise ValueError("incomplete spectrum")
    return "\n".join(rows)+"\n"


if __name__=="__main__":
    first,second = map(Path,sys.argv[1:])
    for name,result in (("hoi-fig1c",power(first.read_text())),("hoi-fig2",spectra(second.read_text()))):
        if result!=Path(__file__).with_name(name+".csv").read_text():
            raise ValueError("changed marker coordinates for "+name)
        print(name,"matches")
