"""Tan et al., arXiv:1612.01618, Fig. 3 and supplemental Tables I to III."""
import csv
import math
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from scipy.stats import binom
from scipy.optimize import brentq

DATA = Path(__file__).parent / "data"


def tables():
    output = {}
    for key in ("three","six","eight"):
        with (DATA / (key+".csv")).open(newline="") as stream:
            rows = csv.reader(stream)
            next(rows)
            output[key] = [[float(v) if "." in v else int(v) for v in row] for row in rows]
    return output


def graph():
    # Axis labels from the published page, tick coordinates from the same
    # vector drawing as the error bars. The red confidence bound is separate.
    strokes = {"rgb(0%, 0%, 0%)":"plus", "rgb(0%, 0%, 100%)":"minus",
               "rgb(100%, 50.196838%, 0%)":"mixed"}
    ticks, bars, dots = [], [], []
    for line in (DATA/"tan-paths.txt").read_text().splitlines():
        p = ET.fromstring(line)
        if p.get("stroke") not in strokes:
            continue
        coords = p.get("d").split()
        if len(coords)!=6 or coords[3]!="L":
            continue
        m = list(map(float,p.get("transform")[7:-1].split(",")))
        x,y = m[-2:]
        a,b = [float(coords[j]) for j in (4,5)]
        kind = strokes[p.get("stroke")]
        if abs(x-81.16607)<.01 and abs(a-4)<.02:
            ticks.append(y)
        elif p.get("stroke-width")=="1.152" and abs(a)<.02 and b < -1:
            bars.append((kind,x,y,y+m[3]*b))
        elif p.get("stroke-width")=="7.779":
            dots.append((kind,x,y))
    if len(ticks)!=7:
        raise ValueError(f"Tick count {len(ticks)}")
    scale,offset = np.polyfit(sorted(ticks,reverse=True),np.arange(1,8)/10,1)
    groups = {k:{} for k in strokes.values()}
    for series,x,top,bottom in sorted(bars):
        n = round(2+(x-108.254136)/13.544)
        if abs(x-108.254136-13.544*(n-2))>.01 or n in groups[series]:
            raise ValueError(f"Invalid x coordinate {x}")
        mid = (top+bottom)/2
        if series!="mixed" and not any(k==series and abs(u-x)<.01 and abs(v-mid)<.01
                                       for k,u,v in dots):
            raise ValueError(f"Marker absent for {series} N={n}")
        groups[series][n] = [float(offset+scale*mid),float(-scale*(bottom-top)/2)]
    return groups


def grouped_counts(data, column):
    # Three scenarios per discrepant row. Keep its cells as printed, or
    # enforce the printed total by the fewest outcome insertions/deletions.
    stats = []
    for j,row in enumerate(data):
        n,bb,bd,db,dd = row[column:column+5]
        cells = bb+bd+db+dd
        win = bb+dd if j==11 else bd+db
        delta = n-cells
        stats.append(dict(pair=row[:2],printed=n,cells=cells,delta=delta,wins=win,
                          low=max(0,win+min(delta,0)),high=min(n,win+max(delta,0))))
    def aggregate(nn,kk):
        n = sum(r[nn] for r in stats)
        k = sum(r[kk] for r in stats)
        def tail(fraction):
            return float(binom.sf(k-1,n,1-fraction/12))
        return dict(n=n,wins=k,losses=n-k,I=sum(1-r[kk]/r[nn] for r in stats),
                    local_tail=tail(1) if column==2 else None,
                    upper95=(1. if tail(1)>=.05 else brentq(lambda f:tail(f)-.05,0,1))
                    if column==2 else None)
    return dict(rows=stats, printed_cells=aggregate("cells","wins"),
                printed_total_low_wins=aggregate("printed","low"),
                printed_total_high_wins=aggregate("printed","high"))


def audit():
    t = tables()
    g = graph()
    c8 = [r[2] for r in t["eight"]]
    e8 = [math.sqrt(v*(1-v)/1999) for v in c8]
    a3 = [r[3]+r[4] for r in t["three"]]
    return dict(graph=g,
                I3_from_BD_DB=sum(a3[:-1])+1-a3[-1],
                freq3_sums=[sum(r[2:]) for r in t["three"]],
                I8=sum(c8[:-1])+1-c8[-1],error8=e8,
                sigma8=math.sqrt(sum(v*v for v in e8)),
                fiftieth=grouped_counts(t["six"],2),all=grouped_counts(t["six"],7))


if __name__=="__main__":
    from rip_queue.science import verdict, evidence
    evidence("source",audit())
    verdict("diagnostic")
