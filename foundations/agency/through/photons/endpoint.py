"""Distinguish a perfect sample contrast from a rounded input ceiling."""
from .single import switched
from .gate import aperture


def outside(delta,limit):
    # Positive common empty outcome even when the float rounds to one.
    return abs(delta)==1. or abs(delta)>limit


def scan(exposures):
    values = []
    for low,high,delta in exposures:
        ceiling = switched(high,low)
        values.append([1,int(abs(delta)==1.),int(outside(delta,ceiling))])
    return [sum(col) for col in zip(*values)] if values else [0]*3


def spikes(items):
    result = []
    for j in (0,1):
        active = []
        for obj in items:
            levels = obj["reports"][j]["levels"]
            for hi in levels[1:]:
                lo = levels[0]
                for k in (2,3):
                    change = (hi[k]*lo[1]-lo[k]*hi[1])/(hi[1]*lo[1])
                    active.append((lo[0],hi[0],change))
        for c in aperture()[:2]:
            result.append(scan((c*a,c*b,d) for a,b,d in active))
    return result
