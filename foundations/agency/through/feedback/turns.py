"""Check a necessary temporal inequality, ignoring reports throughout."""
from functools import lru_cache
from math import fsum
from struct import unpack
import json
from ..pulses.acquire import PATH,LEADS,digest
from ..pulses.sleep import lead,slope


def turn(seq,i,k):
    return seq[i]!=seq[i+k] and seq[i]==seq[i+2*k]


@lru_cache(maxsize=4096)
def bet(hits,n):
    # Alternatives j/40 and null ceiling 1/4. Exact before the final division.
    return sum((3*j)**hits*(40-j)**(n-hits) for j in (11,12,14,16,20,24))/(6*30**n)


def average(values):
    rows = list(values)
    return [fsum(v)/len(rows) for v in zip(*rows,strict=True)]


def windows(seq,k):
    vals = []
    step = 2*k+1
    for start in range(step):
        indices = range(start,len(seq)-2*k,step)
        if indices:
            hits = sum(turn(seq,i,k) for i in indices)
            vals.append((hits/len(indices),bet(hits,len(indices))))
    return average(vals)


def grid(data,scales):
    by_lag = [[] for _ in range(12)]
    for w in (0,1):
        cs = [data[i:i+10000] for i in range(w*10000,80000,20000)]
        for width in (10,20):
            for j in (0,2):
                halves = lead(cs[j],cs[j+1],scales[j],scales[j+1],width)
                for k,acc in enumerate(by_lag,1):
                    acc.extend(windows(seq,k) for seq in halves)
    return [x for group in by_lag for x in average(group)]


def person(keys,root):
    rows = []
    for key,item in keys:
        data = (root/PATH/(key+".bin")).read_bytes()
        if digest(data)!=item["pack"]:
            raise ValueError("pack")
        line,raw = data.split(b"\n",1)
        h = json.loads(line)
        if (tuple(h["labels"])!=LEADS or h["epoch"]!="N2" or h["edf"]!=item["edf"]
                or h["event"]!=item["event"]):
            raise ValueError("window")
        rows.append(grid(unpack("<80000h",raw),list(map(slope,h["scales"]))))
    return dict(flags=[],runs=len(rows),rates=average(rows))
