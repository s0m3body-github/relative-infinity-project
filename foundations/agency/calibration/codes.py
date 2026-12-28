"""One physical cell is the sole channel between the two calibration trials."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from .policy import REST, mix
from .reset import B, cut, deployment, readings


def edge():
    a = F(49,256)
    t = cut(18)
    u = t/(1-t)-1
    return a*(1-u)/(u+2*a*(1-u))


@lru_cache(None)
def branch(h,group,sense):
    x,y,z = group
    accuracy = live = F(0)
    for _,(a,b,c) in readings("full",sense):
        static,reset = x*a+y*b,2*z*c
        if static+reset:
            p = F(static,static+reset)
            accuracy += max(static,reset)
            live += (static+reset)*mix(deployment(h,p),p)
    return accuracy,live


def enumerate_codes(h,n,slip=F(0)):
    if slip and n!=2:
        raise ValueError("binary corruption")
    results = {}
    letters = [y for y,_ in readings("full")]
    normal = 4*REST**2
    for first in (0,1):
        for code in product(range(n),repeat=len(letters)):
            groups = [[F(0)]*3 for _ in range(n)]
            for cell,(_,row) in zip(code,readings("full",first)):
                for col,v in enumerate(row):
                    groups[cell][col] += v*(1-slip)
                    if slip:
                        groups[1-cell][col] += v*slip
            for second in product((0,1),repeat=n):
                rows = [branch(h,tuple(g),s) for g,s in zip(groups,second)]
                accuracy = sum(a for a,_ in rows)/normal
                live = B**2*sum(v for _,v in rows)/normal
                results[first,code,second] = accuracy,live
    name = max(results,key=results.get)
    act = max(results,key=lambda key:results[key][::-1])
    return dict(letters=letters,programs=len(results),accuracy=results[name],naming_code=name,
                delivery=results[act],acting_code=act,
                joint=results[act][0]==results[name][0],
                win_count=sum(s>B**(h+2) for _,s in results.values()))
