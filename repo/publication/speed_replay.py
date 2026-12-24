"""Reproduce the column recurrence independently with full matrix products."""
import json
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.returns.pattern.compact import contours as m
from synthesis.consolidation.shear.summarize import collect

DATA = Path("repo/publication/drafts/hidden-phase-review/data/speed.json")
SOURCES = [sha(f) for f in (DATA,Path(m.__file__),Path(__file__))]
PARTS = 32


def node(n,a,h):
    if n != m.N:
        m.samples.cache_clear()
        m.N = n
    z = -h*m.S//(2*10**15), a*m.S//(2*10**15)
    p,q = m.exp_small(z), m.exp_small((-z[0],-z[1]))
    c = m.div(m.add(p,q),2)
    s = (p[1]-q[1])//2,(q[0]-p[0])//2
    d = m.mul((-2*s[0],-2*s[1]),c)
    off = c[1],-c[0]
    middle,outer = m.packet(d,off,1),m.packet(d,off,2)
    gap = m.ONE,m.ZERO,m.ZERO,m.scaled_exp((4*d[0],4*d[1]),5)
    u = m.matrix(gap,m.matrix(middle,gap))
    A = m.add(m.mul(m.mul(outer[0],outer[0]),u[0]),m.mul(m.mul(outer[1],outer[2]),u[3]))
    B = m.mul(outer[0],m.add(m.mul(outer[1],u[2]),m.mul(outer[2],u[1])))
    return [list(A),list(B)]


def replay(part):
    count=0
    # In 10^-12 units, nearest lower integers for the first quadrant.
    c = (1000000000000,923879532511,707106781186,382683432365,0)
    for row in json.loads(DATA.read_text())[int(part)::PARTS]:
        a,h = row["centre"]
        for j,value in enumerate(row["values"]):
            x,y = c[j%4],c[4-j%4]
            for _ in range(j//4):
                x,y = -y,x
            if node(row["n"],a+16*x,h+16*y)!=value:
                raise ArithmeticError((row["n"],row["i"],j))
            count+=1
    return dict(parameters=dict(part=part),sources=SOURCES,nodes=count)


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",replay(sys.argv[1]))
        verdict("pass")
    else:
        grid = dict(part=list(map(str,range(PARTS))))
        packets, inputs = collect("recurring-speed-matrix",grid,lambda r:r["sources"]==SOURCES)
        count = sum(r["nodes"] for r in packets.values())
        evidence("summary",dict(sources=SOURCES,inputs=inputs,nodes=count))
        verdict("pass" if count==2112 else "gap")
