"""Check that at lag 1 opposite pairs fit but sharing does not save labels.

Uses the stored speed table. Run speed.py to regenerate it. Standard library.
The optional search for trial distances is separate from the rational checks.
"""
from fractions import Fraction as Q
import json
from pathlib import Path
import speed
import band
from edges import up, down, exp_lower, trig

HERE = Path(__file__).parent
need = speed.v.require
ETA = Q(1,50)
SCALE = 10**9


def compatible():
    # r=1+x, R=|1-13x/11|. Bound the mean value theorem on each cell.
    c,k,K = Q(".127"),Q(".235"),Q(".253")
    a,b = Q(".238"),Q(".251")
    need(trig(a,1,3)>k and b*Q("1.004")<K and
         trig(b/2,1,4)/trig(b/2,0,3)<c,"optical bounds")
    P = Q(5,3)*c*K
    ratio = Q(13,11)
    tail = up(Q(10,3)*c/exp_lower(2*k*21))
    largest,index = tail,-1
    for i in range(32*64):
        l,r = Q(i,64),Q(i+1,64)
        low = min(1+l,max(Q(0),ratio*l-1))
        high = max(1+r,ratio*r-1)
        arg = k*max(0,12-high,low-12)
        width = max(abs(2-(ratio-1)*x) for x in (l,r))
        bottom = 1+arg**2/2+arg**4/24+arg**6/720
        bound = up(P*width/bottom**2)
        if bound>largest:
            largest,index = bound,i
    need(largest<ETA,("cross pair",index,str(largest)))
    return dict(bound=ceil(largest),cell=index,tail=ceil(tail))


def ceil(x):
    return -((-x*SCALE)//1)


def parameters(panel):
    row = speed.disc(panel)
    need(row["margin"]>0 and row["height"]>0,"root certificate")
    (lo,h0),(hi,h1) = band.point(row,-1),band.point(row,1)
    need(Q(".238")<lo<hi<Q(".251") and 0<h0<h1<Q(".085"),"optical box")
    return (lo,hi,h0,h1,*band.optical(row,False),*band.optical(row,True))


def drop(r,p,c,k,C,K):
    # Lower integral of f' on the near edge minus an upper loss at the far edge.
    need(4<=r<p<=20 and (p<=12 or r>=12),"edge ordering")
    a,b = sorted((abs(r-12),abs(p-12)))
    small = up(speed.v.exp(2*K*a))
    large = exp_lower(2*K*b)
    diff = down((large-1)/(large+1)-(small-1)/(small+1))
    gain = down(c*k*diff/(K*(1+C*C)))
    loss = up(4*C*K*(p-r)/exp_lower(2*k*(12+r)))
    return down(Q(5,3)*(gain-loss))


def verify(panel,witness):
    need((panel["i"],panel["n"])==(witness["i"],witness["n"]),"identity")
    _,_,_,_,c,k,C,K = parameters(panel)
    r,p,R,B = [Q(t,10000) for t in witness["distances"]]
    near,far = drop(r,p,c,k,C,K),drop(R,B,c,k,C,K)
    need(near>ETA and far>ETA,"two drops")
    low,high = (r+1)/(p-1),(B+1)/(R-1)
    need(1<low<Q(13,11)<high,"known pair outside bracket")
    t = high/low
    width = up((t-1/t)/2)
    M = up(Q(5,3)*C*K*(13+speed.v.root(169+1/k**2)[1])/2)
    cost = down(ETA/M)
    return dict(**witness,drop_lo=min(near,far)*SCALE//1,
                width_hi=ceil(width),short_lo=cost*SCALE//1,
                slack_lo=(cost-width)*SCALE//1)


def collect(panels,records):
    need(speed.audit(panels)["verified"],"speed panel")
    checked = [verify(p,dict(i=r["i"],n=r["n"],distances=r["distances"]))
               for p,r in zip(panels,records,strict=True)]
    need(checked==records,"cell bounds")
    def limits(rows):
        return {key:(max if key.endswith("_hi") else min)(r[key] for r in rows)
                for key in ("drop_lo","width_hi","short_lo","slack_lo")}
    return dict(scale=SCALE,compatible=compatible(),coarse=limits(checked[::2]),
                fine=limits(checked[1::2]),passed=all(r["slack_lo"]>0 for r in checked[1::2]))


if __name__=="__main__":
    panels = json.loads((HERE/"data/speed.json").read_text())
    rows = json.loads((HERE/"data/one-unit.json").read_text())["cells"]
    result = collect(panels,rows)
    print(json.dumps(result,indent=2))
    need(result["passed"],"insufficient width separation")
