"""Check the supplied phase witnesses with the Python standard library only."""
import json
from fractions import Fraction as F
from pathlib import Path
from math import hypot


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify():
    data = json.loads(Path(__file__).with_name("circle-margin.json").read_text())
    m = data["M"]
    delta = F(data["delta"])
    require(m==256 and delta==F(1,20), "unexpected protocol")
    coeff = [[F(value) for value in row] for row in data["coefficients"]]
    require(len(coeff)==4, "expected four readings")
    table = []
    for q in range(4):
        for j in range(m):
            x = F(m*m-j*j,m*m+j*j)
            y = F(2*m*j,m*m+j*j)
            for _ in range(q):
                x,y = -y,x
            table.append([c+a*x+b*y for c,a,b in coeff])
    results = {}
    for n,time in enumerate(("200","400","600","800"),1):
        block = data["bounds"][time]
        row = block["sequence"]
        k = block["single"]
        _,a,b = coeff[n-1]
        require((k-1)**2 < a*a+b*b <= k*k, "invalid scalar count")
        pack,cover = row["packing"],row["partition"]
        require(all(0<=i<4*m for i in pack), "phase outside grid")
        require(sorted(i for group in cover for i in group)==list(range(4*m)), "incomplete partition")
        for p,i in enumerate(pack):
            for j in pack[:p]:
                require(any(abs(table[i][h]-table[j][h])>2*(1+delta) for h in range(n)),
                        "a pair of phase labels was not separated")
        # Each quadrant has angular coordinate 2 atan(j/m) plus a constant.
        # Its derivative in j/m is at most 2. A nearest grid point is at most
        # 1/m radians away, including the wrap to the next quadrant.
        bound = 0
        for group in cover:
            for h in range(n):
                vals = [table[i][h] for i in group]
                _,a,b = coeff[h]
                bound = max(bound,(max(vals)-min(vals))/2+(abs(a)+abs(b))/m+delta)
        require(bound<=1, "an interval of phases exceeds tolerance")
        lower,upper = len(pack),len(cover)
        require((lower-1).bit_length()==(upper-1).bit_length(), "unresolved bit count")
        results[time] = dict(single_classes=k,minimum_labels_at_least=lower,
            sufficient_labels=upper,bits=(upper-1).bit_length(),worst_bound=float(bound))
    _,a,b = coeff[0]
    x,y = -float(b)/hypot(a,b),float(a)/hypot(a,b)
    # This last illustration uses floating point. The bounds above use fractions.
    example = [[float(c)+s*(float(a)*x+float(b)*y) for c,a,b in coeff] for s in (1,-1)]
    require(abs(example[0][1]-example[1][1])>2.1, "check the two-phase illustration")
    return dict(results=results,opposite_directions=[[x,y],[-x,-y]],predictions=example)


if __name__=="__main__":
    print(json.dumps(verify(),indent=2))
