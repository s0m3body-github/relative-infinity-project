"""Check strict inequalities by rational principal minors and signed moments."""
from fractions import Fraction as F
from itertools import product,combinations
from math import hypot
import json
from . import carrier as c

FIRST = json.loads(c.d.D.joinpath("pair.json").read_bytes())["results"]


def det(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**i*x*det([row[:i]+row[i+1:] for row in a[1:]])
               for i,x in enumerate(a[0]))


def pair(k):
    # All phases in this catalogue are real. Build rho entry by entry
    # directly from the original orbit volumes before any detector.
    rho = [[F(0)]*4 for _ in range(4)]
    for code,weight in FIRST["pair"+str(k)]["hist"].items():
        a,b,z = map(int,code)
        assert not a%2 and not b%2
        amp = (1,(-1)**(b//2),(-1)**(a//2),(-1)**(a//2+b//2+z))
        for i,j in product(range(4),repeat=2):
            rho[i][j] += F(weight)*amp[i]*amp[j]/4
    pt = [[rho[i&2|j&1][j&2|i&1] for j in range(4)] for i in range(4)]
    minors = [det([[pt[i][j] for j in group] for i in group])
              for n in range(1,5) for group in combinations(range(4),n)]
    negative = min(minors)<0
    data = []
    for a,b in ((2,1),(1,2)):
        u = sum(rho[j][j^b]*(-1 if j&a else 1) for j in range(4))
        v = sum(rho[j][j^a]*(-1 if j&b else 1) for j in range(4))
        m = sum(rho[j][j^b]-rho[j][j]*(-1 if j&a else 1) for j in range(4))
        gap = v*v+m*m-(1-u)**2
        data.append([u,v,m,gap])
    # Z quarter turns on both carriers send every single X here to ±Y.
    # All mixed ZX, XZ and single X moments then vanish by reality.
    assert sum(rho[i][i] for i in range(4))==1 and all(rho[i][i]==F(1,4) for i in range(4))
    phase = c.np.diag([1,1j,1j,-1])
    rotated = phase@c.np.array(rho,float)@phase.conj().T
    read = c.d.measure(rotated)
    turned = max(c.score(read,j,1)["W"] for j in (False,True))
    signal = any(r[-1]>0 for r in data)
    return dict(flags=[] if turned<1e-10 and signal==negative else ["classification"],
                negative=negative,least=str(min(minors)),signal=signal,
                moments=[[str(t) for t in r] for r in data],rotated_signal=turned>1.,
                scores=[float(u)+hypot(v,m) for u,v,m,gap in data])
