"""Second cover by bilinear vertex bounds using the original rational coefficients."""
from collections import Counter
import json
from itertools import product
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import certificate as k


def check(matrix,corners):
    # q(u) is a convex combination of u_i^T M u_j. Check both endpoints
    # directly, using a distinct common denominator for the whole traversal.
    positive = negative = True
    for v in corners:
        x,y,z,t = (a*v[0]+b*v[1]+c*v[2]+d*v[3] for a,b,c,d in matrix)
        for w in corners:
            n = x*w[0]+y*w[1]+z*w[2]+t*w[3]
            positive &= n>0
            negative &= n<0
            if not (positive or negative):
                return 0
    return int(positive)-int(negative)


def verify():
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_survey",__package__+".test_certificate"])
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    data = json.loads((k.HERE/"cover_results.json").read_bytes())
    changed = [key for key,v in data["sources"].items() if v!=k.SOURCES.get(key)]
    flags = [] if tests.wasSuccessful() and changed==["test_certificate.py"] else ["verification"]
    if data["unresolved"] or data["flags"]!=["verification"]:
        flags.append("original")
    forms = []
    for key,(n,M) in data["coefficients"].items():
        if [n,M]!=json.loads(json.dumps({str(a):v for a,v in k.RAW.items()}))[key]:
            flags.append(key)
        forms.append((key,M))
    depth = 14
    scale = 40*2**depth
    stack = [(0,[(scale//40,5*scale//8),(-scale//8,scale//8),(-5*scale//4,5*scale//4)])]
    cuts,visited,total,furthest = Counter(),0,0,0
    while stack:
        d,limits = stack.pop()
        visited += 1
        furthest = max(d,furthest)
        vertices = [(scale,*corner) for corner in product(*limits)]
        for key,M in forms:
            s = check(M,vertices)
            if s==-1 or (key=="angle" and s==1):
                cuts[key] += 1
                total += 8**(depth-d)
                break
        else:
            if d==depth or visited>200000:
                flags.append("undecided")
                break
            halves = [[(lo,(lo+hi)//2),((lo+hi)//2,hi)] for lo,hi in limits]
            stack.extend((d+1,part) for part in product(*halves))
    if total!=8**depth:
        flags.append("incomplete")
    return dict(sources={z:sha(k.HERE/z) for z in ("audit.py","cover_results.json","test_certificate.py")},
                tests=tests.testsRun,changed=changed,flags=flags,depth=furthest,visited=visited,
                cuts=dict(cuts),covered=total,whole=8**depth)


if __name__=="__main__":
    z = verify()
    evidence("summary",z)
    verdict("gap" if z["flags"] else "diagnostic")
