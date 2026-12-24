"""One signed projection per contour edge across the full allowed cosine interval.

This standalone check reads only contours.json. It checks the recorded node
table, not its generation. Use verify.py separately for the numerical estimates.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

HERE = Path(__file__).parent
SCALE = 10**27


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def box(x0,x1,y0,y1):
    return ([(x,y0) for x in range(x0,x1)]+[(x1,y) for y in range(y0,y1)]+
            [(x,y1) for x in range(x1,x0,-1)]+[(x0,y) for y in range(y1,y0,-1)])


CONTOURS = {
    'axis': ([(0,h) for h in range(2200,-2201,-4)],-982,-831,2),
    'branch': (box(190,300,45,105),-982,-831,1),
    'j13': (box(225,260,55,73),-832,-831,1),
    'j15': (box(230,270,76,92),-981,-980,1),
}


def fmt(n):
    whole,frac = divmod(abs(n),SCALE)
    return ('-' if n<0 else '')+str(whole)+'.'+str(frac).zfill(27)


def wind(vertices):
    """Signed crossings of the negative real ray, with a half-open vertex convention."""
    count = 0
    for (x,y),(u,v) in zip(vertices,vertices[1:]+vertices[:1]):
        if y<=0<v and x*v<u*y:
            count -= 1
        if v<=0<y and x*v>u*y:
            count += 1
    return count


def report():
    path = HERE/'contours.json'
    data = json.loads(path.read_text())
    points = {tuple(p):ab for p,ab in data['samples']}
    check(len(points)==len(data['samples']) and
          set(points)=={p for contour,*_ in CONTOURS.values() for p in contour},'node set')
    table = io.StringIO(newline='')
    writer = csv.writer(table,lineterminator='\n')
    writer.writerow(['contour','edge','a0_milli','h0_milli','a1_milli','h1_milli',
                     'cos0_milli','cos1_milli','projection','z0_cos0','z0_cos1','z1_cos0','z1_cos1',
                     'corner_min','error','lower_bound'])
    result = {}
    for name,(curve,lo,hi,expected) in CONTOURS.items():
        err = SCALE*(80 if name=='axis' else 1)//1000
        def value(p,c):
            (a,b),(u,v) = points[p]
            return 1000*a+c*u,1000*b+c*v
        low = [value(p,lo) for p in curve]
        high = [value(p,hi) for p in curve]
        winds = [wind(low),wind(high)]
        bound,edge,projection = None,None,None
        for i,p in enumerate(curve):
            k = (i+1)%len(curve)
            verts = (low[i],high[i],low[k],high[k])
            directions = {'+Re':[x for x,y in verts],'-Re':[-x for x,y in verts],
                          '+Im':[y for x,y in verts],'-Im':[-y for x,y in verts]}
            chord = name=='axis' and k==0
            proj = '+Re' if chord else max(directions,key=lambda s:min(directions[s]))
            four = directions[proj]
            distance = min(four)
            label = 'chord' if chord else i
            writer.writerow([name,label,*p,*curve[k],lo,hi,proj,*map(fmt,four),
                             fmt(distance),fmt(err),fmt(distance-err)])
            if bound is None or distance<bound:
                bound,edge,projection = distance,label,proj
        orig = data['contours'][name]
        same = (bound,err,SCALE)==(orig['minimum'],orig['error'],orig['scale'])
        result[name] = dict(rows=len(curve),edge=edge,projection=projection,cos_milli=[lo,hi],
                            corner_min=fmt(bound),error=fmt(err),lower_bound=fmt(bound-err),
                            same_minimum=same,winding=winds,safe=bound>err and winds==[expected,expected])
    raw = table.getvalue().encode('ascii')
    return raw,dict(rows=sum(row['rows'] for row in result.values()),contours=result,
                    verified=all(row['safe'] for row in result.values()),
                    same_minima=all(row['same_minimum'] for row in result.values()),
                    archive=hashlib.sha256(path.read_bytes()).hexdigest(),
                    sha256_csv=hashlib.sha256(raw).hexdigest())


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',metavar='CSV')
    parser.add_argument('--check',metavar='CSV')
    args = parser.parse_args()
    raw,summary = report()
    if args.check:
        check(Path(args.check).read_bytes()==raw,'table mismatch')
    if args.write:
        Path(args.write).write_bytes(raw)
    print(json.dumps(summary,indent=2))
    check(summary['verified'],'endpoint certificate failed')
    check(summary['same_minima'],'different minima')
