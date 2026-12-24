"""Audit all pairs, including same-direction pairs omitted from the 648 forecasts."""
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from chromatic import check, score
from returns import load, launch, BASE


def audit():
    table = json.loads((BASE/"launch-forecast.json").read_bytes())["table"]
    rows = load("launch")
    actual = np.asarray([rows[f"{i}-2"]["records"]["thirring"] for i in range(21)])
    predicted = launch.predictions(table["phases"])["full"]
    changes = []
    counts = []
    for w,z in enumerate(launch.OFFSETS):
        A,B = (a[:,:,w] for a in (predicted,actual))
        def gap(a,i,j):
            d = a[i]-a[j]
            h = int(abs(d).argmax())
            check(abs(abs(d[h])-.02)>1e-13,"use exact threshold for close cases")
            return float(d[h]),int(launch.TIMES[h])
        def graph(a):
            return {(i,j) for i,j in combinations(range(21),2) if abs(gap(a,i,j)[0])>.02}
        forecast,field = graph(A),graph(B)
        for i,j in sorted(field^forecast):
            changes.append(dict(z=z,pair=[i,j],phases=[table["phases"][k] for k in (i,j)],
                        cross=i<3<=j,model=gap(A,i,j),field=gap(B,i,j),miss=(i,j) in field))
        # Two hybrids isolate how a change of edges affects the count.
        def hybrid(same,opposite):
            from chromatic import solve
            edges = [set() for _ in range(21)]
            for i,j in combinations(range(21),2):
                if (i,j) in (opposite if i<3<=j else same):
                    edges[i].add(j)
                    edges[j].add(i)
            return solve(edges)["count"]
        m = hybrid(forecast,forecast)
        f = hybrid(field,field)
        check(m==score(A.tolist(),2)["count"] and f==score(B.tolist(),2)["count"],"colour")
        counts.append(dict(z=z,model=m,replace_cross=hybrid(forecast,field),
                           replace_same=hybrid(field,forecast),field=f))
    check(sum(r["cross"] for r in changes)==4,"cross-pair errors")
    return dict(counts=counts,changes=changes)


if __name__=="__main__":
    print(json.dumps(audit()))
