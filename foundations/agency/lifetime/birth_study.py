"""Compare deadlines and expected rounds with the same available mechanisms."""
from .batch import submit,tests
from .planner import Planner,STATES,passive,support

PARTS = [f"b{i}" for i in range(len(STATES))]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_birth")
    e,m = STATES[int(k[1:])]
    rows,flags = [],[]
    cell,years = Planner(3),Planner(3,years=True)
    for h in range(1,10):
        skip,test = cell.pair(e,m,h)
        stay = passive(3,e,m,h)
        oracle = cell.pair(e,m,h,(1,0))
        left,right = years.pair(e,m,h)
        baseline = passive(3,e,m,h,True)
        if skip != stay or max(oracle)<max(skip,test):
            flags.append(["survival",h])
        if h==9 and (left!=baseline or left<right):
            flags.append(["lifetime",h])
        rows.append(dict(h=h,deadline=[str(skip),str(test)],buy=test>skip,tie=skip==test,
                         passive=str(stay),known=list(map(str,oracle)),mean=[str(left),str(right)],
                         paid_mean=right>left,tied_mean=right==left,passive_mean=str(baseline)))
    return dict(flags=flags,start=[e,m],rows=rows)


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    groups = {name:[[*rows[k]["start"],r["h"]] for k in PARTS for r in rows[k]["rows"]
                    if r[name]] for name in ("buy","tie","paid_mean","tied_mean")}
    if groups["buy"]!=[[8,4,2]] or len(support())!=11:
        flags.append("unique")
    return dict(flags=flags,tests=rows["tests"]["tests"],support=support(),
                births=len(PARTS),counts={n:len(v) for n,v in groups.items()},
                buy=groups["buy"],paid_mean=groups["paid_mean"],
                challenge=[rows["b59"]["rows"][i] for i in (1,8)])


if __name__=="__main__":
    submit("birth",PARTS,["cell.py","planner.py","test_birth.py"],evaluate,review)
