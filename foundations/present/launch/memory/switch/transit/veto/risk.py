"""The scorer knows the paired truth. It cannot change the gate."""
from collections import Counter, defaultdict

from .gate import sign


def single(x,cutoff=.5):
    return sign(x) if abs(x)>cutoff else 0


def score(labels):
    yes=sum(y==(-1)**i for i,y in enumerate(labels))
    blank=labels.count(0)
    wrong=len(labels)-yes-blank
    return [yes,blank,wrong,8*wrong+blank]


def frontier(options):
    """Minimum blanks at each error count. Remove weakly dominated pairs."""
    best=None
    points=[]
    for e,b in sorted(options):
        if best is None or b<best:
            points.append([e,b])
            best=b
    return points


def threshold_frontier(marks):
    options=[]
    for k in {0,*map(abs,marks)}:
        _,blank,wrong,_=score([sign(x) if abs(x)>k else 0 for x in marks])
        options.append((wrong,blank))
    return frontier(options)


def bounds(words):
    """All nondominated (errors, blanks) for a deterministic finite lookup."""
    classes=defaultdict(Counter)
    for i,w in enumerate(words):
        classes[w][i%2]+=1
    options=[[0,0]]
    for c in classes.values():
        loss=min(c[0],c[1])
        if loss:
            options=frontier([(e+loss,b) for e,b in options]+
                             [(e,b+sum(c.values())) for e,b in options])
    return options
