"""Certify a monotone decision on every subset. Independently solve the boundary plans."""
from fractions import Fraction as F


def cover(order,wins):
    accepted,rejected = set(),set()

    def split(lo,hi,k):
        if wins(lo):
            accepted.add(lo)
            return 1<<(len(hi)-len(lo))
        if not wins(hi):
            rejected.add(hi)
            return 0
        bit = {order[k]}
        return split(lo|bit,hi,k+1)+split(lo,hi-bit,k+1)

    size = split(frozenset(),frozenset(order),0)
    def ordered(family):
        return sorted([sorted(x) for x in family],key=lambda x:(len(x),x))
    small = ordered(x for x in accepted if not any(z<x for z in accepted))
    large = ordered(x for x in rejected if not any(z>x for z in rejected))
    return small,large,size


def lines(points):
    """Take the maximum of x*odds + y over nonnegative odds via line crossings."""
    best = {}
    for x,y in points:
        best[x] = max(best.get(x,-1),y)
    stack = []
    for x,y in sorted(best.items()):
        while stack:
            a,b,start = stack[-1]
            cross = F(b-y,x-a)
            if cross>start:
                break
            stack.pop()
        stack.append((x,y,cross if stack else F(0)))
    return [(x,y) for x,y,_ in stack]


def readout(h,w,mask):
    """Only flags or idle with full fuel. Eliminate the known-sign hit exactly."""
    n,d = w.numerator,w.denominator
    future = [(1,1)]
    for t in range(h,0,-1):
        moved = [((d-n)*x+n*y,n*x+(d-n)*y) for x,y in future]
        top = max(x for x,_ in moved)
        nxt = [(224*x,224*y) for x,y in moved]
        for c,b in moved:
            for x,y in moved:
                plus = 112*x+98*top if t in mask else 210*x
                pair = 28*c+plus,28*b+14*y
                nxt.extend((pair,pair[::-1]))
        future = lines(nxt)
    return F(max(x+y for x,y in future),2*(256*d)**h)
