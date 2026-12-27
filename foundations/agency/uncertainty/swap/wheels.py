"""Exact use of a finite private choice in a sequence of observed menus."""
from collections import Counter


def write(seed,sizes):
    out = []
    for k in sizes:
        seed,button = divmod(seed,k)
        out.append(button)
    return tuple(out),seed


def price(histogram,size):
    """Truncate the product at size, where all private values are covered."""
    total = sum(histogram.values())
    if not total or min(histogram)<1 or size<1:
        raise ValueError("invalid supply")
    counts = {1:1}
    scale = 1
    old = 1-1/size
    previous = []
    for step in range(1,101):
        nxt = Counter()
        for level,p in counts.items():
            for k,q in histogram.items():
                nxt[min(size,level*k)] += p*q
        counts = nxt
        scale *= total
        lost = sum((size-level)*p for level,p in counts.items())
        current = lost/(size*scale)
        if step<=3:
            previous.append(current)
        if 100*lost<=size*scale:
            return dict(blocks=step,prior=old,miss=current,first=previous,
                        errors=str(lost),total=str(size*scale))
        old = current
    return None
