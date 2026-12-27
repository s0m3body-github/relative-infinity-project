"""Two classical regions and a moving receiver. Distances are in lattice edges."""


class Sweep:
    """A right-moving counter and site-local carrier lanes on a common clock."""
    def __init__(self,n):
        self.tick = self.score = 0
        self.gap = 1
        self.ports = [None]*n
        self.travel = []

    def step(self, differences):
        """One local comparison per site. The bench bundles simultaneous lanes."""
        t = self.tick
        self.travel.extend((x,t) for x in differences)
        nxt = []
        for x,born in self.travel:
            if t==2*born:
                # The first arrival at this socket had the shortest travel.
                if self.ports[x] is None:
                    self.ports[x] = born
            elif x+1<len(self.ports):
                nxt.append((x+1,born))
        self.travel = nxt
        pulse = self.ports[t]
        if pulse is not None and 2*pulse<self.gap:
            self.score += 1
            self.gap = 0
        self.gap += 1
        self.tick += 1
        return self.score


def read(n,hits):
    """No preparation or certification labels enter the reader."""
    rows = [[] for _ in range(n)]
    for x,t in hits:
        rows[t].append(x)
    sweep = Sweep(n)
    for row in rows:
        sweep.step(row)
    return sweep.score


def window(n):
    return [(x,t) for x in range(n) for t in range(min(x+1,n-x))]


def cover(n,hits):
    """Independent analysis of the record by the verifier."""
    chosen = []
    for right,left in sorted((x+t,x-t) for x,t in hits if 0<=x-t and x+t<n):
        if not chosen or left>chosen[-1]:
            chosen.append(right)
    return chosen


def display(tables,source,external):
    """One deterministic system. A spread of one local bit selects a second tape."""
    active = list(source)
    for t in range(len(tables[0][0])):
        yield tuple(p[int(on)][t] for p,on in zip(tables,active))
        padded = [external]+active+[external]
        active = [a|b|c for a,b,c in zip(padded,padded[1:],padded[2:])]


def replay(n,hits,origins):
    """Prepare *one common* table at each paired site, changing only trigger bits."""
    u = [tuple((i+t)%2 for t in range(n)) for i in range(n)]
    tables = [(a,tuple(b^int((i,t) in hits) for t,b in enumerate(a))) for i,a in enumerate(u)]
    left = display(tables,[False]*n,False)
    right = display(tables,[i in origins for i in range(n)],True)
    return {(i,t) for t,(a,b) in enumerate(zip(left,right))
            for i,(v,w) in enumerate(zip(a,b)) if v!=w}


def local_wave(n,old,now,left,right,tape):
    """A separate physical control. Each emitted bit also drives the next update."""
    for t in range(n):
        live = [a^z for a,z in zip(now,tape[t])]
        yield tuple(live)
        row = [left[t]]+live+[right[t]]
        old,now = now,[a^b^c for a,b,c in zip(row,row[2:],old)]


def blocks(n):
    """Exact counts for fair mismatches by first selected right endpoint.

    Cells in triangles beyond a selected point are unconstrained until the next
    selection. Crossings of that point are free and factor out.
    """
    cells = lambda k: (k+1)**2//4
    laws = [[1]]
    for size in range(1,n+1):
        row = [1]+[0]*size   # Zero hits requires the empty discrepancy word.
        for r in range(size):
            later = size-r-1
            fresh = cells(r+1)-cells(r)
            free = cells(size)-cells(r+1)-cells(later)
            choices = ((1<<fresh)-1)<<free
            for j,count in enumerate(laws[later]):
                row[j+1] += choices*count
        laws.append(row)
    return laws[n]
