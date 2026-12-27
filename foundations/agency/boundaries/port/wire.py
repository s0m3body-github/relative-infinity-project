"""Two local terminals. A Python integer can carry independent binary trials."""
ZERO = (0,0)


def plus(a,b):
    return (a[0]^b[0], a[1]^b[1])


def pool(a):
    return a[0]^a[1]


def width(kind,n):
    if n<4 or n%2 or kind not in ("through","arms","sink","empty"):
        raise ValueError("Unregistered exterior")
    if kind=="empty":
        return 0
    return n-1 if kind=="through" else n-2


class World:
    """An exterior only. The physical receiver gets the two returned bits."""
    def __init__(self,kind,n,memory,seed=None):
        size = width(kind,n)
        if memory not in (0,1):
            raise ValueError(memory)
        self.kind = kind
        self.memory = memory
        self.old,self.now = seed if seed is not None else ((0,)*size,)*2
        if len(self.old)!=size or len(self.now)!=size:
            raise ValueError("Wrong number of prepared cells")
        self.changed = False

    def layers(self):
        return self.old,self.now

    def incoming(self):
        if self.kind in ("sink","empty"):
            return ZERO
        return self.old[0],self.old[-1]

    def step(self,drive,*,backwards=False):
        if backwards and not self.memory:
            raise ValueError("No previous layer retained by the live rule")
        if self.kind=="empty":
            return
        prev,current = (self.now,self.old) if backwards else (self.old,self.now)
        row = (drive[0],)+current+(drive[1],)
        result = [left^right for left,right in zip(row,row[2:])]
        if self.kind!="through":
            # Disconnect the middle edge. Each newly exposed end sees zero.
            k = len(current)//2
            result[k-1] ^= current[k]
            result[k] ^= current[k-1]
        if self.memory:
            result = [x^p for x,p in zip(result,prev)]
        self.changed |= any(result)
        if backwards:
            self.old,self.now = tuple(result),current
        else:
            self.old,self.now = current,tuple(result)


class Terminal:
    """Two stored drive pairs suffice. There is no lookup of exterior state."""
    def __init__(self):
        self.older,self.last = ZERO,ZERO

    def react(self,raw,pilot):
        arrival = plus(raw,self.older)
        drive = plus(raw,pilot)
        self.older,self.last = self.last,drive
        return drive,arrival


def trace(world,drives):
    out = []
    for drive in drives:
        out.append(world.incoming())
        world.step(drive)
    return out


def circuit(world,pilots):
    out = []
    terminal = Terminal()
    for pilot in pilots:
        drive,r = terminal.react(world.incoming(),pilot)
        out.append(r)
        world.step(drive)
    return out


def basis(kind,n):
    """Independent initial pulse columns, one per old and current cell."""
    k = width(kind,n)
    return tuple(tuple(1<<(i+k*t) for i in range(k)) for t in (0,1))
