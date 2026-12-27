"""One fixed update, two directions. Payload packed beneath two lengths and a phase."""


def space(n):
    return (n-1)//4+2


def cost(size):
    return size + 2*size.bit_length()+1


def pack(size,phase,l,x,r,y):
    if (l<0 or r<0 or l+r>size or phase not in (0,1)
            or not 0<=x<1<<l or not 0<=y<1<<r):
        raise ValueError("Invalid packet")
    bits = size.bit_length()
    return (((phase<<bits|r)<<bits|l)<<size) | (y<<l) | x


def unpack(size,word):
    bits = size.bit_length()
    mask = (1<<bits)-1
    lengths = word>>size
    l,r = lengths&mask, (lengths>>bits)&mask
    phase = lengths>>(2*bits)
    if l+r>size or phase not in (0,1):
        # A local rule for unused codes as well.
        return 0,0,0,0,0
    return phase,l,word&((1<<l)-1),r,(word>>l)&((1<<r)-1)


def prepare(n,rows):
    state = []
    for j in range(n):
        even = range(0,j//2+1,2)
        odd = range(1,(n-1-j)//2+1,2)
        x = sum(((rows[t]>>(j-t))&1)<<i for i,t in enumerate(even))
        y = sum(((rows[t]>>(j+t))&1)<<i for i,t in enumerate(odd))
        state.append(pack(space(n),0,len(even),x,len(odd),y))
    return state


def update(size,left,center,right):
    # The inactive queue of one neighbour becomes active here.
    # The other neighbour's active queue has paid for its displayed bit.
    phase = center[0]
    inactive,active = (right,left) if phase else (left,right)
    _,_,_,l,x = inactive
    _,length,y,_,_ = active
    r = max(0,length-1)
    if l+r>size:
        return 0
    return pack(size,1-phase,l,x,r,y>>1)


def move(size,state,west=0,east=0):
    cells = [unpack(size,w) for w in [west,*state,east]]
    return [update(size,x,y,z) for x,y,z in zip(cells,cells[1:],cells[2:])]


def inspect(n,rows,exterior=False):
    """External verifier. No target information reaches move."""
    size = space(n)
    state = prepare(n,rows)
    used = peak = 0
    mask = (1<<cost(size))-1
    for t,expected in enumerate(rows):
        for i in range(t,n-t):
            w = state[i]
            phase,l,x,r,y = unpack(size,w)
            if (not l or w>mask or phase!=t%2 or (w&1)!=(expected>>i)&1
                    or pack(size,phase,l,x,r,y)!=w):
                raise ValueError((n,t,i,w))
            if t==0:
                used += l+r
            peak = max(peak,l+r)
        if t+1<len(rows):
            if exterior:
                state = move(size,state,mask^t,pack(size,1,size,mask&((1<<size)-1),0,0))
            else:
                state = move(size,state)
    return used,peak
