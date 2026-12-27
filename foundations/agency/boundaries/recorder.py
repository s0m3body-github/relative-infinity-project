"""Clocked local XOR gates and swaps. Each bit plane runs independent preparations."""
from math import comb


def collect(initial, patterned=False):
    """The device at the left boundary has two initially blank rails."""
    n = len(initial)
    if n < 1:
        raise ValueError("No port")
    m = list(initial)
    tape = [0]*n
    back = [0]*n
    spent = []
    ones = (1<<max(1,max(m).bit_length()))-1
    for t in range(n):
        if t:
            # One parallel layer across each edge, then one within each site.
            for j in range(n-1):
                tape[j],back[j+1] = back[j+1],tape[j]
            for j in range(n):
                tape[j],back[j] = back[j],tape[j]
        if tape[0] or any(back):
            raise ArithmeticError("No fresh receiver blank")
        questions = [ones if patterned and (t+3*i)%3!=1 else 0 for i in range(n)]
        actions = [q^x for q,x in zip(questions,m)]
        # Read the local challenge and the committed answer. No remote input.
        tape[0] ^= questions[0]
        tape[0] ^= actions[0]
        replies = questions.copy()
        for i in range(n-1):
            replies[i+1] ^= m[i]
            replies[i] ^= m[i+1]
        errors = [d^v for d,v in zip(actions,replies)]
        for i in range(n):
            m[i] ^= errors[i]
        spent.append((questions,actions,replies,errors))
    return tuple(tape),tuple(m)


def transform(cells, undo):
    """Triangular binary transform in place. Move the target past earlier samples."""
    n = len(cells)
    taps = swaps = 0
    rows = range(1,n) if undo else reversed(range(1,n))
    for j in rows:
        start = n-1-j
        for k in range(start,n-1):
            gap = k+1-start
            if gap%2==0 and comb(j-gap//2,gap//2)%2:
                cells[k] ^= cells[k+1]
                taps += 1
            cells[k],cells[k+1] = cells[k+1],cells[k]
            swaps += 1
        for k in range(n-2,start-1,-1):
            cells[k],cells[k+1] = cells[k+1],cells[k]
            swaps += 1
    return taps,swaps


def read(tape, broken=None):
    """Test every one-hot question on the same isolated tape. No access to the line."""
    cells = list(tape)
    n = len(cells)
    if broken is not None:
        cells[n-1-broken] = 0  # exported to an inaccessible fresh bit
    before = tuple(cells)
    gates = transform(cells,False)
    answers = []
    for query in range(n):
        # One tagged request, one accumulator moving locally from left to right.
        answer = 0
        for i,bit in enumerate(cells):
            answer ^= bit*int(i==n-1-query)
        answers.append(answer)
    if transform(cells,True)!=gates or tuple(cells)!=before:
        raise ArithmeticError("Failed to restore the collected memory")
    return tuple(answers), tuple(cells), gates
