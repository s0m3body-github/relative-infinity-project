"""Disturb one named path without reading its contents."""
from . import traffic as t


def contact(state,blank,reverse=False):
    """SWAP a payload with the blank and write by XOR from the current display."""
    if reverse:
        state ^= (state&1)<<1
    state,blank = (state&~2)|(blank<<1), (state>>1)&1
    if not reverse:
        state ^= (state&1)<<1
    return state,blank


def experiment(n,rows,mode,mask=0,all_ticks=True):
    """The bench supplies inputs. The observer retains only local visible signals."""
    state = t.prepare(n,rows)
    size = t.space(n)
    signals = [v&1 for v in state]
    for j in range(4,n):
        if mode=="flip":
            state[j] ^= 2
        elif mode=="stamp" or (mode=="broken" and j>4):
            w = state[j]
            state[j],outgoing = contact(w,0)
            # Audit only. The spent bit leaves without reaching the observer.
            if contact(state[j],outgoing,True)!=(w,0):
                raise ValueError("Lost information")
    seen = [rows[0]]
    for tick in range(1,len(rows) if all_ticks else 3):
        state = t.move(size,state)
        if tick<=2:
            signals = signals[1:]+[0]
        visible = sum((state[i]&1)<<i for i in range(tick,n-tick))
        if tick==2:
            visible ^= mask<<2
            # Hold the coincidences at their actual sockets. The counter starting
            # at position zero visits i at tick i after deposition at tick two.
            sockets = [signals[i]==((visible>>i)&1) for i in range(2,n-2)]
        seen.append(visible)
    count = 0
    for bit in sockets:
        count += bit
    return seen,count
