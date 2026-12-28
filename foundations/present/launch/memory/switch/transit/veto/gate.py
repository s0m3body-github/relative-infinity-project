"""Local record operations. A blank arrival and a zero impulse are distinct states."""
from dataclasses import dataclass, replace


@dataclass(frozen=True)
class Meter:
    mark: int

    def __post_init__(self):
        if type(self.mark) is not int or abs(self.mark)>32767:
            raise ValueError("outside signed meter range")


@dataclass(frozen=True)
class Latch:
    slots: tuple=(None,None)
    pointer: int=0
    ready: bool=False


def deliver(state,port,word):
    """Swap a marked incoming cell with an empty port, returning a blank to the line."""
    if port not in (0,1) or type(word) is not Meter or state.slots[port] is not None:
        raise ValueError("port collision or invalid record")
    cells=list(state.slots)
    cells[port]=word
    return replace(state,slots=tuple(cells))


def sign(x):
    return int(x>0)-int(x<0)


def fire(state,opposed,pool=False,inverse=False):
    """Controlled modular addition to a three-position pointer. Both marks survive."""
    if None in state.slots:
        return state
    if state.ready!=inverse:
        raise ValueError("wrong latch phase")
    a,b=(w.mark for w in state.slots)
    if opposed:
        b=-b
    move=sign(a+b) if pool else sign(a) if sign(a)==sign(b) else 0
    return replace(state,pointer=(state.pointer+(-move if inverse else move))%3,
                   ready=not state.ready)


def project(state):
    return (0,1,-1)[state.pointer] if state.ready else None


def report(a,b,opposed,pool=False):
    state=deliver(deliver(Latch(),0,Meter(a)),1,Meter(b))
    return project(fire(state,opposed,pool))
