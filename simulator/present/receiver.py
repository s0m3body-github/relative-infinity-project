"""A local probe that can distinguish the far edge from a premature reflection."""
from cmath import phase
from dataclasses import dataclass

import numpy as np
from .field import advance, profile, reference


@dataclass
class Packet:
    launch: complex
    direction: int = 1
    inside_since_turn: bool = False
    phase: float | None = None

    def sample(self, local, threshold):
        if not self.direction:
            raise ValueError("packet already absorbed")
        if abs(local)**2 >= threshold:
            if self.direction == -1:
                self.inside_since_turn = True
        elif self.direction == 1:
            self.direction = -1
        elif self.inside_since_turn:
            self.phase = phase(local*self.launch.conjugate())
            self.direction = 0


def challenge(n, v, u, a):
    """Advance the matter once. Inspect only after either circuit has made its decision."""
    h = 1/n
    r = reference(v, u, a)
    threshold = r["threshold"]
    x = np.arange(-64*n, 64*n)*h
    prev, now = [profile(x, t, v, u, a) for t in (-h, 0.)]
    j = int(np.flatnonzero(abs(now)**2 >= threshold)[0])
    packet = Packet(now[j])
    old, turn, reentry = None, None, None
    target = r["round"]*2*r["rest"]*r["omega"]

    def audit(z):
        occupied = np.flatnonzero(abs(now)**2 >= threshold)
        if not len(occupied) or occupied[-1]-occupied[0]+1 != len(occupied):
            raise ArithmeticError("ambiguous reference")
        if occupied[0] <= j <= occupied[-1]:
            raise ArithmeticError("inside on receipt")
        return dict(side="left" if j < occupied[0] else "right", arrival=tick*h,
                    phase=z, wrapped_error=phase(np.exp(1j*(z-target))),
                    gap_sites=int(min(abs(j-occupied[0]), abs(j-occupied[-1]))))

    for tick in range(1, 24*n+1):
        prev, now = now, advance(prev, now, h, u)
        j += packet.direction
        value = now[j]
        if packet.direction < 0 and old is None and abs(value)**2 < threshold:
            old = audit(phase(value*packet.launch.conjugate()))
        packet.sample(value, threshold)
        if turn is None and packet.direction < 0:
            turn = tick*h
        if packet.inside_since_turn and reentry is None:
            reentry = tick*h
        if packet.direction == 0:
            return dict(turn=turn, reentry=reentry, old=old, new=audit(packet.phase))
    raise ArithmeticError("no second edge")
