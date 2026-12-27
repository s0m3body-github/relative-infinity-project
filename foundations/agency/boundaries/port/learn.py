"""A local latching controller, plus a separate test bench for adversarial worlds."""
from . import wire as w


class Latch:
    def __init__(self):
        self.bit = 0

    def observe(self,incoming):
        left,right = incoming
        # A simultaneous arrival prioritizes the right terminal.
        self.bit ^= (self.bit & (left|right)) ^ right

    def answer(self,question):
        return question ^ self.bit

    def steer(self,payload):
        sent_left = self.bit & payload
        return sent_left,payload ^ sent_left


def act(world,deadline,ones=1,*,invert=False):
    """The bench issues a late request. Only wire values reach the controller."""
    terminal,record = w.Terminal(),Latch()
    pilot = (ones,0)
    history = []
    for _ in range(deadline+1):
        drive,msg = terminal.react(world.incoming(),pilot)
        history.append((msg,record.bit))
        record.observe(msg)
        pilot = w.ZERO
        world.step(drive)
    # Isolate the learned record before allowing a subsequent payload.
    if invert:
        record.bit ^= ones
    pilot = record.steer(ones)
    sent = pilot
    received = w.ZERO
    for _ in range(deadline+1):
        drive,msg = terminal.react(world.incoming(),pilot)
        received = w.plus(received,msg)
        world.step(drive)
        pilot = w.ZERO
    return dict(choice=record.bit,answer=record.answer(ones),sent=sent,delivered=received,
                past=history)


def longer(kind,word):
    """Construct an exterior realizing a specified finite arrival prefix.
    This preparation belongs solely to the falsification bench.
    """
    n = 2*(len(word)+2)
    k = w.width(kind,n)
    old,now = [0]*k,[0]*k
    if word:
        old[0],old[-1] = word[0]
    for j,(a,b) in enumerate(word[1:],1):
        now[j-1] = a^(old[j-2] if j>1 else 0)
        now[-j] = b^(old[1-j] if j>1 else 0)
    return w.World(kind,n,1,(tuple(old),tuple(now)))


def permits(kind,n,word):
    """External inference on a partial record under the single left pilot."""
    for parity in (0,1):
        if len(word)<n-1+parity:
            continue
        x,y = w.ZERO
        for r in word[parity:n:2]:
            x,y = w.plus((x,y),r)
        if x!=y or (kind=="arms" and x):
            return False
    if len(word)<=n:
        return True
    marker = (1,0) if kind=="arms" else (0,1)
    return word[n]==marker and all(m==w.ZERO for m in word[n+1:])


def candidates(maximum,word):
    return [(kind,n) for n in range(4,maximum+1,2) for kind in ("arms","through")
            if permits(kind,n,word)]
