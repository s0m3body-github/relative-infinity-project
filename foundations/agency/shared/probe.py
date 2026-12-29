"""Plant physics and observer electronics. Only the analyst knows the omission."""
from .arms import majority, step


def masks(n):
    """Balanced tests with pair labels j and the complement of j."""
    return tuple(sum(1<<i for i in range(n) if ((i//2 >> k) ^ i) & 1)
                 for k in range((n-1).bit_length()))


def membership(old,new,reference):
    # The diagnostic commands are zero.
    return 1 ^ old ^ new ^ reference


def probe(n,gate,schedule,word,initial):
    """Couple a reference-wire and a repeated-emission control on the same word."""
    m = paired = initial
    reference = registers = reused = 0
    for t,mask in enumerate(schedule):
        # The source provides equal-weight paths for fair draws or sealed words.
        emitted = word >> t & 1
        old = m
        m,_ = step(gate,old,0,emitted,mask,n=n)
        registers |= m << t
        reference |= membership(old,m,emitted) << t

        # No tap. Repeat a physical bit for a clean round and the test round.
        before = paired
        mid,_ = step(gate,before,0,emitted,0,n=n)
        paired,_ = step(gate,mid,0,emitted,mask,n=n)
        reused |= membership(mid,paired,before ^ mid) << t
    return dict(final=m, registers=registers, reference=reference, reused=reused)


def identify(n,schedule,observed):
    labels = [sum((mask >> i & 1)<<t for t,mask in enumerate(schedule)) for i in range(n)]
    distances = [(label ^ observed).bit_count() for label in labels]
    best = min(distances)
    if distances.count(best)==1:
        return distances.index(best)
    return None


def correct(index,mask,command):
    """Select the correcting command before the next emission."""
    return command ^ 1 ^ (mask >> index & 1)


def corruptions(code,width):
    yield code
    for j in range(width):
        yield code ^ (1<<j)


FAULT_TESTS = (3,3,5,5,9)


def fault_schedule():
    return [probe(4,majority(4,i),FAULT_TESTS,0,0)["reference"] for i in range(4)]
