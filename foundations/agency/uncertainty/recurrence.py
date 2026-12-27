"""A streaming observer of an isolated, unforced, classical physical process."""
from collections import Counter
from itertools import permutations, product


class Listener:
    """At most k last readings and k possible loop lengths. No generator access."""
    def __init__(self, k, cycle=False):
        if k<1:
            raise ValueError(k)
        self.mask = self.live = (1<<k)-1
        self.last = self.filled = 0
        self.cycle = cycle

    def observe(self, bit):
        if bit not in (0,1):
            raise ValueError(bit)
        wrong = self.last ^ (self.mask if bit else 0)
        # A permutation repeats from the start. In general only enforce the
        # repetition once a possibly transient trajectory must have looped.
        if self.filled==self.mask or self.cycle:
            self.live &= ~(self.filled & wrong)
        self.last = ((self.last<<1)|bit)&self.mask
        self.filled = ((self.filled<<1)|1)&self.mask
        return bool(self.live)


def compatible(word,k,cycle=False):
    ear = Listener(k,cycle)
    return all(ear.observe(b) for b in word)


def generate(initial,edges,labels,length):
    state = initial
    out = []
    for _ in range(length):
        out.append(labels[state])
        state = edges[state]
    return tuple(out)


def machines(k,length,cycle=False):
    """External check. State zero suffices by renaming the states."""
    possible = set()
    edges = permutations(range(k)) if cycle else product(range(k),repeat=k)
    for mapping in edges:
        for output in product(range(2),repeat=k):
            possible.add(generate(0,mapping,output,length))
    return possible


def reproduce(word,k):
    """External constructive witness, including unused zero states."""
    ear = Listener(k)
    for bit in word:
        ear.observe(bit)
    if not ear.live:
        return None
    p = (ear.live & -ear.live).bit_length()
    labels = tuple(word[:k])+(0,)*max(0,k-len(word))
    return generate(0,(*range(1,k),k-p),labels,len(word))


def counts(limit,m):
    """Counts of compatible words of length k+m, indexed by k.

    Time reversal turns the final overlap into a return of the first word.
    Group templates by their short self overlaps. Count continuations with
    no return by series inversion. Everything is integral.
    """
    if m<1 or limit<1:
        raise ValueError((limit,m))
    profiles = Counter()
    for template in range(1<<m):
        profile = tuple(int((template ^ (template>>d)) & ((1<<(m-d))-1)==0)
                        for d in range(1,m))
        profiles[profile] += 1
    total = [0]*(limit+1)
    for profile,multiplicity in profiles.items():
        overlaps = (1,*profile,1)
        coeff = [(j,2*overlaps[j-1]-overlaps[j]) for j in range(1,m+1)
                 if 2*overlaps[j-1]!=overlaps[j]]
        avoid = [1]
        for k in range(1,limit+1):
            avoid.append(sum(scale*avoid[k-j] for j,scale in coeff if j<=k))
            total[k] += multiplicity*((1<<k)-avoid[k])
    return total


def automaton_count(k,m):
    """Independent finite pattern recognizer on each template. For small m."""
    result = 0
    for target in product(range(2),repeat=m):
        trans = []
        for j in range(m+1):
            row = []
            for x in range(2):
                new = target[:j]+(x,)
                row.append(max(i for i in range(min(m,len(new))+1)
                               if not i or new[-i:]==target[:i]))
            trans.append(row)
        live = [0]*m+[1]
        for _ in range(k):
            nxt = [0]*(m+1)
            for i,c in enumerate(live):
                for j in trans[i]:
                    if j<m:
                        nxt[j] += c
            live = nxt
        result += (1<<k)-sum(live)
    return result
