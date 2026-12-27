"""What reaches the comparison through a decision gate?"""
from fractions import Fraction as F
from math import prod


def fast(h):
    # The target alternates between flipping and repeating, starting with a flip.
    return sum(1<<j for j in range(h) if j%4 in (0,1))


def collision(truth,h):
    """Prefix agreement of the two decisions. Only the bench sees truth."""
    shut,opened = F(1),F(0)
    out = [shut]
    m = d = 0
    for t in range(h):
        goal = truth>>t&1
        switch = m^d^goal
        # An open pair can agree on a correct or a wrong answer, each with
        # probability 1/4. Disagreeing histories leave the calculation.
        shut,opened = ((1-switch)*shut+opened/4, switch*shut+opened/4)
        out.append(shut+opened)
        m,d = goal,m^goal
    return out


def spectrum(n,agree):
    """Probability of each score under independent columns of nested events."""
    avoid = [F(1)]
    laws = [[F(1)]]
    for width in range(1,n+1):
        avoid.append(prod(agree[min(i+1,width-i)] for i in range(width)))
        row = [avoid[-1]]+[F(0)]*width
        for size in range(1,width+1):
            first = avoid[size-1]-avoid[size]
            if first:
                for j,p in enumerate(laws[width-size]):
                    row[j+1] += first*p
        laws.append(row)
    return laws[n]


class Gate:
    """Emits a decision first. Only the comparison error is supplied afterwards."""
    def __init__(self):
        self.last = self.change = self.error = 0

    def choose(self,alternative):
        return self.last^self.change^(self.error & alternative)

    def update(self,action,error):
        self.error = error
        past = action^error
        self.change = past^self.last
        self.last = past


def history(truth,tape):
    cell = Gate()
    word = 0
    for t,z in enumerate(tape):
        bit = cell.choose(z)
        word |= bit<<t
        cell.update(bit,bit^(truth>>t&1))
    return word
