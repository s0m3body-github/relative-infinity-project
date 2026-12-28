"""An analytic controller and independent full program optimization for a noisy drain flag."""
from fractions import Fraction as F
from itertools import product

from .bodies import scan, value

Q = F(7,8)
GATE = ((F(7,16),F(1)), (F(9,16),F(7,9)))


def tags(x):
    # Given E=4, maintenance route has weight three and energy route one.
    # Return mass and signed route excess for the two possible sensor readings.
    return ((3-2*x,3-4*x),(1+2*x,4*x-1))


def corners():
    # The latch changes sign at zero bias. On the second miss the decision
    # changes when 7/9 times the task-weighted bias reaches 3/4.
    sites = {F(0),F(1,2)}
    for index, (_,g), target in product(range(2),GATE,(F(-4,7),F(0),F(4,7))):
        def difference(x):
            mass, excess = tags(x)[index]
            return g*excess-target*mass
        a,b = difference(0),difference(1)
        if a!=b and 0<a/(a-b)<F(1,2):
            sites.add(a/(a-b))
    return sorted(sites)


def witness(x):
    # Flip and direct with command zero. Wait in the last round at E=6 or 2.
    total = (F(3,8)+F(1,16))*(1+Q*Q)/2
    for (mass,excess),(freq,g) in product(tags(x),GATE):
        v = abs(excess)*g/mass
        target = (1+Q*v)/2
        aligned = (Q+v)/(1+Q*v)
        live = sum(weight*max(F(7,8),(1+h*aligned)/2) for weight,h in GATE)
        total += F(1,2)*(mass/4)*freq*target*live
    return total


def reading(x):
    flags = []
    actual = scan(8,8,sensor="drain",error=x)
    slope = F(49,128)*(1-min(x,F(1,4)))
    if actual["send"]!=((F(1,2),slope),):
        flags.append("send")
    if actual["own"]!=witness(x):
        flags.append("personal")
    return dict(flags=flags,x=x,own=actual["own"],attained=witness(x),
                send=value(actual["send"],1), lines=actual["send"])
