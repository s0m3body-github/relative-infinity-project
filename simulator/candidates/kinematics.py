"""Signal chase with c=1 and unit rest arm. No metric is used to time the two legs."""
from math import isfinite, sqrt


def crossing(v, *, contract=True, matter=0., ruler=0., shift=0.):
    if not all(map(isfinite, (v, matter, ruler, shift))) or abs(v) >= 1:
        raise ValueError("Invalid subluminal trial")
    # Transverse height is fixed. Each leg obeys t^2 = 1 + (v*t)^2.
    transverse_leg = 1/sqrt((1-v)*(1+v))
    tick = 1/transverse_leg
    # Solve L/(1-v) + L/(1+v) = 2*transverse_leg for the moving rod.
    chase = 1/(1-v) + 1/(1+v)
    rod = (2*transverse_leg/chase if contract else 1.) * (1+ruler*v*v)
    rate = tick*(1+matter*v*v)
    if rod <= 0 or rate <= 0:
        raise ValueError("Invalid rod or clock")
    out, back = rod/(1-v), rod/(1+v)
    # A distant display is set to the midpoint of the emission and return readings.
    offset = rate*(back-out)/2 + shift*v
    return dict(v=v, tick=tick, matter=rate, rod=rod, offset=offset,
                out=rate*out+offset, back=rate*back-offset,
                return_count=rate*(out+back), transverse_count=rate*2*transverse_leg)


def chart(t, x, trial):
    distance = (x-trial["v"]*t)/trial["rod"]
    return trial["matter"]*t+trial["offset"]*distance, distance


def compare():
    rows = []
    for v in (0., -.1, .1, -.6, .6, -.9, .9):
        matched = crossing(v)
        drift = crossing(-v)
        t, x = chart(*chart(3., -2., matched), drift)
        if max(abs(t-3), abs(x+2), abs(matched["out"]-1), abs(matched["back"]-1)) > 2e-13:
            raise ArithmeticError("Echo or inverse chart failed")
        rows.append(dict(matched=matched, rigid=crossing(v, contract=False),
                         matter=crossing(v, matter=.01), ruler=crossing(v, ruler=.01),
                         synchronization=crossing(v, shift=.01)))
    return rows
