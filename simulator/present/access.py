"""An inertial laboratory built from material rulers and midpoint clocks."""
from math import sqrt

from simulator.candidates.audit import ion
from .train import ideal


def instrumentation(b):
    # Continuum shape and tick ratios of the travelling field at u=1.
    length = tick = ideal(b)
    out = length/(1-b)
    back = length/(1+b)
    shift = tick*(back-out)/2

    def chart(t, x):
        rod_count = (x-b*t)/length
        return tick*t+shift*rod_count, rod_count

    return chart


def laboratory(b, r):
    """Move the laboratory and chase both rays directly in the nominated frame."""
    fl, fr = ideal(b), ideal(r)
    lab = instrumentation(b)
    # Invert r = (w-b)/(fl**2-b*(w-b)) from the laboratory chart.
    w = b+r*fl**2/(1+b*r)
    f = ideal(w)
    train = instrumentation(w)
    hits, errors = [], []
    for side in (-1, 1):
        x0 = side*f/2
        t = abs(x0)/(1-side*w)
        x = side*t
        now, distance = lab(t, x)
        local, place = train(t, x)
        # When a bank of midpoint clocks in the laboratory reads zero, set
        # each passing display to zero. This uses a local coincidence.
        reset = b*x0/(1-b*w)
        portable = f*(t-reset)
        privileged = f*t
        arrival = t+abs(x0)/(1+side*w)
        errors.extend([now-fr/(2*(1-side*r)), distance-side*now,
                       local-.5, place-side/2, f*arrival-1,
                       lab(arrival, w*arrival)[0]-1/fr, portable-(1+side*r)/2,
                       lab(reset, x0+w*reset)[0]])
        hits.append(dict(lab=(now, distance), train=(local, place), portable=portable,
                         privileged=privileged, return_count=f*arrival))
    portable, privileged = [hits[1][k]-hits[0][k] for k in ("portable", "privileged")]
    # The same two impact numbers can arise from opposite offsets on the two
    # portable displays, without allowing access to a preferred reset.
    mimic = portable+(w-r)
    errors.extend([portable-r, privileged-w, mimic-privileged])
    return {"boost": b, "relative": r, "speed": w, "hits": hits,
            "portable": portable, "privileged": privileged, "mimic": mimic,
            "return": hits[0]["return_count"], "error": max(map(abs, errors))}


def screen():
    """Known lithium data. Conditionally assign its two transitions one common rate."""
    data = ion()
    v = data["speed"]
    observed, sigma = data["product_minus_one_ppb"], data["sigma_ppb"]

    def trial(u):
        predicted = (sqrt((1-(v/u)**2)/(1-v*v))-1)*1e9
        signed = predicted-observed
        return dict(u=u, predicted_ppb=predicted, signed_ppb=signed,
                    passes=abs(signed) <= 2*sigma)

    def invert(ppb):
        ratio = 1+ppb*1e-9
        return v/sqrt(1-ratio*ratio*(1-v*v))

    return dict(v=v, observed_ppb=observed, sigma_ppb=sigma,
                interval=[invert(observed+s*2*sigma) for s in (-1, 1)],
                matched=trial(1.), unequal=trial(.9))
