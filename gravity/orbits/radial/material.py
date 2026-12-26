"""Apply the stationary surface work law and the zero radial focusing constraint separately."""
from math import exp, fsum

from scipy.integrate import quad


def support(model):
    def balance(layers):
        # Each row has load, charge and supported stress work. Rebuild W directly.
        energy = []
        for u, charge, stress in layers:
            _, _, a, b = model.field(u)
            energy.append(float((charge-b*stress)/a))
        field = fsum(.5*u*dq for u, dq, _ in layers)
        if min(energy) <= 0 or abs(field-fsum(z for _, _, z in layers)) > 1e-16:
            raise ValueError("unphysical stationary balance")
        return fsum(energy+[field])-fsum(dq for _, dq, _ in layers)

    m = .04
    return dict(single=balance([(m, m, m*m/2)]),
                double=balance([(m+m/2, m, m*m/2), (m, m, 3*m*m/4)]))


def mass(model, u):
    """m/q for the ruler reconstructed from f under dR/ds=1."""
    if not 0 < u < 2:
        raise ValueError(u)
    log_h = quad(lambda t: (1-model.field(t)[0])/t, 0., u, epsabs=1e-13)[0]
    return exp(log_h)*(1-float(model.field(u)[0])**2)/(2*u)
