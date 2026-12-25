"""Hoi et al. microwave supplement. Rates in MHz after division by 2 pi."""
from cmath import phase
import csv
from math import degrees, pi, sqrt
from pathlib import Path

from .comparison import Reading, Score, paired_report, rms

CASES = ("hoi-coherent-power", "hoi-weak-magnitude", "hoi-weak-phase", "hoi-photon-correlations")
DATA = Path(__file__).resolve().parents[1]/"synthesis/consolidation/world/relational/reflector"
FIRST, OTHER = (5120.,41.,1.), (7100.,73.,18.)
POWERS = (-141,-129,-123,-117,-110)
H = 6.62607015e-34


def photons(dbm, line):
    f0,g,_ = line
    return 10**((dbm-30)/10)/(H*f0*1.e6*g*1.e6)


def power_data():
    with (DATA/"hoi-fig1c.csv").open() as stream:
        return [(-140+30*(float(row["x_pt"])-337.830)/(388.770-337.830),
                 (348.227-float(row["y_pt"]))/(348.227-306.656)) for row in csv.DictReader(stream)]


def spectral_data(channel, dbm):
    if channel == "magnitude":
        x0,x1,y0,y1,lo,hi = 1416.598,5282.837,1045.948,4650.528,.3,1.
    elif channel == "phase":
        x0,x1,y0,y1,lo,hi = 8151.878,11986.876,985.,4568.753,-30.,30.
    else:
        raise ValueError(channel)
    with (DATA/"hoi-fig2.csv").open() as stream:
        return sorted((6900+400*(float(z["x"])-x0)/(x1-x0),
                       lo+(hi-lo)*(float(z["y"])-y0)/(y1-y0))
                      for z in csv.DictReader(stream)
                      if z["channel"]==channel and int(z["dbm"])==dbm)


def scattering(f, line, n):
    """Fixed oscillator, weak rotating-wave limit and saturable two-level comparator."""
    f0,g,deph = line
    if min(f,f0,g)<=0 or min(deph,n)<0:
        raise ValueError("unphysical line or drive")
    gamma = g/2+deph
    r0 = g/(2*gamma)
    x = (f-f0)/gamma
    exact = (f-f0)*(f+f0)/(2*f*gamma)
    s = g*n/(pi*gamma)
    return dict(linear=1-r0/(1+1j*exact), weak=1-r0*(1-1j*x)/(1+x*x),
                saturated=1-r0*(1-1j*x)/(1+x*x+s), population=.5*s/(1+x*x+s))


def correlator(n, transmission, bandwidth=55., thermal=0., jitter_ns=10.):
    """Normally ordered moments of a resonant filter. Time unit 1/Gamma.

    On resonance all density matrices can be real. Store gg, ge, eg, ee.
    The input is coherent with vacuum fluctuations. Optional excitation of
    the atom by a thermal bath does not simulate thermal input to the filter.
    """
    if n<=0 or bandwidth<=0 or thermal<0 or abs(jitter_ns)>10:
        raise ValueError("invalid input for the resonant filter")
    f0,g,deph = FIRST
    alpha = sqrt(n/(2*pi))
    coupling = sqrt(.5)
    field = alpha if transmission else 0.
    drive = coupling*alpha
    up,down = thermal,1+thermal
    gamma = .5+thermal+deph/g
    kappa = bandwidth/(2*g)
    powers = ((0,0),(1,0),(0,1),(1,1))
    pop = (up+2*drive**2/gamma)/(up+down+4*drive**2/gamma)
    polarization = drive*(2*pop-1)/gamma
    rho = (1-pop,polarization,polarization,pop)

    def liouville(z):
        a,b,c,d = z
        gain = down*d-up*a+drive*(b+c)
        return (gain,drive*(d-a)-gamma*b,drive*(d-a)-gamma*c,-gain)

    def right(z):
        a,b,c,d = z
        return (field*a+coupling*b,field*b,field*c+coupling*d,field*d)

    def left(z):
        a,b,c,d = z
        return (field*a+coupling*c,field*b+coupling*d,field*c,field*d)

    def feed(y,i,j):
        a = right(y[i-1,j]) if i else (0.,)*4
        b = left(y[i,j-1]) if j else (0.,)*4
        return tuple(kappa*(i*x+j*z) for x,z in zip(a,b))

    def solve(rate, rhs):
        # Trace fixes a+d. Eliminate the two coherences from the ee equation.
        ra,rb,rc,rd = rhs
        trace = (ra+rd)/rate
        d = (rd+up*trace+drive*(2*drive*trace-rb-rc)/(rate+gamma))/(rate+up+down+4*drive**2/(rate+gamma))
        a = trace-d
        return (a,(rb+drive*(d-a))/(rate+gamma),(rc+drive*(d-a))/(rate+gamma),d)

    def trace(z):
        return z[0]+z[3]

    moments = {(0,0):rho}
    for i in range(3):
        for j in range(3):
            if i+j:
                moments[i,j] = solve((i+j)*kappa,feed(moments,i,j))
    intensity = trace(moments[1,1])
    zero = trace(moments[2,2])/intensity**2
    state = {(i,j):moments[i+1,j+1] for i,j in powers}
    # Regress the conditional intensity. Small scaled Taylor steps, no Fock cut.
    h = abs(jitter_ns)*2*pi*g*.001
    steps = max(8,int(2*h*(1+2*kappa)))
    for _ in range(steps):
        term = state
        for degree in range(1,19):
            inc = {}
            for i,j in powers:
                z = term[i,j]
                inc[i,j] = tuple(h/(steps*degree)*(l+f-(i+j)*kappa*v)
                                 for l,f,v in zip(liouville(z),feed(term,i,j),z))
            term = inc
            state = {key:tuple(a+b for a,b in zip(state[key],term[key])) for key in powers}
    side = trace(state[1,1])/intensity**2
    power = trace(left(right(rho)))
    broad = trace(left(left(right(right(rho)))))/power**2
    return dict(population=pop, broadband=broad, filtered=zero, side=side,
                jitter=(zero+2*side)/3, intensity=intensity)


def sweep(channel, dbm, line=OTHER):
    n = photons(dbm,line)
    read = abs if channel=="magnitude" else lambda t: degrees(phase(t))
    return [(f,v,*(read(scattering(f,line,n)[method]) for method in ("linear","saturated","weak")))
            for f,v in spectral_data(channel,dbm)]


def report(case):
    source = "https://arxiv.org/abs/1201.2269"
    aux = {}
    if case=="hoi-photon-correlations":
        unit = "normalized zero-delay intensity correlation"
        rows = [Reading("transmission at -129 dBm",2.31,.09), Reading("reflection at -132 dBm",.51,.05)]
        aux["filter"] = [correlator(.8,True),correlator(.4,False)]
        outputs = [[1.,1.], [z["jitter"] for z in aux["filter"]]]
        criterion = "Each channel within two quoted errors with 55 MHz filters and three jitter samples."

        def score(xs):
            worst = max(abs(x-y.value)/y.standard_error for x,y in zip(xs,rows))
            return Score(xs,worst<=2,dict(worst_errors=worst))
    else:
        if case=="hoi-coherent-power":
            unit = "coherent transmittance"
            data = power_data()
            rows = [Reading(f"{p:.4f} dBm",y) for p,y in data]
            outputs = [[abs(scattering(FIRST[0],FIRST,10**((p+128)/10))[method])**2
                        for p,_ in data] for method in ("linear","saturated")]
            limit = .05
            aux["weak_limit"] = abs(scattering(FIRST[0],FIRST,0.)["linear"])**2
        elif case in ("hoi-weak-magnitude","hoi-weak-phase"):
            source = "https://arxiv.org/abs/1210.4303"
            channel = case.split("-")[-1]
            data = sweep(channel,-141)
            unit,limit = ("degrees",3.) if channel=="phase" else ("voltage magnitude",.05)
            rows = [Reading(f"{z[0]:.4f} MHz at -141 dBm",z[1]) for z in data]
            outputs = [[z[i] for z in data] for i in (2,3)]
        else:
            raise ValueError(case)
        criterion = f"Descriptive RMS below {limit} in {unit}. No pointwise statistical errors supplied."
        if "weak_limit" in aux:
            criterion += " Require weak-limit transmitted fraction below 0.01."

        def score(xs):
            diffs = [x-y.value for x,y in zip(xs,rows,strict=True)]
            error = rms(diffs)
            return Score(xs,error<limit and aux.get("weak_limit",0)<.01,
                         dict(rms=error,worst=max(map(abs,diffs))))

    result = paired_report(case,source,criterion,"Driven two-level system with radiative coupling",
                           unit,rows,*(score(xs) for xs in outputs),family="Waveguide QED")
    result.update(registration="microwave supplement", model="linear point oscillator",
                  calibration="Reported transmission fit. No independent line-width claim.", **aux)
    return result
