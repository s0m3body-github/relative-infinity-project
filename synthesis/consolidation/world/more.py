"""Derive the remaining readouts from the common dispersion and source work.

This layer includes archived trajectory and instrument reductions with
explicit assumptions. All input parsing stays outside simulator.world.
"""
from fractions import Fraction as F
from itertools import product
from math import cos, exp, log10, pi, radians, sin, sqrt, tau

from foundations.local_dynamics.contact_clock.recoil import records as recoil
from foundations.local_dynamics.contact_clock.waves import network
from gravity.compact_binary.strong_fall.moving_shell.stress import records as b
from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap.eclipse import clocks as wd
from gravity.compact_binary.strong_fall.moving_shell.stress.spectra import records as spectra
from gravity.compact_binary.strong_fall.moving_shell.stress.spectra.inclination import orbit as inc
from gravity.orbits.geodetic import transport
from gravity.orbits.s2_redshift import observations
from gravity.spherical_collapse.shell_work import solar, radio
from simulator import world
from . import readings as r

GROUPS = {
    "fall": ("j0337-ratio-exchange","earth-moon-differential-fall","lunar-log-exchange"),
    "spin": ("gpb-frame-dragging","gpb-geodetic-drift","lares-combined-nodes"),
    "wave": ("gw170817-hanford-quadratures",),
    "parallax": ("j0348-geometric-parallax","j0348-shapiro-inclination"),
    "projected": ("j0737-two-orbits",),
    "inverse": ("j1539-junction-surface-gravity","j1539-keck-line-velocities"),
    "station": ("lunar-axis-apache","lunar-axis-grasse"),
    "reduction": ("lunar-combined-rotation",),
    "spectrum": ("s2-moving-clock",),
    "boundary": ("solar-mass-loss-messenger","vlba-solar-shell-work"),
}


def current():
    # The linear time-space term of a boosted isotropic exterior.
    gain,_,gamma = r.weak()
    return F(2*(gain+gamma))


def fall():
    # Assume the same energy is the full monopole of a relaxed, closed body.
    # This includes the binding energy. An external support invalidates the step.
    gain,_,_ = r.weak()
    def response(E):
        return gain*E/(r.mass_ratio()*E)
    return response(.5)/response(1.)-1


def invert(period,q,loss):
    """Circular inversion by the homogeneity of orbital work at fixed period."""
    if not q>0 or not loss>0:
        raise ValueError("positive mass ratio and decay magnitude")
    unit = b.eclipses.T_SUN
    x = world.Orbit(unit,unit*q,period)
    scale = (-loss/x.rate())**.6
    return world.Orbit(scale*x.m1,scale*x.m2,period)


def projected(axes):
    x,y,p,e,t = map(float,axes)
    T = p*b.DAY
    total = (tau/T)**2*((x+y)/cos(radians(t)))**3
    return 1.e12*world.Orbit(total*y/(x+y),total*x/(x+y),T,e).rate()


def shapiro(m,q,f):
    sine = (f*(1+q)**2/m)**(1/3)
    z = sine/(1+sqrt(1-sine*sine))
    gain,_,gamma = r.weak()
    return (gain+gamma)/2*inc.SUN_NS*m*z**3


def parallax():
    fit = spectra.fits()
    v = spectra.optical.velocities()
    g = fit["primary"]["physical_log_g"]
    theta = fit["photometry"]["forced"]["radius_uas"]
    q,dq = v["ratio"],v["ratio_sd"]
    gal = spectra.galactic_table()
    geom = spectra.geometry
    def rate(days,mass,ratio):
        u = float(mass)*b.eclipses.T_SUN
        return 1.e15*world.Orbit(u,u*float(ratio),float(days)*b.DAY).rate()
    central = geom.forecast(1,q,g,theta,-217.,gal,law=rate)
    values = []
    for (a,c,t,m),variant in product(product((-1,1),repeat=4),("nominal","sun-height","piffl")):
        values.append(geom.forecast(1,q+2*c*dq,g,theta*exp(a*2*fit["geo_log_se"]),
            -217+t*14.46,gal,variant,rate,mu=(geom.MU[0]+m*.14,geom.MU[1]+m*.48))["parallax_mas"])
    return central,values


def keck(case,points):
    q = float(wd.Q)
    orbit = invert(float(wd.hot.P),q,float(wd.hot.LOSS))
    a = orbit.crossing/2
    v = a*tau/orbit.period
    g = log10(100*r.C*orbit.m1/(float(wd.R1)*a)**2)
    k2 = v*r.C/1000*sin(radians(84.146))/(1+q)
    info = dict(period=orbit.period,loss=orbit.rate(),masses_s=[orbit.m1,orbit.m2],
                log_g=g,velocity=[q*k2,k2])
    if case==GROUPS["inverse"][0]:
        p, = points
        # The central shape itself witnesses the required two-error intersection.
        return [g],abs(g-p["observed"])<=2*p["observed_se"],info
    values = [k*sin(tau*j/12)/1.20 for k in (-q*k2,k2*(1-.68*float(wd.R2)*(1+q)))
              for j in range(6)]
    good = [p["setting"] for p,x in zip(points,values,strict=True)
            if p["acceptance_lower"]<=x<=p["acceptance_upper"]]
    return values,len(good)==12,dict(info,components=good)


def spin(case,row):
    p, = row["comparison"]["points"]
    limit = 1.96*p["observed_se"]
    if case=="gpb-geodetic-drift":
        x = transport.rate(gamma=F(r.weak()[2]))
    elif case=="gpb-frame-dragging":
        x = float(sum(recoil.spin_drift(1000*recoil.MEAN_AXIS,current()))/2)
    else:
        data, = recoil.rows(recoil.DATA/"combined_nodes.csv")
        sat = recoil.rows(recoil.DATA/"satellite_orbits.csv")
        x = sum(float(sum(recoil.node(z["semimajor_axis_m"],z["eccentricity"],current(),data["days"]))/2)
                for z in sat)
        limit += row["systematic_budget_mas"]
    return [x],abs(x-p["observed"])<=limit,dict(tolerance=limit,current=float(current()))


def waveform():
    # The donor quadratures were reduced at light speed for both spatial shears.
    if world.Frame(0).speed!=1 or current()!=4:
        raise ValueError("rephase the detector data")
    d = network.archive()
    sky = network.sky_basis(d["ra"],d["dec"],d["gmst"])
    weights = network.donor_weights([network.antenna(d["stations"][s],sky)[:2] for s in network.SITES])
    event = network.as_complex(d["event"]["scores"])
    noise = [network.as_complex(x["scores"]) for x in d["controls"]]
    a = network.noise_analysis(event,noise,weights)
    donors = [x-network.covariance(group)[1] for x,group in zip(event,zip(*noise))][1:]
    return network.components(network.dot(weights,donors)),a["noise_squared_distance"]<=a["threshold"],dict(
        distance=a["noise_squared_distance"],threshold=a["threshold"],windows=len(noise),weights=list(weights))


def motion(points):
    values = []
    controls = []
    gain = r.weak()[0]
    kinetic = -2**81*world.Frame(0).shift_from(world.Frame(0),beta=2.**-40)
    for z in r.simulator.rows(observations.DATA.parent/"results/velocities.csv"):
        if z["date"]>="2018":
            values.append(float(z["clock_free_term_on_exchange_orbit_km_s"])+r.C/2000*(
                          gain*float(z["load"])+kinetic*float(z["speed_squared_over_c2"])))
            controls.append(float(z["control_km_s"]))
    def rms(x):
        return r.simulator.rms([a-p["observed"] for a,p in zip(x,points,strict=True)])
    return values,rms(values)<rms(controls),dict(rms=rms(values),control=rms(controls))


def read(case,row):
    pts = row["comparison"]["points"]
    if case in GROUPS["inverse"]:
        return keck(case,pts)
    if case in GROUPS["wave"]:
        return waveform()
    if case in GROUPS["spin"]:
        return spin(case,row)
    if case in GROUPS["spectrum"]:
        return motion(pts)
    if case in GROUPS["fall"]:
        if case=="j0337-ratio-exchange":
            y = 1.e6*fall()
            return [abs(y)]*len(pts),all(abs(y)<=p["observed"] for p in pts),dict(
                signed=[y-p["signed_measurement_ppm"] for p in pts],closed_monopole=True)
        p, = pts
        y = 1.e13*fall()
        n = 3 if case=="earth-moon-differential-fall" else 2
        return [y],abs(y-p["observed"])<=n*p["observed_se"],dict(errors=n,closed_monopole=True)
    if case in GROUPS["station"]+GROUPS["reduction"]:
        from gravity.orbits.lunar_echo.attitude import records, rotation
        if r.weak()!=(1,1,1) or current()!=4 or fall()!=0:
            raise ValueError("reintegrate the coupled trajectories")
        # These are sealed forward integrations. Calibration, torques, station
        # corrections and time transfer are inherited, including the retrospective arc.
        out = {"lunar-axis-apache":records.apache,"lunar-axis-grasse":records.grasse,
               "lunar-combined-rotation":rotation.report}[case]()
        rms = out["metrics"]["equal_night_rms_m"]
        return [p["hajduch"] for p in out["comparison"]["points"]],rms<=.10,dict(
            rms=rms,archive=True,retrospective=case=="lunar-combined-rotation")
    if case=="vlba-solar-shell-work":
        response = sum((r.weak()[0],r.weak()[2]))/2-1
        values = [response*v["D"] for v in radio.radio_result()["positions"]]
        chi = sum(((x-p["observed"])/p["observed_se"])**2 for x,p in zip(values,pts,strict=True))
        return values,chi<=31.411,dict(chi2=chi)
    if case=="solar-mass-loss-messenger":
        data = solar.solar_result()["rates"][case]
        u = float(solar.GEOMETRIC_MASS/solar.AU)
        f = world.Frame(2*u/(1-u+sqrt(1-2*u)))
        y = -sum(data[k] for k in ("photon","neutrino","wind"))*f.clock()**2
        p, = pts
        return [y],abs(y-p["observed"])<=1.96*p["observed_se"],dict(lapse=f.clock())
    if case=="j0737-two-orbits":
        x = projected(b.AXES)
        values = list(map(projected,b.double_endpoints()))
    elif case=="j0348-geometric-parallax":
        z,values = parallax()
        x = z["parallax_mas"]
    elif case=="j0348-shapiro-inclination":
        x = shapiro(inc.MASSES[0],inc.RATIO,inc.MASS_FUNCTION)
        values = [shapiro(.172+i*.006,inc.RATIO+j*2*inc.RATIO_SD,inc.MASS_FUNCTION+k*2*inc.F_SD)
                  for i,j,k in product((-1,1),repeat=3)]
    else:
        raise ValueError(case)
    lo,hi = r.measured_band(row)
    return [x],min(values)<=hi and max(values)>=lo,dict(
        range=[min(values),max(values)],band=[lo,hi],samples=len(values))
