"""Give a resting exchange external momentum, paying for every step of the drive."""
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import motion as m

GRID = dict(law=m.D,angle=m.ANGLES,driver=["fast","ramp4","ramp8","ramp16","ramp48","flat48"],
            trip=["back"],resolution=["16","32","64"])


def archive():
    return dict(release=sha(Path(__file__)),motion=sha(Path(m.__file__)))


def impulse(a,s,d):
    g = np.hypot(1.,s)
    scale = 1+2*d*s*s
    alpha = scale*a
    # d/dx of the two shape phases contributes an extra g from their argument.
    return float(4*a*s*np.cos(alpha)+4*(s+4*d*s*g*g/scale)*(np.sin(alpha)-alpha*np.cos(alpha))/scale)


def band(x,z):
    # Energy split of the *linearized* equations in a smooth exterior window.
    h = x[1]-x[0]
    k = np.fft.fftfreq(len(x),h)*2*np.pi
    r,l = np.fft.fft(z,axis=1,norm="ortho")
    omega = np.sqrt(1+k*k)
    total = omega*(abs(r)**2+abs(l)**2)
    signed = k*(abs(r)**2-abs(l)**2)+2*(r.conj()*l).real
    return dict(positive=float(.5*h*np.sum(total+signed)),negative=float(.5*h*np.sum(signed-total)))


def centre(x,z):
    rho = np.sum(abs(z)**2,axis=0)
    return float(np.sum(x*rho*rho)/np.sum(rho*rho))


def run(law,angle,driver,trip,resolution,coast=28):
    a,d,n = float(angle),m.fraction(law),int(resolution)
    time = int(driver[4:]) if driver!="fast" else 0
    span = time+coast if trip=="out" else 3*time+3*coast
    x = m.grid(n,span+50)
    start = m.profile(x,a,0.,d)
    step = m.stepper(n,d)
    z = start.copy()
    p = impulse(a,.4,d)
    init = m.observe(x,start,d)
    target = m.observe(x,m.profile(x,a,.4,d),d)
    if time:
        weights = np.ones(n*time)
        if driver.startswith("ramp"):
            weights = np.sin(np.pi*(np.arange(n*time)+.5)/(n*time))**2
        weights /= np.sum(weights)
    else:
        weights = [1.]
    work,total = 0.,0.
    bills,legs = [],[]
    def kick(dk):
        nonlocal work,z
        work += dk/n*np.sum(abs(z[0])**2-abs(z[1])**2)
        z *= np.exp(1j*dk*x)
    for multiple,s in ([(1,.4)] if trip=="out" else [(1,.4),(-2,-.4),(1,0.)]):
        command = multiple*p
        total += command
        for weight in weights:
            dk = command*weight/(4*a)
            if time:
                kick(dk/2)
                z = step(z)
                kick(dk/2)
            else:
                kick(dk)
        w = m.observe(x,z,d)
        bills.append(dict(work=float(work),P=w["P"],target=total,change=w["E"]-init["E"],
                          momentum=w["P"]-total,energy=w["E"]-init["E"]-float(work)))
        positions,phases,levels = [],[],[]
        for tick in range(n*coast+1):
            if tick%(n//2)==0:
                pos = centre(x,z)
                sample = m.clock(x,z,pos)
                v = np.sum(sample)
                positions.append(pos)
                phases.append(np.angle(v))
                levels.append(abs(v))
            if tick<n*coast:
                z = step(z)
        end = m.observe(x,z,d)
        dx = x-positions[-1]
        nominal = m.profile(dx,a,s,d)
        cut = 4/np.sin(a)
        window = np.clip((abs(dx)-cut)*np.sin(a)/2,0.,1.)
        tail = m.fields(z,1/n,d)
        t = np.arange(len(phases))/2
        half = len(t)//2
        rate = float(np.polyfit(t[half:],-np.unwrap(phases)[half:],1)[0])
        speed = float(np.polyfit(t[half:],positions[half:],1)[0])
        legs.append(dict(centre=positions[-1],shape=m.overlap(nominal,z),speed=speed,rate=rate,
                requested=s,signal=float(min(levels)),contrast=float(min(levels)/max(levels)),
                phase=float(phases[-1]),clock_difference=rate/np.cos(a)-float(np.sqrt(max(0.,1-speed**2))),
                tail_charge=float(np.sum(window**2*tail["Q"])/n),
                tail_energy=float(np.sum(window**2*tail["E"])/n),
                bands=band(x,z*window),E=end["E"],P=end["P"],edge=end["edge"]))
    return dict(parameters=dict(law=law,angle=angle,driver=driver,trip=trip,resolution=resolution),
        inputs=archive(),coast=coast,required=target["E"]-init["E"],impulse=p,
        work=float(work),balance=max(abs(end["E"]-init["E"]-work),max(abs(v["energy"]) for v in bills)),
        momentum_error=max(abs(end["P"]-total),max(abs(v["momentum"]) for v in bills)),
        norm=abs(end["Q"]-4*a),bills=bills,legs=legs,end=end,
        reunion=m.overlap(start,z),signed_return=float(np.vdot(start,z).real/np.vdot(start,start).real))


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
