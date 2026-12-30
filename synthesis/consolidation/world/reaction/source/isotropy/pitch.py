"""How fine must each link rule be? Its own dispersion against published propagation limits."""
import json
from math import log, pi, sqrt
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import modes as m

HERE = m.w.HERE
NAMES = {"":"world-pitch-run","magic":"world-pitch-magic-run"}
GRIDS = {k:dict(part=json.loads((HERE.parents[5]/f"rip_queue/recipes/{v}.json").read_bytes())
                ["parameters"]["part"]["choices"]) for k,v in NAMES.items()}
ZONE = 96
LIMITS = json.loads((HERE/"pitch_limits.json").read_bytes())
SOURCES = {k:sha(HERE/k) for k in ("pitch.py","pitch_limits.json","modes.py","witness_results.json")}
KAPPA = (.4,.2,.1,.05,.025,.0125)
FLOOR = 1.e-11
HBARC,C,PLANCK = 1.973269804e-7,299792458.,1.616255e-35  # eV m, m/s, m
DIRECTIONS,ORIENTATIONS,TURN = 20000,400,64


def omega(model,a,k):
    """Angular frequency times the pitch for wave vectors k in inverse pitches."""
    x,y,z = (4*np.sin(k[...,i]/2)**2 for i in range(3))
    s = sum(u*m.filter_axis(model,u,v,w)**2 for u,v,w in ((x,y,z),(y,x,z),(z,x,y)))
    if np.min(s)<0:
        raise ArithmeticError("negative symbol")
    root = np.sqrt(s)
    if a is None:
        return root
    if np.max(root)>=2*a:
        raise ArithmeticError("unstable step")
    return 2*a*np.arcsin(root/(2*a))


def sphere(count):
    j = np.arange(count)+.5
    z = 1-2*j/count
    phi = pi*(3-sqrt(5))*j
    r = np.sqrt(1-z*z)
    return np.stack((r*np.cos(phi),r*np.sin(phi),z),axis=1)


def leading(values):
    """Exponent and coefficient from the two smallest wave numbers above the floor."""
    usable = [j for j,v in enumerate(values) if abs(v)>=FLOOR]
    pairs = [j for j in usable if j+1 in usable and values[j]*values[j+1]>0]
    if not pairs:
        return None
    j = pairs[-1]
    local = log(values[j]/values[j+1])/log(KAPPA[j]/KAPPA[j+1])
    p = round(local)
    return dict(local_order=local,order=p,coefficient=values[j+1]/KAPPA[j+1]**p,at=KAPPA[j+1],
                settled=abs(local-p)<.1 and p>0)


def rotations(count):
    rng = np.random.default_rng(20261230)
    q = rng.normal(size=(count,4))
    q /= np.linalg.norm(q,axis=1)[:,None]
    a,b,c,d = q.T
    return np.stack([np.stack([a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c)],1),
                     np.stack([2*(b*c+a*d),a*a-b*b+c*c-d*d,2*(c*d-a*b)],1),
                     np.stack([2*(b*d-a*c),2*(c*d+a*b),a*a-b*b-c*c+d*d],1)],1)


def magic(model,dirs):
    """Time step whose own error cancels the mean second-order lag, with the stability margin."""
    kappa = 1.e-3
    def lag(a):
        return float((omega(model,a,kappa*dirs)/kappa-1).mean())
    lo,hi = .2,8.
    if not lag(lo)>0>lag(hi):
        return None,None
    for _ in range(80):
        mid = (lo+hi)/2
        lo,hi = (mid,hi) if lag(mid)>0 else (lo,mid)
    a = (lo+hi)/2
    g = pi*np.arange(ZONE+1)/ZONE
    k = np.stack(np.meshgrid(g,g,g,indexing="ij"),axis=-1)
    top = float(omega(model,None,k).max())
    return a,dict(largest_root=top,limit=2*a,stable=top<2*a,largest_stable_step_per_pitch=2/top)


def run(part):
    model,step = part.split("-")
    dirs = sphere(DIRECTIONS)
    stability = None
    if step=="magic":
        a,stability = magic(model,dirs)
        if a is None:
            return dict(step_per_pitch=None,stability=None,isotropic=None,anisotropic=None,
                        turntable=None,long_wave_speed_error=0.,kappa=KAPPA,mean=[],spread=[],axes={})
    else:
        a = None if step=="continuous" else m.clock(model,step)
    axes = {k:np.array(v)/sqrt(sum(x*x for x in v)) for k,v in
            dict(edge=(1.,0,0),face=(1.,1,0),body=(1.,1,1)).items()}
    mean,spread,special = [],[],{k:[] for k in axes}
    for kappa in KAPPA:
        d = omega(model,a,kappa*dirs)/kappa-1
        mean.append(float(d.mean()))
        spread.append(float(d.max()-d.min()))
        for k,v in axes.items():
            special[k].append(float(omega(model,a,kappa*v)/kappa-1))
    iso,aniso = leading(mean),leading(spread)
    # Two orthogonal horizontal arms turning about a vertical axis, in random lattice orientations.
    turn = None
    if aniso:
        kappa = aniso["at"]
        phi = 2*pi*np.arange(TURN)/TURN
        arm = np.stack((np.cos(phi),np.sin(phi),0*phi),1)
        other = np.stack((-np.sin(phi),np.cos(phi),0*phi),1)
        R = rotations(ORIENTATIONS)
        signal = (omega(model,a,kappa*np.einsum("oij,tj->oti",R,arm))
                  -omega(model,a,kappa*np.einsum("oij,tj->oti",R,other)))/kappa**(1+aniso["order"])
        f = np.fft.rfft(signal,axis=1)/TURN
        second,fourth = 2*abs(f[:,2]),2*abs(f[:,4])
        turn = dict(second_harmonic=dict(median=float(np.median(second)),low=float(np.quantile(second,.05)),
                                         high=float(second.max())),
                    fourth_harmonic_median=float(np.median(fourth)),
                    axis_aligned_second=float(2*abs(np.fft.rfft(
                        omega(model,a,kappa*arm)-omega(model,a,kappa*other))[2])/TURN/kappa**(1+aniso["order"])))
    return dict(step_per_pitch=None if a is None else 1/a,kappa=KAPPA,mean=mean,spread=spread,
                axes=special,isotropic=iso,anisotropic=aniso,turntable=turn,stability=stability,
                long_wave_speed_error=mean[-1])


def distance(z,n,steps=20000):
    """Integral of (1+z)^n/H in seconds for the flat cosmology printed by LHAASO."""
    c = LIMITS["lhaaso"]
    h0 = c["H0_km_s_Mpc"]*1000/3.0856775814913673e22
    x = (np.arange(steps)+.5)*z/steps
    return float(np.sum((1+x)**n/np.sqrt(c["Omega_m"]*(1+x)**3+1-c["Omega_m"]))*z/steps/h0)


def bounds(row):
    out = {}
    iso,ani,turn = row["isotropic"],row["anisotropic"],row["turntable"]
    if ani and ani["settled"] and turn and turn["second_harmonic"]["median"]>0:
        for name in ("herrmann","nagel"):
            x = LIMITS[name]
            for tag in ("median","low"):
                out[f"{name}-{tag}"] = (x["wavelength_m"]/(2*pi)
                    *(x["limit"]/turn["second_harmonic"][tag])**(1/ani["order"]) if turn["second_harmonic"][tag]>0 else None)
    if iso and iso["settled"]:
        p,A = iso["order"],iso["coefficient"]
        group = (p+1)*abs(A)
        x = LIMITS["gw170817"]
        edge = x["upper"] if A>0 else -x["lower"]
        out["gw170817"] = C/(2*pi*x["assumed_frequency_Hz"])*(edge/group)**(1/p)
        y = LIMITS["lhaaso"]
        low,high = y["E_low_eV"],y["E_high_eV"]
        if p==1:
            out["lhaaso-linear"] = HBARC/(y["E_QG1_superluminal_eV"] if A>0 else y["E_QG1_subluminal_eV"])/group
        scale = y["E_QG2_superluminal_eV"] if A>0 else y["E_QG2_subluminal_eV"]
        delay = 1.5*(high**2-low**2)/scale**2*distance(y["z"],2)
        out["lhaaso-delay-seconds"] = delay
        out["lhaaso" if p==2 else "lhaaso-rescaled"] = HBARC*(delay/(group*(high**p-low**p)*distance(y["z"],p)))**(1/p)
        if p==2:
            g = LIMITS["gwtc3"]
            out["gwtc3-A4"] = HBARC*sqrt((g["A4_positive_eV-2"] if A>0 else g["A4_negative_eV-2"])/(2*abs(A)))
    return out


def score(kind=""):
    data,ids = collect(NAMES[kind],GRIDS[kind],lambda z:z["sources"]==SOURCES)
    rows,flags = {},[]
    for (part,),r in data.items():
        z = r["row"]
        b = bounds(z)
        if abs(z["long_wave_speed_error"])>1.e-3:
            flags.append([part,"speed"])
        for k in ("isotropic","anisotropic"):
            if not z[k] or not z[k]["settled"]:
                flags.append([part,k])
        gravity = {k:v for k,v in b.items() if k in ("gw170817","gwtc3-A4") and v}
        light = {k:v for k,v in b.items() if k.split("-")[0] in ("herrmann","nagel","lhaaso") and k!="lhaaso-delay-seconds" and v}
        rows[part] = dict(stability=z.get("stability"),step_per_pitch=z["step_per_pitch"],isotropic=z["isotropic"],anisotropic=z["anisotropic"],
                          turntable=z["turntable"],axes=z["axes"],maximum_pitch_m=b,
                          tightest_gravity_m=min(gravity.values()) if gravity else None,
                          tightest_if_light_shares_the_rule_m=min(light.values()) if light else None,
                          tightest_in_planck_lengths=min(light.values())/PLANCK if light else None)
    return dict(sources=SOURCES,inputs=ids,flags=flags,limits=LIMITS,rows=rows,
                assumptions=["The integrated field is the linear gravitational field. Only the two gravitational-wave rows apply to it directly.",
                             "The photon and resonator rows assume that light propagates on the same link rule.",
                             "A rescaled photon row carries the published quadratic delay to another order using only the extreme energy bins. It is our estimate and no published limit.",
                             "The resonator rows use the median or fifth-percentile second-harmonic amplitude over 400 frozen lattice orientations. A turntable axis along a lattice axis gives none.",
                             "The 100 Hz wave frequency and the vacuum wavelength of the microwave resonator are our inputs. Neither paper prints them."])


if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1] not in NAMES:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
        verdict("diagnostic")
    else:
        z = score(sys.argv[1] if len(sys.argv)>1 else "")
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
