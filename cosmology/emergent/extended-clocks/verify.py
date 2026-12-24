"""Replay the clock article with Python 3.10+ and its standard library."""
from argparse import ArgumentParser
import cmath
from hashlib import sha256
import json
from math import cos, cosh, sinh, fsum, hypot, pi, sin, sqrt, tan, tanh, isclose
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCES = ("slow_history_results", "moment_response_results", "clock_directions_results",
           "clock_path_order_results", "moment_tangent_results", "spatial_history_results",
           "scale_complete", "scale_complete_check")


def extract(area):
    blobs = {k+".json": (area/(k+".json")).read_bytes() for k in SOURCES}
    slow, moment, direct, paths, force, spatial, joint, audit = map(json.loads, blobs.values())
    if any(x["flags"] for x in (slow, moment, direct, paths, force, spatial, audit)):
        raise ValueError("Check original study flags")
    if joint["flags"] != audit["original_flags"] or audit["scope"] != "full":
        raise ValueError("Check the corrected replay validator")
    lag = []
    for s in (1, 2, 4, 8, 16, 32, 64):
        v = slow["rows"][f"full_{s}_96"]
        lag.append([s, v["forecast"], v["ppm"], v["cycle"], 1e6*v["fixed"]["clock14"]])
    widths = []
    for s in (1, 2, 4, 8, 16, 32):
        v = spatial["summary"][str(s)]["96"]
        widths.append([s,v["target"],v["ppm"],v["cycle38"]])
    m = moment["spectra"]
    def uniform(name):
        return [m[name+"_384"][k]["uniform"]["delta"] for k in ("0.0025","0.00125")]
    d = direct["panels"]
    pairs = [uniform("base"), uniform("matched"),
             [d["matched_384"][k]["target"]["delta"] for k in ("0.02","0.01")]]
    for name in ("two","four"):
        pairs.append([paths["panels"][name][k]["value"] for k in ("0.0075","0.00375")])
    scales = {}
    for pair in ("B","C"):
        for s in ("16","32","64","128"):
            x = joint["series"][pair][s]["base"]
            scales[pair+s] = dict(ppm=x["ppm"], rms=x["rms"], radar=x["echo"]["radar"],
                                  growth=x["echo"]["growth"])
    return dict(sha256={k:sha256(v).hexdigest() for k,v in blobs.items()},
                original_flags=joint["flags"],recheck_flags=audit["flags"],
                slowdown_columns=["stretch","expected_ppm","peak_ppm","cycle","mapped_ppm"],
                slowdown=lag,spatial_columns=["stretch","expected_ppm","peak_ppm","cycle38_ppm"],
                spatial=widths, steps=pairs, coefficients=m["base_384"]["0.001"]["coeff"],
                crossing=d["cross_384"]["0.570295894584"],
                mechanics={tag:force["pairs"][tag] for tag in ("bareB","bareC")},
                replay=scales)


def B(a):
    return (pi*pi/3-a*a)/(8*sin(a)**2)


def K(a):
    return -B(a)-a/(2*sin(2*a))


def match():
    lo,hi = 1.1,1.5
    for _ in range(60):
        a = (lo+hi)/2
        if K(a)>K(.60):
            lo = a
        else:
            hi = a
    return (lo+hi)/2


def density(a,x):
    return 4*sin(a)**2/(cosh(2*x*sin(a))+cos(a))


def integral(a):
    # Direct complex profiles. Even integrals on [-48,48] by Simpson's rule.
    n = 4096
    dx = 48/n
    def terms(i):
        x = i*dx
        u = sin(a)/cmath.cosh(x*sin(a)-.5j*a)
        v = u.conjugate()
        j = 2*(u.conjugate()*v).real
        weight = (1 if i in (0,n) else 4 if i%2 else 2)*2*dx/3
        return [weight*f for f in (2*abs(u)**2, j, j*x*x, j*cosh(x/64))]
    return [fsum(col) for col in zip(*(terms(i) for i in range(n+1)))]


def check(d):
    def close(x,y,tol=1.e-10):
        if not isclose(x,y,abs_tol=tol,rel_tol=0.):
            raise ValueError((x,y,tol))
    b = match()
    close(b,1.29877495383753,1e-13)
    close(K(b),K(.60),1e-13)
    print("Matched angle",b)
    weights = []
    for a in (.6,.85,1.29877495384):
        q,s,i2,force = integral(a)
        E = 4*sin(a)
        close(q,4*a)
        close(s,E)
        close(i2,(pi*pi/3-a*a)/sin(a))
        close(i2/(2*E),B(a))
        h = 2.e-5
        derivative = (integral(a+h)[2]-integral(a-h)[2])/(16*h*cos(a))
        close(derivative,K(a),2.e-8)
        weights.append(force/E)
        print(f"a={a:.11f}   K={K(a):+.10f}   B={B(a):.10f}   R64={force/E:.11f}")
    for i,angle in enumerate((.85,1.29877495384),1):
        p = d["mechanics"]["bare"+("B" if i==1 else "C")]
        close(p["leading64"],(B(angle)-B(.6))/64**2)
        close(p["finite64"],weights[i]-weights[0])
    contrast = (weights[2]-weights[0])/(weights[1]-weights[0])
    print(f"Full mechanical difference increases by {(contrast-1)*100:.3f}%")
    coeff = d["coefficients"]
    close(K(.85)-K(.6),coeff["temporal2"],3e-13)
    close(K(.6)-K(.85),coeff["spatial2"],3e-13)
    close(d["crossing"]["root"],.570295894584,1e-12)
    def susceptibility(a,k):
        z=k/(2*sin(a))
        S=2*pi*k*cosh(a*z)/sinh(pi*z)
        return S*z*((1-a/tan(a))*tanh(a*z)+pi/tan(a)/tanh(pi*z))/(4*cos(a))
    for a in (.6,.85):
        close(susceptibility(a,d["crossing"]["root"]),d["crossing"]["common"],2e-12)
    ratios = [float(x)/float(y) for x,y in d["steps"]]
    for v,target in zip(ratios,(4,16,64,256,1024)):
        close(v/target,1,.003)
    print("Halving factors", "  ".join(f"{r:.5f}" for r in ratios))
    close(d["slowdown"][-1][2],-194.46,.005)
    close(d["spatial"][1][3],10.043,.001)
    for k,item in d["replay"].items():
        v = item["ppm"]
        close(sqrt(fsum(x*x for x in v)/len(v)),item["rms"],1e-9)
        radar = item["radar"]
        close(radar[-1]/radar[0]-1,item["growth"],1e-11)
        if k.startswith("B"):
            print(f"{k[1:]}x   RMS {item['rms']:.8f} ppm   radar {100*item['growth']:.8f}%")
    def residual(s):
        return [16*y-x for x,y in zip(d["replay"]["C"+str(s)]["ppm"],
                                        d["replay"]["C"+str(2*s)]["ppm"])]
    x,y = residual(16),residual(32)
    ratio = hypot(*x)/hypot(*y)
    cosine = fsum(a*b for a,b in zip(x,y))/(hypot(*x)*hypot(*y))
    close(ratio,7.991,.001)
    close(cosine,-.0452,.0002)
    print(f"Matched histories   ratio {ratio:.5f}   cosine {cosine:.6f}")
    print("PASS   Profile quadrature and archived comparisons. No evolution was rerun.")


if __name__=="__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--source",type=Path,help="Also extract and compare the eight original JSON reports")
    args = ap.parse_args()
    readings = json.loads((HERE/"readings.json").read_text(encoding="utf-8"))
    if args.source and extract(args.source)!=readings:
        raise ValueError("Original reports differ from readings.json")
    check(readings)
