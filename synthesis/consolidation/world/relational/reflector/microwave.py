"""Frozen Hoi comparisons, including a fit restricted to one weak magnitude curve."""
from math import expm1, pi, sqrt
from contextlib import redirect_stdout
from io import StringIO
import json

import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares

from simulator import hoi
from .batch import HERE, run, tests

MODELS = ("linear","saturated","weak")
PARTS = (*hoi.CASES, *(f"p{-p}" for p in hoi.POWERS), "correlations","sensitivity","tests")
FILES = [HERE/name for name in ("hoi-protocol.md","hoi-push.json","hoi-fig1c.csv","hoi-fig2.csv")]
FILES += ["simulator/"+name+".py" for name in ("hoi","test_hoi","evidence","comparison","__main__")]


def restricted():
    f,y = np.array(hoi.spectral_data("magnitude",-141)).T

    def residual(line):
        f0,g,d = line
        return abs(1-(g/2)/(g/2+d+1j*(f-f0)))-y

    fit = least_squares(residual, x0=(7100.,60.,10.), bounds=((6900.,.01,0.),(7300.,500.,500.)),
                        xtol=1.e-13,ftol=1.e-13,gtol=1.e-13)
    if not fit.success:
        raise ArithmeticError(fit.message)
    return fit.x.tolist()


def summary(signed,limit):
    x = float(np.sqrt(np.mean(np.square(signed))))
    return dict(rms=x,mean=float(np.mean(signed)),max_abs=max(map(abs,signed)),inside=x<limit)


def transfer(dbm):
    results = {}
    for kind,line in (("printed",hoi.OTHER),("weak_only",restricted())):
        records = {}
        for channel in ("magnitude","phase"):
            sweep = hoi.sweep(channel,dbm,line)
            limit = .05 if channel=="magnitude" else 3.
            stats = {method:summary([z[j]-z[1] for z in sweep],limit)
                     for j,method in enumerate(MODELS,2)}
            records[channel] = dict(stats=stats, readings=[
                [f,v,a-v,b-v,c-v] for f,v,a,b,c in sweep])
        results[kind] = dict(line=line,channels=records,incident_photons=hoi.photons(dbm,line))
    return dict(dbm=dbm,calibrations=results,columns=["MHz","observed","linear residual",
                "saturated residual","weak resonant approximation residual"],flags=[])


def matrix_filter(n, transmit, thermal):
    """Solve all 36 stationary moment entries at once, then exponentiate the conditional evolution."""
    lower = np.array([[0.,1.],[0.,0.]])
    eye = np.eye(2)
    a = sqrt(n/(2*pi))
    op = lower/sqrt(2)+(a*eye if transmit else 0.)
    source = a*(lower-lower.T)/sqrt(2)
    jumps = [lower*sqrt(1+thermal),lower.T*sqrt(thermal),np.diag([1.,-1.])*sqrt(.5/41)]

    def liouville(z):
        result = source@z-z@source
        for c in jumps:
            cc = c.T@c
            result += c@z@c.T - (cc@z+z@cc)/2
        return result

    poles = [(i,j) for i in range(3) for j in range(3)]
    def multiply(vector):
        moments = vector.reshape(3,3,2,2)
        out = []
        alpha = 55/82
        for i,j in poles:
            x = moments[i,j]
            value = liouville(x)-alpha*(i+j)*x
            if i:
                value += alpha*i*moments[i-1,j]@op.T
            if j:
                value += alpha*j*op@moments[i,j-1]
            out.append(value)
        return np.ravel(out)
    matrix = np.array([multiply(col) for col in np.eye(36)]).T
    fixed = matrix.copy()
    fixed[0] = 0
    fixed[0,[0,3]] = 1
    rho = np.linalg.solve(fixed,np.eye(36)[0]).reshape(3,3,2,2)
    rho0 = np.zeros_like(rho)
    rho0[:2,:2] = rho[1:,1:]
    evolved = (expm(matrix*.01*2*pi*41)@rho0.ravel()).reshape(3,3,2,2)
    return float((np.trace(rho[2,2])+2*np.trace(evolved[1,1]))/(3*np.trace(rho[1,1])**2))


def correlations():
    rows = []
    flags = []
    for temp in (0.,.05):
        thermal = 0 if not temp else 1/expm1(hoi.H*5.12e9/(1.380649e-23*temp))
        for channel,n,t,obs,err in (("reflected",.4,False,.51,.05),("transmitted",.8,True,2.31,.09)):
            z = hoi.correlator(n,t,thermal=thermal)
            difference = matrix_filter(n,t,thermal)-z["jitter"]
            if abs(difference)>1.e-9:
                flags.append([temp,channel,"matrix comparison"])
            rows.append(dict(channel=channel,N=n,temperature_K=temp,thermal=thermal,**z,
                             observed=obs,error=err,signed=z["jitter"]-obs,z=(z["jitter"]-obs)/err,
                             linear_z=(1-obs)/err,matrix_difference=difference))
    return dict(rows=rows,flags=flags)


def sensitivity():
    output = {}
    for kind in ("printed","SI"):
        rows = []
        for p,t in hoi.power_data():
            n = 10**((p+128)/10) if kind=="printed" else hoi.photons(p,hoi.FIRST)
            z = hoi.scattering(5120.,hoi.FIRST,n)
            rows.append(dict(dbm=p,observed=t,N=n,excited_population=z["population"],
                             linear_delta=abs(z["linear"])**2-t,saturated_delta=abs(z["saturated"])**2-t))
        scores = {}
        for model in ("linear","saturated"):
            x = [r[model+"_delta"] for r in rows]
            scores[model] = dict(primary=summary(x,.05),
                    with_plot_allowance=summary([max(abs(v)-.02,0.) for v in x],.05))
        output[kind] = dict(points=rows,scores=scores)
    return dict(results=output,T1_ns=1.e3/(2*pi*41),T2_ns=1.e3/(2*pi*21.5),flags=[])


def evaluate(part):
    if part=="tests":
        return tests("simulator.test_hoi","simulator.test_reflector","simulator.test_relational")
    if part=="sensitivity":
        return sensitivity()
    if part=="correlations":
        return correlations()
    if part in hoi.CASES:
        from simulator.__main__ import main
        import sys
        reports = []
        for prep in ("ideal","stage-survival"):
            with redirect_stdout(StringIO()) as capture:
                before = sys.argv
                try:
                    sys.argv = ["simulator","check","--preparation",prep,"--case",part,"--json"]
                    status = main()
                finally:
                    sys.argv = before
            report, = json.loads(capture.getvalue())["cases"]
            if status != int(report["status"]!="PASS"):
                raise ValueError("exit status")
            reports.append(report)
        return dict(report=reports[0],flags=[] if reports[0]==reports[1] else ["preparation changed"])
    return transfer(-int(part[1:]))


def review(rows):
    decisions = {p:[rows[p]["report"]["status"],rows[p]["report"]["standard"]["status"]]
                 for p in hoi.CASES}
    table = {}
    for cal in ("printed","weak_only"):
        table[cal] = {str(dbm):{ch:[z["stats"][model]["rms"] for model in MODELS]
            for ch,z in rows[f"p{-dbm}"]["calibrations"][cal]["channels"].items()}
            for dbm in hoi.POWERS}
    fits = [rows[f"p{-dbm}"]["calibrations"]["weak_only"]["line"] for dbm in hoi.POWERS]
    delta = float(np.max(np.ptp(fits,axis=0)))
    return dict(decisions=decisions,transfer_rms=table,models=MODELS,
                restricted=fits[0],fit_spread=delta,flags=[] if delta<1.e-5 else ["fit reproducibility"])


if __name__ == "__main__":
    run("mirror-hoi", PARTS, FILES, evaluate, review)
