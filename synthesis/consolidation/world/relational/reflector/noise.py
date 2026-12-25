"""Check power conventions and noise in a selected output of the driven atom."""
from collections import Counter
import json
from math import expm1, pi, sqrt
import subprocess
import sys

import numpy as np
from scipy.linalg import expm

from simulator import hoi
from .batch import HERE, run, tests

POWER = ("printed", "rounded", "SI")
BATH = ("cold", "atom", "shared")
TRIALS = {p+"-"+b:(p,b) for p in POWER for b in BATH}
PREPS = ("ideal", "stage-survival")
FILES = [HERE/name for name in ("test_noise.py","return-push.json","noise-protocol.md",
                                 "regression.json","mirror-hoi.json")]
FILES += ["simulator/"+s+".py" for s in ("hoi","__main__","evidence")]


def cascade(n, transmit, bath, shared):
    """Stationary, normal-ordered source matrices up to two counts in the filter.

    The filter amplitude has commutator k/2. When its input is thermal,
    correlation with the source gives the commutators below. There is also
    diffusion even with no source. Frequencies use Gamma_1 as unit.
    """
    s = np.array([[0.,1.],[0.,0.]])
    a = sqrt(n/(2*pi))
    k = 55/82
    port = s/sqrt(2)
    op = port + (a*np.eye(2) if transmit else 0.)
    drive = a*(port-port.T)
    jumps = [s*sqrt(1+bath),s.T*sqrt(bath),np.diag([1.,-1.])*sqrt(.5/41)]
    noise = bath if shared else 0.

    def multiply(vector):
        moments = vector.reshape(3,3,2,2)
        out = np.empty_like(moments)
        for i,j in np.ndindex(3,3):
            x = moments[i,j]
            v = drive@x-x@drive-k*(i+j)*x
            for c in jumps:
                cc = c.T@c
                v += c@x@c.T-(cc@x+x@cc)/2
            if i:
                y = moments[i-1,j]
                v += k*i*(y@op.T+noise*(y@port.T-port.T@y))
            if j:
                y = moments[i,j-1]
                v += k*j*(op@y+noise*(port@y-y@port))
            if i*j:
                v += k*k*i*j*noise*moments[i-1,j-1]
            out[i,j] = v
        return out.ravel()

    gen = np.stack([multiply(col) for col in np.eye(36)],axis=1)
    fixed = gen.copy()
    fixed[0] = 0.
    fixed[0,[0,3]] = 1.
    rho = np.linalg.solve(fixed,np.eye(36)[0]).reshape(3,3,2,2)
    clicked = np.zeros_like(rho)
    clicked[:2,:2] = rho[1:,1:]
    delayed = (expm(gen*2*pi*41*.01)@clicked.ravel()).reshape(3,3,2,2)
    intensity = np.trace(rho[1,1])
    zero = np.trace(rho[2,2])/intensity**2
    side = np.trace(delayed[1,1])/intensity**2
    return dict(intensity=float(intensity),zero=float(zero),side=float(side),
                jitter=float((zero+2*side)/3),defect=float(np.max(abs(gen@rho.ravel()))))


def combined(prep):
    cmd = [sys.executable,"-S","-m","simulator","check","--include-supplements",
           "--preparation",prep,"--json"]
    output = subprocess.run(cmd,stdout=subprocess.PIPE,check=False)
    if output.returncode != 1:
        raise RuntimeError(f"expected retained discrepancies, got {output.returncode}")
    records = json.loads(output.stdout)["cases"]
    actual = {z["case"]:[z["status"],z["standard"]["status"]] for z in records}
    expected = {p:z[prep] for p,z in json.loads((HERE/"regression.json").read_bytes())["cases"].items()}
    expected.update(json.loads((HERE/"mirror-hoi.json").read_bytes())["audit"]["decisions"])
    return dict(counts=dict(Counter("/".join(v) for v in actual.values())), cases=len(records),
                flags=[] if len(records)==265 and actual==expected else ["combined register"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_noise")
    if part in PREPS:
        return combined(part)
    power,model = TRIALS[part]
    bath = 0. if model=="cold" else 1/expm1(hoi.H*5.12e9/(1.380649e-23*.05))
    rows = []
    for trans,dbm,nominal,obs,err in ((False,-132,.4,.51,.05),(True,-129,.8,2.31,.09)):
        n = dict(printed=nominal, rounded=10**((dbm+128)/10), SI=hoi.photons(dbm,hoi.FIRST))[power]
        z = cascade(n,trans,bath,model=="shared")
        delta = z["jitter"]-obs
        rows.append(dict(channel="transmitted" if trans else "reflected",dbm=dbm,N=n,
                         observed=obs,error=err,signed=delta,z=delta/err,**z))
    return dict(bath=bath,rows=rows,inside=all(abs(z["z"])<=2 for z in rows),
                flags=[] if all(z["defect"]<1.e-9 for z in rows) else ["stationarity"])


def review(rows):
    primary = json.loads((HERE/"mirror-hoi.json").read_bytes())["results"]["correlations"]["rows"]
    check = rows["printed-cold"]["rows"]+rows["printed-atom"]["rows"]
    err = max(abs(x["jitter"]-y["jitter"]) for x,y in zip(primary,check,strict=True))
    return dict(order=["reflected","transmitted"],primary_check=err,
                signed_errors={k:[x["z"] for x in rows[k]["rows"]] for k in TRIALS},
                inside=[k for k in TRIALS if rows[k]["inside"]],
                flags=[] if err<1.e-9 else ["primary mismatch"])


if __name__=="__main__":
    run("mirror-noise",(*TRIALS,*PREPS,"tests"),FILES,evaluate,review)
