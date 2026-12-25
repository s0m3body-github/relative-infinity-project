"""One-copy oscillator experiment with a defined relative phase reference."""
import sys
import numpy as np
from . import aperture,bridge,local


def trial(part):
    case,idx,method = part.split("_")
    def init(x,name):
        u,v,f,pi,q,s = local.prepare(x,"p0")
        c = bridge.coeff(2*int(idx))[:,None]
        q *= {"small":.25,"double":.5}.get(case,3.)/3
        return c*u[:1],c*v[:1],f,pi,q,s
    cfg = dict(initializer=init,coupling=0. if case=="null" else 1/3,
               orientation=-1 if case=="reverse" else 1)
    return aperture.keep(local.trial("p0_"+aperture.METHODS[method],**cfg))


def assess(rows):
    assert len(rows)==75
    flags = [k for k,r in rows.items() if k.endswith("_fine") and r["invalid"]]
    clocks = [k for k,r in rows.items() if k.endswith("_fine") and r["tap"]]
    data,err = {},{}
    for name in sorted({k.rsplit("_",1)[0] for k in rows}):
        z = np.array([rows[name+"_"+m]["signals"] for m in aperture.METHODS])
        data[name] = z[:,:,:3]
        err[name] = float(4*abs(z[1:,:,:2]-z[0,:,:2]).max()+1e-10)

    def compare(i,j):
        z = data[i][0,:,0:2]-data[j][0,:,0:2]
        u = err[i]+err[j]
        t,k = np.unravel_index(abs(z[16:]).argmax(),z[16:].shape)
        gap = float(abs(z[t+16,k]))
        qualifying = np.flatnonzero(abs(z[16:]).max(axis=1)-u>2e-6)
        return dict(gap=gap,low=gap-u,high=gap+u,signed=float(z[t+16,k]),time=float((t+16)/8),
                    channel="qs"[k],first=float((qualifying[0]+16)/8) if qualifying.size else None)
    pairs = {f"{i}_{j}":compare("ref_"+str(i),"ref_"+str(j))
             for i in range(16) for j in range(i+1,16)}
    predicted = {str(i):pairs[f"{i}_{16-i}"] for i in range(1,8)}
    for i in (2,6):
        predicted["null_"+str(i)] = compare("null_"+str(i),"null_"+str(16-i))
    flags.extend(k for k,r in predicted.items() if r["low"]<=2e-6)
    same = {a:float(abs(data[a]-data[b]).max()) for a,b in (
            ("reverse_12","ref_4"),("null_2","null_6"),("null_10","null_14"))}
    flags.extend(k for k,v in same.items() if v>=1e-8)
    x,y = [compare(key+"_4",key+"_12") for key in ("small","double")]
    ratio = [y["low"]/x["high"],y["high"]/x["low"]] if x["low"]>0 else None
    if not ratio or ratio[0]<=1.8 or ratio[1]>=2.2:
        flags.append("ratio")
    return dict(flags=flags,invalid_clocks=clocks,symmetry=same,small=x,double=y,ratio=ratio,
                conjugate=predicted,pairs=pairs,weakest=min(pairs,key=lambda k:pairs[k]["low"]),
                ambiguous=[k for k,v in pairs.items() if v["low"]<=2e-6],
                traces={k:z[0].tolist() for k,z in data.items()},allowances=err)


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        aperture.summary("selective",("selective.py","selective_fd.py","bridge.py","test_selective.py",
            "selective-forecast.md","public_selective_push.json"),{},assess)
