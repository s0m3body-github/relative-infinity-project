"""Check the S7b caption using the static harmonics as internal position references."""
import json
from pathlib import Path
import numpy as np
from rip_queue.science import evidence, verdict


def wrap(x):
    return float(np.angle(np.exp(1j*x)))


def phase():
    src=json.loads(Path(__file__).with_name("depth.json").read_text())
    a,b=(src["data"]["panels"][k] for k in ("zero","half"))
    sign=a["main"]["sign"]
    if sign!=b["main"]["sign"]:
        raise ValueError("different axes")
    good=[]
    for f,g in zip(a["runs"],b["runs"],strict=True):
        if f["sign"]!=sign:
            continue
        keys=("threshold","region","pitch","sign")
        if any(f[k]!=g[k] for k in keys):
            raise ValueError("unmatched fields")
        delta=[wrap(y-x) for x,y in zip(f["phases"],g["phases"],strict=True)]
        # Short wave is twice the vertical fundamental. Compare modulo pi so
        # that a half-cell registration ambiguity cannot manufacture agreement.
        ds,dx,dd=delta
        relative=wrap(dd-.5*ds-sign*dx)
        mismatch=abs(wrap(2*(relative-np.pi)))/2
        good.append(dict(setting={k:f[k] for k in keys},raw=delta,
                         diagonal_change=relative,abs_mismatch_mod_pi=mismatch))
    return dict(map_receipt=src["sha256"],main=next(r for r in good if r["setting"]["pitch"]==197
                and r["setting"]["threshold"]==15 and r["setting"]["region"]=="all"),
                expected_harmonic_magnitude=np.pi,
                mismatch_range=[min(r["abs_mismatch_mod_pi"] for r in good),
                                max(r["abs_mismatch_mod_pi"] for r in good)],runs=good)


if __name__=="__main__":
    evidence("phase",phase())
    verdict("diagnostic")
