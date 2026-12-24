"""Numerical probes of profile dilation. No interval claims. Requires NumPy and SciPy."""
import json
from pathlib import Path


def probe(row):
    # Independent floating estimate. Search over positions on the exiting
    # side, then challenge the pair of orientations using arbitrary ratios.
    from scipy.optimize import brentq, minimize_scalar
    import numpy as np
    a,h,s = row["a"],row["h"],row["shift"]
    c,k = np.tan(a/2),np.sin(a)*np.cosh(h)
    def W(x):
        return 5/3*(np.arctan(c*np.tanh(k*(x+12)))-np.arctan(c*np.tanh(k*(x-12))))
    def rate(t):
        def error(l):
            def objective(r):
                return W(t+np.exp(l)*(r-t))-W(r)
            return -minimize_scalar(objective,bounds=(max(t,0.),36.),method="bounded",
                                    options={"xatol":1e-10}).fun-.02
        return float(1/brentq(error,1e-6,.5))
    plus,minus,aligned = (rate(t) for t in (s,-s,0.))
    x = np.linspace(0,23,4097)
    def contrast(l):
        return float(np.max(abs(W(s+x)-W(s-np.exp(l)*x))))
    fit = minimize_scalar(contrast,bounds=(-2.,3.),method="bounded")
    return dict(j=row["j"],slower=minus,faster=plus,aligned=aligned,
                origin=plus+minus,ratio=(plus+minus)/aligned,cross=fit.fun,
                minimizing_ratio=float(np.exp(fit.x)))


if __name__ == "__main__":
    forecasts = json.loads((Path(__file__).parent/"data/outgoing.json").read_text())["rows"]
    print(json.dumps(dict(rows=[probe(r) for r in forecasts if 13 < r["j"] < 15]), indent=2))
