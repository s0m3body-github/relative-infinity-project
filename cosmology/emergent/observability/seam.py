"""Decompose the failed instantaneous operator comparison without changing the model."""
import unittest
import numpy as np
from rip_queue.science import verdict, evidence
from . import local,selective_fd


def compare(width,n,case):
    x = np.arange(-n*width,n*width)/n
    y = local.prepare(x,case)
    y[2][:] = .25
    f = local.Fourier(x.size,n,selective=True)
    a = (.5,1.,1.5,1.,1/3)
    b = (0.,*a[1:])
    def diff(args):
        return [r-s for r,s in zip(f.rhs(y,*args),selective_fd.rhs(y,n,*args))]
    on,off = diff(a),diff(b)
    def bound(values):
        return [float(np.max(abs(v))) for v in values]
    return dict(width=width,n=n,case=case,old=bound([v[...,4:-4] for v in on]),
                interior=bound([v[...,abs(x)<=4] for v in on]),
                no_drive=bound([v[...,4:-4] for v in off]),
                isolated=bound([r-s for r,s in zip(on,off)]))


if __name__=="__main__":
    samples = [compare(w,n,c) for w in (8,16,24,32) for n in (64,128) for c in ("plus","minus")]
    mods = ["selective","local","challenge","grid","vector","pulse","threshold"]
    suite = unittest.defaultTestLoader.loadTestsFromNames([__package__+".test_"+k for k in mods])
    check = unittest.TextTestRunner(verbosity=2).run(suite)
    flags = [i for i,r in enumerate(samples) if max(r["isolated"])>=2e-8 or
             (r["width"]>=24 and max(r["interior"])>=2e-8)]
    if not check.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(flags=flags,tests=check.testsRun,samples=samples,
                             failures=[str(v[0]) for v in check.errors+check.failures]))
    verdict("gap" if flags else "diagnostic")
