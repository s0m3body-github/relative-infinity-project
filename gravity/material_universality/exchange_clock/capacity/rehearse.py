"""Run the finished reductions on smaller grids before the main results arrive."""
from itertools import product
import json
import unittest
from unittest.mock import patch

from rip_queue.science import evidence, verdict
from . import coupled,area,header,ledger,potential,perturb,splitphase,tagloss,adjudicate
from . import test_coupled,test_area,test_header,test_ledger,test_potential
from . import test_perturb,test_splitphase,test_tagloss


def check():
    out = {}
    def replay(x):
        return json.loads(json.dumps(x,allow_nan=False))
    for module in (coupled,area,header):
        cfg = dict(module.CONFIG,sizes=(64,256),layouts=("free",),bits=(16,),
                   offsets=(0,8),shards=1,reps=4)
        packets = [(dict(n=n,layout="free",offset=d,shard=0),
                    {"cross.json":coupled.trial(n,"free",d,0,cfg)})
                   for n,d in product(cfg["sizes"],cfg["offsets"])]
        data = replay(coupled.reduce(replay(packets),cfg))
        out[cfg["name"]] = adjudicate.fields(data)
    for module in (ledger,potential,perturb,splitphase):
        cfg = dict(module.CONFIG,sizes=(128,),masses=(150,300),bits=(24,),
                   depths=(6,12,18,22),laws=("phase",),shards=(0,))
        packets = [(dict(mrad=a,depth=d,law="phase",bits=24,shard=0),
                   {"ledger.json":ledger.trial(a,d,"phase",24,0,cfg)})
                   for a,d in product(cfg["masses"],cfg["depths"])]
        data = replay(ledger.reduce(replay(packets),cfg))
        out[cfg["name"]] = adjudicate.clocks(data)
    with patch.multiple(tagloss,SITES=(0,15,30),ANGLES=(0,15),SPIN=(0.,.04,tagloss.PROXY)):
        packets = [(dict(site=k,mrad=a),{"tagloss.json":tagloss.trial(k,a)})
                    for k,a in product(tagloss.SITES,tagloss.ANGLES)]
        data = replay(tagloss.reduce(replay(packets)))
        out["tagloss"] = adjudicate.sites(data)
    return replay(out)


if __name__=="__main__":
    suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(t)
        for t in (test_coupled,test_area,test_header,test_ledger,test_potential,
                  test_perturb,test_splitphase,test_tagloss))
    n = suite.countTestCases()
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise ValueError("checks failed")
    evidence("verify",dict(tests=n,grids=check()))
    verdict("pass")
