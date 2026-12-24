"""Exercise the node summaries on miniature grids, including noisy histories."""
from itertools import product
import json
import unittest
from unittest.mock import patch

import numpy as np
from rip_queue.science import evidence, verdict
from . import carry as c, units, stagger, halves, walk, clockfall, turn, frames
from . import test_carry, test_units, test_stagger, test_halves
from . import test_walk, test_clockfall, test_turn, test_frames


def roundtrip(value):
    return json.loads(json.dumps(value, allow_nan=False))


def probe():
    sizes = {}
    trial = c.trial
    first = None
    for original,trial in ((c.BASE,c.trial),(units.CONFIG,c.trial),(stagger.CONFIG,c.trial),
                           (halves.CONFIG,c.trial),(turn.CONFIG,turn.trial),(frames.CONFIG,frames.trial)):
        cfg = dict(original,sizes=(64,),layouts=("free",),offsets=(5,),shards=1,reps=4)
        shot = trial(64,"free",5,0,cfg)
        data = c.reduce(roundtrip([(dict(n=64,layout="free",offset=5,shard=0),
                                      {"carry.json":shot})]),cfg)
        row = roundtrip(data)["rows"]["64/free/5"]
        sizes[cfg["name"]] = len(json.dumps(row,separators=(",",":")))
        if first is None:
            first = row
        elif trial is c.trial:
            for name in ("signal_error","visible_error","broken","power","coherent","flux"):
                np.testing.assert_allclose(row[name]["mean"][:3],first[name]["mean"][:3],atol=1.e-13)
    with patch.multiple(walk,BITS=(12,),PARTS=(1,),SHARDS=(0,1)):
        shots = [(dict(bits=12,parts=1,channel=k,shard=i),
                  {"walk.json":walk.trial(12,1,k,i)}) for k,i in product(walk.CHANNELS,walk.SHARDS)]
        data = roundtrip(walk.reduce(roundtrip(shots)))
        if len(data["rows"]) != 3:
            raise ValueError("walk summary")
        sizes["walk"] = len(json.dumps(data))
        for kind in ("sign","quarter"):
            row = data["rows"]["12/1/"+kind]
            if len(row["panels"]["4B"]["predicted"])!=13:
                raise ValueError("missing return bins")
            np.testing.assert_allclose(row["norm"][0],0.,atol=1.e-12)
    with patch.multiple(clockfall,MASSES=(150,),DEPTHS=(6,),LAWS=("phase",),
                        BITS=(16,),SHARDS=(0,),SIZES=(128,)):
        packet = (dict(mrad=150,depth=6,law="phase",bits=16,shard=0),
                  {"clockfall.json":clockfall.trial(150,6,"phase",16,0)})
        data = roundtrip(clockfall.reduce(roundtrip([packet])))
        sizes["clockfall"] = len(json.dumps(data))
        np.testing.assert_allclose(data["rows"]["150/6/phase/16/128"]["lift"]["mean"][0],
                                   1.,atol=1.e-10,rtol=0.)
    return sizes


if __name__ == "__main__":
    suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(t)
        for t in (test_carry,test_units,test_stagger,test_halves,test_walk,
                  test_clockfall,test_turn,test_frames))
    count = suite.countTestCases()
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise ValueError("pilot checks")
    evidence("verify",dict(tests=count,small_grids_bytes=probe()))
    verdict("pass")
