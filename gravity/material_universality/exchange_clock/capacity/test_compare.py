import unittest

import numpy as np
from . import compare as m


class Ranking(unittest.TestCase):
    def test_reserved_failure(self):
        def row(data):
            def metric(a):
                return {"mean":np.array(a)[:,None,None].tolist(),
                        "se":np.zeros((len(a),1,1)).tolist()}
            v = metric(data)
            out = {k:v for k in m.ERRORS}
            out.update(activity=metric([1.,1.,1.,1.]),wraps=metric([0.]*4),
                       rewind=metric([0.]*4),visible_error_delta=metric(np.array(data)-data[2]))
            return out
        train = row([0.,.01,.04,.02])
        reserve = row([0.,.05,.08,.13])
        info = dict(rows={"64/free/0":train,"64/free/8":reserve,"512/free/2":reserve},
                    rules=[["reference",0],["rounded",0],["left",0],["choice",0]],bits=[8])
        result = m.field(info)["8"]
        self.assertEqual(result["pick"],3)
        self.assertFalse(result["improved_both"])
        train["activity"]["mean"][3][0][0] = 0.
        self.assertEqual(m.field(info)["8"]["pick"],2)
        train["activity"]["mean"][3][0][0] = 1.
        info["rules"][3][0] = "given4"
        self.assertEqual(m.field(info)["8"]["pick"],2)
        info["rules"][3][0] = "choice"
        train["wraps"]["mean"][3][0][0] = .01
        self.assertEqual(m.field(info)["8"]["pick"],2)
