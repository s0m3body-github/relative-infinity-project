"""Check the readout recurrence and a counterexample to equal splits alone."""
import json
import unittest
from fractions import Fraction


class Balance(unittest.TestCase):
    def test_silent_setting_has_no_joint_score(self):
        from .balance import joint_score
        self.assertIsNone(joint_score([0]*7+[1], [(5,2),(7,3)]))
        self.assertAlmostEqual(joint_score([i*i for i in range(8)], [(5,2),(7,3)]),82/29)

    def test_open_seventh_level_bound(self):
        from .balance import run, constraints, joint_score
        for tolerance in ("0","0.00001","0.0001","0.001","0.01","0.05"):
            with self.subTest(tolerance=tolerance):
                result = run("doubling","7",tolerance)
                json.dumps(result,allow_nan=False)
                self.assertIsNone(result["extrema"][1][1]["score"])
                self.assertEqual(result["extrema"][1][1]["silent"],[[5,2]])
                a,b = (4*(1+s*Fraction(tolerance)) for s in (-1,1))
                lo,hi = result["outer"]
                self.assertAlmostEqual(lo,float(4*(a-1)/(a+1)))
                self.assertAlmostEqual(hi,float(4*b*b/(b*b+1)))
                self.assertAlmostEqual(result["witness"][0],lo)
                self.assertLess(result["witness"][1],hi)
                # Positive monotone tables approach the upper limit from below.
                mat = constraints(7,"doubling",float(tolerance))
                last = lo
                for k in (1,10,10000):
                    w = [float(x) for x in (0,1,b,b*b,b*b,b**3,b**3,k*b**3)]
                    self.assertLess((mat@w).max(),1e-8)
                    score = joint_score(w,[(5,2),(7,3)])
                    self.assertGreater(score,last)
                    self.assertAlmostEqual(hi-score,float(4/(k*b+1)))
                    last = score

    def test_exact_linear_programs(self):
        from .balance import run
        for mode in ("adjacent","all"):
            v = run(mode,"14","0")
            for x in v["outer"]:
                self.assertAlmostEqual(x, float(Fraction(82,29)), places=7)
        self.assertGreater(run("doubling","14","0")["outer"][1],2.84)

    def test_adverse(self):
        from .balance import rows
        for level in (7,14,28):
            r = rows(level,"all")
            self.assertIn((level-1,1),r)
            # w(2x)=4w(x) holds, but general mixing fails.
            f = [0]+[4**(x.bit_length()-1) for x in range(1,level+1)]
            self.assertTrue(all(f[2*x]==4*f[x] for x in range(1,level//2+1)))
            self.assertNotEqual(f[3]+f[1],2*(f[2]+f[1]))
