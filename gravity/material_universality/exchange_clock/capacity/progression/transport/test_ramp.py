import unittest

import numpy as np


class Ramp(unittest.TestCase):
    def test_idle_control(self):
        from . import ramp as r
        q = r.spec(0)
        q.update(model="flat",law="off",load=0.,bias=0.)
        rows,w,info = r.run(q,10,32)
        old,widths,_,_ = r.v.predict(12.5,0.,0.,"off",0.,10)
        for key in old:
            np.testing.assert_allclose(rows[key][0],old[key],atol=2e-11)
        np.testing.assert_allclose(w[0],widths,atol=2e-11)
        self.assertAlmostEqual(info["ramsey_axial"],1.)

    def test_exact_thermal_trace(self):
        from . import ramp as r
        rng = np.random.default_rng(515)
        y = rng.normal(size=(4,6,2,2,3)) + 1j*rng.normal(size=(4,6,2,2,3))
        m = np.arange(60)
        weight = (m+1)*(.4/1.4)**m/1.4**2
        for sign in (-1,1):
            step = sign*.37
            mat = r.moments(5,step,.4,r.PHASES)
            observed = r.read(y,mat)
            for i in [0,1,6]:
                total = np.zeros(4)
                for k,wt in enumerate(weight):
                    z = np.exp(1j*np.arange(6)*(step*(1+k)+r.PHASES[i]))
                    mixed = np.einsum("srabc,r->sabc",y,z)
                    total += wt*np.sum(abs(mixed)**2,axis=(1,2,3))
                np.testing.assert_allclose(observed[i],total,atol=1.e-10)

    def test_transport(self):
        from . import ramp as r
        q = r.spec(0)
        q.update(model="linear",law="off",load=0.,bias=0.)
        op, angle = r.transport(q,18,128)
        self.assertLess(angle,0)
        for a in op:
            np.testing.assert_allclose(a.conj().T@a,np.eye(18),atol=2.e-11)
        omega = q["frequency"]*2*np.pi
        # A uniformly moving well has a closed-form ground-state survival probability.
        drive = r.displacement(omega)*np.sinc(q["frequency"]*q["ramp"])
        self.assertAlmostEqual(abs(op[0][0,0])**2,np.exp(-drive**2),places=7)
        self.assertAlmostEqual(r.path(.5,1),.5)
        self.assertLess(r.path(.25,1),.25)
        self.assertAlmostEqual(r.path(.8,1)+r.path(.2,1),1.)
        self.assertEqual(r.ramp_fraction(0.,q["ramp"],2.),0.)
        self.assertAlmostEqual(r.ramp_fraction(q["ramp"]+2.,q["ramp"],2.),1.)

    def test_return_carries_shift_phase(self):
        from . import ramp as r
        q = r.spec(0)
        q.update(model="phase",law="off",load=0.,bias=0.)
        rows,w,info = r.run(q,10,32)
        self.assertLess(info["norm"],2.e-11)
        self.assertLess(info["ramsey_axial"],.99)
        self.assertGreater(abs(rows["long"][0,6]-1),.05)
        np.testing.assert_allclose(rows["short"],rows["long"],atol=1.e-11)
        np.testing.assert_allclose(rows["3a"]+rows["3d"],rows["1D"],atol=1.e-11)
        det = r.assess(rows,w)
        self.assertEqual(len(det),len(r.PHASES))
        self.assertAlmostEqual(det[0]["centre"],rows["long"][0,6])
        self.assertEqual(det[0]["kept"],r.v.summary({k:z[0] for k,z in rows.items()},w[0])[11])
        self.assertEqual(len(r.GRID),len(set(r.GRID)))
        with self.assertRaises(ValueError):
            r.reduce([])
