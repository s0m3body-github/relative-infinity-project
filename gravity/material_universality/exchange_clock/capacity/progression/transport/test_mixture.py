import unittest

import numpy as np


class PhaseChecks(unittest.TestCase):
    def test_idle_control(self):
        from . import mixture as m
        rows = m.response([0.],0.,0.,"long")
        old,_,_,_ = m.v.predict(12.5,0.,0.,"off",0.,8)
        for k,r in rows.items():
            np.testing.assert_allclose(r[0],old["long" if k=="4B" else k],atol=2e-12)

    def test_moments_and_protocol(self):
        from . import mixture as m
        q = m.ramp.spec(0)
        q.update(model="phase",law="off",load=0.,bias=0.)
        rows,w,info = m.ramp.run(q,10,32)
        ops,radial = m.ramp.transport(q,10,32)
        z = np.diag(ops[1])*np.diag(ops[0]).conj()
        weight = (1.2/2.2)**np.arange(10)
        weight /= weight.sum()
        phase = np.arange(32)*2*np.pi/32
        response = m.response(phase,0.,0.,"long")
        modes = np.rint(np.fft.fftfreq(32)*32).astype(int)
        phase_factor = (z[:,None]**modes)
        f = np.exp(1j*modes*radial)
        moment = (weight@phase_factor)*f/(1+200*(1-f))**2
        for k,r in response.items():
            pred = (moment @ (np.fft.fft(r,axis=0)/32)).real
            np.testing.assert_allclose(pred,rows["long" if k=="4B" else k][0],atol=1.e-10)

    def test_adverse_bound(self):
        from . import mixture as m
        phase = np.arange(32)*2*np.pi/32
        y = np.array([3.2+np.sin(phase+.007),np.cos(phase)])
        rec = m.minimax(y,["a","b"],256)
        self.assertLessEqual(rec["lower"],2.2)
        self.assertGreaterEqual(rec["upper"],2.2)
        self.assertGreater(rec["lower"],2.)
        z = m.minimax(y-[[1.],[0.]],["a","b"],256)
        self.assertLess(z["upper"],2.)
        self.assertAlmostEqual(sum(z["weights"]),1.)
        with self.assertRaises(ValueError):
            m.reduce([])
