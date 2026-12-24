import unittest
import numpy as np
from . import readout as r


class ProfileTransfer(unittest.TestCase):
    def test_sky_angle_convention(self):
        for beta in (-6.,12.):
            p=r.direction(99.,beta,np.array([-1.e-6,1.e-6]))
            slope=np.angle(p[1]/p[0])/4.e-6
            self.assertAlmostEqual(slope,-np.sin(np.deg2rad(99))/np.sin(np.deg2rad(beta)),places=7)
        np.testing.assert_allclose(r.direction(99.,-5.,np.pi+np.array([.03,.04])),
                                   r.direction(81.,13.,np.array([.03,.04])),atol=1.e-12)

    def test_signed_observation(self):
        z=np.exp(.9j)
        line=np.array([z,1j*z])
        data=line*np.array([3,-7])+1j*line*np.array([2,-1])
        np.testing.assert_allclose(r.miss(data,line),[-2.,1.],atol=1.e-12)
        np.testing.assert_allclose(r.miss(data,-line),[2.,-1.],atol=1.e-12)

    def test_frozen_forecast(self):
        # Same pulse geometry, two different detector amplitudes, two emission phases.
        bins=np.arange(-65.,66.)
        x=[bins,bins]
        pair=(-6.,12.)
        phase=[-18.2,11.3]
        signal=[np.exp(.61j)*r.direction(a,b,(bins-h)*r.STEP)
                for a,b,h in zip((99.,81.),pair,phase)]
        training=[(5+np.cos(bins))*p for p in signal]
        reserve=[(3+np.sin(bins))*p for p in signal]
        result=r.forecast(x,training,reserve,pair,False,True)
        np.testing.assert_allclose(result["shift"],phase,atol=.01)
        self.assertLess(result["loss"],1.e-6)
        common=r.forecast(x,training,reserve,pair,False,False)
        self.assertGreater(common["loss"],1.)
        reverse=r.forecast(x,training,[-1j*p for p in reserve],pair,False,True)
        np.testing.assert_allclose(result["shift"],reverse["shift"])
        self.assertGreater(reverse["loss"],100.)

    def test_channel_partition(self):
        for n in (4,13,16,335):
            for split in r.SPLITS:
                a,b=r.partition(np.arange(n)[::-1],split)
                self.assertEqual(len(set(a)&set(b)),0)
                self.assertEqual(len(set(a)|set(b)),n)
        with self.assertRaises(ValueError):
            r.reduce([])

    def test_absent_main(self):
        x=np.arange(-42.,43.)
        ip=4*r.direction(81.,-5.,(x+10)*r.STEP)
        a=[x[:0],x]
        b=[ip[:0],ip]
        result=r.forecast(a,b,b,(-23.,-5.),False,False)
        self.assertAlmostEqual(result["shift"][1],-10.,places=3)
        self.assertEqual(result["by_pole"][0],[0.,0.,0.])
