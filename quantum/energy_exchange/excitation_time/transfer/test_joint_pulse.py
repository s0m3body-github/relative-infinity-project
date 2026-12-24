import unittest
import numpy as np


class JointPulseTest(unittest.TestCase):
    def test_spectral_design(self):
        from .joint_pulse import cal
        for band in range(3):
            for sub in range(5):
                for det in range(3 if sub else 1):
                    fit=cal(sub,band,det)
                    self.assertTrue(np.isfinite(fit["mag_rms"]))
                    self.assertEqual(len(fit["phase_residual_deg"]),3)
                    if not band:
                        self.assertTrue(fit["loss_constraints"])

    def test_limit_and_population(self):
        from .joint_pulse import integrate
        from . import microwave as m, response
        w=1.
        t=np.arange(-7.,6.,.004)
        rates=np.array(m.RATES["2"])
        p=np.array([-152.1,-139.1,-138.1,-115.1])
        fields=integrate(rates,0.,0.,p,.16,w,t)
        self.assertEqual(fields.shape,(3,4,len(t)))
        for j,power in enumerate(p):
            params=m.tones(rates,power)
            incident=np.exp(-.5*(t/w)**2)
            predicted=response.density(t,incident,params,.16*m.TAU)
            np.testing.assert_allclose(fields[2,j],predicted,atol=2.e-6)
            freq=m.TAU*np.fft.fftfreq(len(t),t[1]-t[0])
            ref=np.fft.ifft(np.fft.fft(incident)*m.response(freq,params))
            np.testing.assert_allclose(fields[0,j],ref,atol=2.e-6)

    def test_detuning_and_weak_drive(self):
        from .joint_pulse import integrate
        t=np.arange(-7.,6.,.004)
        g,h,k=2.316,1.176,2.364
        inputs=[np.array([g,h,k]),.013,-.15,np.array([-139.1,-115.1]),1.e-6,1.,t]
        f=integrate(*inputs)
        np.testing.assert_allclose(f[0],f[1],atol=1.e-9)
        np.testing.assert_allclose(f[0],f[2],atol=1.e-9)
        inputs[1],inputs[2]=-.013,.15
        np.testing.assert_allclose(integrate(*inputs),np.conj(f),atol=1.e-9)
