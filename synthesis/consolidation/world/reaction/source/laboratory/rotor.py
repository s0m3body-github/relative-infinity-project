"""Surveyed Hanford ring, solid weights, clipped mirror and signed force readout."""
from math import asin,pi,tau
import numpy as np
from numpy.polynomial.legendre import leggauss
from gravity.rotating_source.model import nominal
from gravity.rotating_source import records
from . import field


def mirror(n,s=None):
    s = s or nominal()
    if not n:
        return np.zeros((1,3)),np.ones(1)
    u,w = leggauss(n)
    r = float(s.mirror_radius)
    phi = u*asin(float(s.flat_width)/(2*r))
    x,t,v = np.meshgrid(u*float(s.mirror_length)/2,phi,u,indexing="ij")
    p = np.column_stack((x.ravel(),r*np.sin(t.ravel()),(r*np.cos(t)*v).ravel()))
    weight = np.einsum("i,j,k->ijk",w,w*np.cos(phi)**2,w).ravel()
    return p,weight/weight.sum()


def slug(n,s=None):
    s = s or nominal()
    if not n:
        return np.zeros((1,3)),np.ones(1)
    u,w = leggauss(n)
    r,t,z = np.meshgrid(float(s.slug_radius)*np.sqrt((u+1)/2),
                         np.arange(2*n)*pi/n,u*float(s.slug_length)/2,indexing="ij")
    p = np.column_stack(((r*np.cos(t)).ravel(),(r*np.sin(t)).ravel(),z.ravel()))
    weight = np.einsum("i,j,k->ijk",w,np.ones(2*n),w).ravel()
    return p,weight/weight.sum()


def symmetry(count,h):
    return count if h%count==0 else 0


def measure(f,pitch,order,frame="base",shape="full",n=6,phases=72,s=None,torque=False):
    s = s or nominal()
    R,offset = field.frame(frame)
    x,w = mirror(0 if shape in ("smallmirror","centres") else n,s)
    y,v = slug(0 if shape in ("smallslug","centres") else n,s)
    q = float(s.azimuth_deg)*pi/180
    d = np.array([float(s.rho)*np.cos(q),float(s.rho)*np.sin(q),float(s.z)])
    theta = tau*np.arange(phases)/phases
    ring = np.column_stack((np.cos(theta),np.sin(theta),np.zeros(phases)))
    receiver = (x@R.T)/pitch+offset
    strength = float(s.G*s.slug_mass*s.mirror_mass)*1.e12/pitch**2
    answer = {}
    for h in (2,3):
        radius = float(s.pair_radius if h==2 else s.triple_radius)
        pos = (d+radius*ring[:,None,:]+y).reshape(-1,3)
        source = (pos@R.T)/pitch+offset
        single = np.zeros(len(source))
        imbalance = np.zeros((len(source),3))
        for i in range(3):
            if R[i,0]==0 and not torque:
                continue
            g = field.response(f,receiver,w,source,i,order)
            single += R[i,0]*g
            if torque:
                # The equal and opposite force is applied at the physical element.
                # Sum r_m x F_m and r_s x F_s about the mirror centre.
                arm = np.cross(x,R[i])
                imbalance -= np.cross(pos,R[i])*g[:,None]
                for j in range(3):
                    if np.any(arm[:,j]):
                        imbalance[:,j] += field.response(f,receiver,w*arm[:,j],source,i,order)
        pick = 2*symmetry(h,h)*np.exp(-1j*h*theta)/phases
        z = strength*(pick@(single.reshape(phases,-1)@v))
        reverse = strength*(pick@(single.reshape(phases,-1)[(-np.arange(phases))%phases]@v))
        out = dict(peak=float(abs(z)),cosine=float(z.real),sine=float(-z.imag),
                   reverse_error=float(abs(reverse-z.conjugate())))
        if torque:
            conv = imbalance.reshape(phases,-1,3)
            torques = strength*(pick@np.einsum("nkj,k->nj",conv,v))
            out.update(net_torque_pNm=np.abs(torques).tolist(),
                       relative_torque=float(np.linalg.norm(torques)/(abs(z)*float(s.rho))))
        answer[str(h)] = out
    return answer


def readings(peaks):
    out = {}
    for v in records.rows("forces.csv"):
        if not v["force_pN"]:
            continue
        key = v["frequency_Hz"]+" Hz"
        h = v["harmonic"]
        pred = peaks[h]
        reference = records.PUBLISHED[int(h)][0]
        obs,sd = float(v["force_pN"]),float(v["quoted_pN"])
        out[key] = dict(prediction=pred,observed=obs,sd=sd,residual=pred-obs,
                        passed=abs(pred-obs)<=2*sd,reference=reference,
                        standard_residual=reference-obs,standard_passed=abs(reference-obs)<=2*sd)
    for v in records.calibration_rows():
        h = v["harmonic"]
        delta = 1-peaks[str(h)]/records.PUBLISHED[h][0]
        sd = v["se"]-abs(delta)*v["optical_se_max"]
        pred,obs = delta*v["optical"],v["observed"]
        key = f"pair {v['pair']} {h}f"
        out[key] = dict(prediction=pred,observed=obs,sd=v["se"],common_input_sd_floor=sd,
                        residual=pred-obs,passed=sd>0 and abs(pred-obs)<=2*sd,reference=0.,
                        standard_residual=-obs,standard_passed=abs(obs)<=2*v["se"])
    return out
