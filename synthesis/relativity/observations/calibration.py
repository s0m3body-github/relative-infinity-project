"""Direct fit versus inverse Hessian, paired-epoch bootstrap and clock controls."""
import unittest
import numpy as np
from rip_queue.science import evidence,verdict
from . import verify


def direct(extra=""):
    d,y,s=verify.design(extra)
    a=(d/s[:,:,None]).reshape(-1,5)
    b=(y/s).ravel()
    normal=a.T@a
    cov=np.linalg.inv(normal)
    fit=np.linalg.solve(normal,a.T@b)
    # pmpar.cc doubles both sides, then takes sqrt of the inverse diagonal.
    h=2*normal
    np.testing.assert_allclose(np.linalg.solve(h,2*a.T@b),fit)
    return fit,cov,np.linalg.inv(h),cov@a.T


def resample(n,seed,extra=""):
    # Preserve RA/Dec pairing within each draw. Do not select by astrometric residual.
    d,y,s=verify.design(extra)
    a=d/s[:,:,None]
    normal=np.einsum("aji,ajk->jik",a,a)
    rhs=np.einsum("aji,aj->ji",a,y/s)
    rng=np.random.default_rng(seed)
    out=[]
    for start in range(0,n,4096):
        w=rng.multinomial(13,np.full(13,1/13),size=min(4096,n-start))
        mat=(w@normal.reshape(13,-1)).reshape(-1,5,5)
        v=w@rhs
        ok=np.linalg.matrix_rank(mat)==5
        out.append(np.linalg.solve(mat[ok],v[ok,:,None])[:,2:,0])
    rows=np.vstack(out)
    return rows,n-len(rows)


def clock_results():
    # Nosske et al. (2026) in 10^-19. W and Z treated as uncorrelated here.
    W,Z,obs=436607.,-834454.,436661.
    result={}
    for name,A,B in (("both",1,1),("gravity",1,0),("rotation",0,1),("double_rotation",1,2)):
        pred=A*W+(B-A)*Z
        sd=np.hypot(47.,np.hypot(A*35.,(B-A)*15.))
        result[name]=dict(prediction=pred,difference=pred-obs,z=float((pred-obs)/sd))
    return result


def compare(extra,n=131072):
    fit,cov,half,op=direct(extra)
    err=np.sqrt(cov.diagonal()[2:])
    # Simulate known noise on the observed schedule with arbitrary fixed true parameters.
    rng=np.random.default_rng(53571)
    deviations=rng.standard_normal((n,26))@op[2:].T
    coverage={}
    for name,scale in (("covariance",1.),("inverse_hessian",1/np.sqrt(2))):
        coverage[name]=[np.mean(abs(deviations)<=k*scale*err,axis=0).tolist() for k in (1,2)]
    boot,lost=resample(n,57964,extra)
    return dict(fit=fit[2:].tolist(),errors=err.tolist(),inverse_hessian=np.sqrt(half.diagonal()[2:]).tolist(),
                coverage=coverage,boot=np.quantile(boot,[.16,.5,.84],axis=0).tolist(),
                nonpositive=int(sum(boot[:,2]<=0)),singular=lost,n=n)


if __name__=="__main__":
    from . import test_calibration
    suite=unittest.defaultTestLoader.loadTestsFromModule(test_calibration)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("calibration")
    evidence("checks",dict(released=compare(""),random_only=compare(".preliminary"),clock=clock_results()))
    verdict("diagnostic")
