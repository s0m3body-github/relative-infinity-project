"""Audit angle differences independently of precession and clock response across sites."""
import numpy as np
from rip_queue.science import evidence,verdict
from . import verify,poles


def intervals(rows,indices,pad=0.):
    y=rows[indices]
    centre=y[:,3]-y[:,0]
    # Pad the four quoted one-sided errors before taking the two-error boxes.
    # An additional pad on the two central values allows rounding of the readings.
    l=centre-2*(y[:,4]+y[:,2])-6*pad
    h=centre+2*(y[:,5]+y[:,1])+6*pad
    return l,h


def gap(rows,indices,pad=0.):
    l,h=intervals(rows,indices,pad)
    score=l[:,None]-h
    pairs=np.column_stack(np.where(score>1e-10))
    i,j=l.argmax(),h.argmin()
    return dict(range=[float(l[i]),float(h[j])],gap=float(l[i]-h[j]),
                rows=[int(indices[i]),int(indices[j])],
                conflict_pairs=indices[pairs].tolist(),
                hull_of_limiting_pair=[float(min(l[i],l[j])),float(max(h[i],h[j]))],
                per_angle_extra=max(0.,float(l[i]-h[j])/4))


def merged(rows,dates,k,pairs):
    """Pool only the connected component in dispute for the constant offset."""
    affected=np.unique(np.array(pairs,dtype=int))
    other=np.setdiff1d(k,affected)
    if len(affected)!=6 or len(other)!=23 or {a for a,b in pairs}!={16}:
        raise ValueError("review conflict components before merging")
    lo,hi=intervals(rows,affected)
    hull=[float(lo.min()),float(hi.max())]
    left,right=intervals(rows,other)
    common=[max(hull[0],float(left.max())),min(hull[1],float(right.min()))]
    assert common[0]<=common[1]
    return dict(affected_dates=dates[affected].tolist(),remaining=len(other),
                disputed_intervals=np.column_stack((lo,hi)).tolist(),envelope=hull,
                merged_intersection=common,alpha_deg=[(180+q)/2 for q in common])


def contrasts():
    dates,b,x=poles.inputs()
    k=np.flatnonzero(np.isfinite(x[:,0]))
    result={name:gap(x,k[b[k]==name]) for name in ("BON","ASP","PUPPI")}
    result["all"]=gap(x,k)
    result["merged"]=merged(x,dates,k,result["all"]["conflict_pairs"])
    result["rounding"]=gap(x,k,.05)
    result["away"]=gap(x,k[~((dates[k]>=56500)&(dates[k]<57000))])
    result["delete"]=[dict(mjd=d,**gap(x,k[dates[k]!=d])) for d in dates[k]]
    assert result["all"]["rows"]==[16,0]
    np.testing.assert_allclose(result["all"]["range"],[21.1,20.1])
    assert result["rounding"]["gap"]>.39
    result["dates"]=dates.tolist()
    return result


def clocks():
    first=verify.clocks()["empirical"]
    readings={}
    for k in ("pre_only","post_only"):
        y,s=np.array(first[k])*299792458**2*1.e-17
        readings[k]=dict(potential=float(y),error=float(s),z=float((3915.88-y)/np.hypot(s,.3)))
    # W=U+Z. Changes in A and B affect y/W by (1+t)*dA-t*dB where t=-Z/W.
    # Bounding the tower as vertical gives 0 <= t <= Omega^2 (R+h)/g.
    mx=(7.292115e-5)**2*6.4e6/9.79
    g=834454/436607
    r=np.array([1.4e-5,(436661-436607)/436607])
    var=np.diag([9.1e-5**2,(47**2+35**2)/436607**2])
    fits=[]
    for t in (0.,mx/2,mx):
        design=np.array([[1+t,-t],[1+g,-g]])
        inv=np.linalg.inv(design)
        fit=inv@r
        cov=inv@var@inv.T
        err=np.sqrt(cov.diagonal())
        np.testing.assert_allclose(design@fit,r)
        fits.append(dict(tower=t,changes=fit.tolist(),error=err.tolist(),correlation=float(cov[0,1]/np.prod(err)),
                         unit_prediction_z=(-r/np.sqrt(var.diagonal())).tolist()))
    return dict(two_coefficients=fits,local_transfer=readings)


if __name__=="__main__":
    evidence("contrasts",dict(angles=contrasts(),clocks=clocks()))
    verdict("diagnostic")
