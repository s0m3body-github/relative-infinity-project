"""One fixed paired prediction. No report is a feature."""
import numpy as np
from .trace import counts, persistent


def mean(x):
    return float(np.mean(x))


def contrast(values,pairs):
    return values[pairs[:,1]]-values[pairs[:,0]]


def motion(x, training, percentile=75):
    threshold = float(np.nanpercentile(abs(x[training]), percentile))
    return *persistent(x,threshold),threshold


def level_area(x):
    y = np.column_stack([np.zeros(len(x)),np.cumsum(x,axis=1)])
    return .8*np.nansum(abs(y-np.nanmean(y,axis=1,keepdims=True)),axis=1)


def permute(x,mode):
    result = np.full_like(x,np.nan)
    rng = np.random.default_rng(128041)
    for k,row in enumerate(x):
        a = row[np.isfinite(row)]
        result[k,:len(a)] = -a[::-1] if mode=="back" else rng.permutation(a)
    return result


def fit(X,y,train,test):
    """Fit on training rows only. Return predictions and slopes in original units."""
    a,b = X[train],y[train]
    centre = a.mean(axis=0)
    scale = a.std(axis=0)
    inv = np.divide(1.,scale,out=np.zeros_like(scale),where=scale>1e-12)
    z = (a-centre)*inv
    beta = np.linalg.solve(z.T@z+10*np.eye(z.shape[1]), z.T@(b-b.mean()))*inv
    return (X[test]-centre)@beta+b.mean(),beta


def uncertainty(scores):
    """Paired, equal-person bootstrap, conditional on the fitted predictions."""
    rng = np.random.default_rng(28122026)
    index = rng.integers(len(scores),size=(20000,len(scores)))
    return np.percentile(np.asarray(scores)[index].mean(axis=1),[2.5,97.5]).tolist()


def design_features(t,pairs):
    first,second = pairs.T
    previous = np.zeros((len(t),3))
    by_key = {(p,r,i):row for row,(p,_,r,i,*_) in enumerate(t)}
    for j,(p,_,r,i,*_) in enumerate(t):
        if i>1:
            before = t[by_key[p,r,i-1]]
            previous[j] = [1,before[4],before[5]]
    return np.column_stack([t[first,5],t[first,4],t[first,2],t[first,3],t[second,3],
                            contrast(t[:,3],pairs),previous[first],previous[second]])


def brain_features(visual,indices):
    out = []
    for layer,data in enumerate(visual,1):
        for x in data:
            use = x[indices]
            z = (x-np.nanmean(use))/np.nanstd(use,ddof=1)
            out.append(counts(z,layer))
    return np.column_stack(out)


def shared_features(t,pairs,visual):
    ed,x = visual[-1]
    activity = np.column_stack((np.nansum(ed,axis=1),np.nansum(abs(x),axis=1),level_area(x)))
    return design_features(t,pairs),contrast(activity,pairs)


def primary(shared,visual,pairs,train):
    """Return all primary predictors without ever accessing the responses."""
    indices = pairs[train].ravel()
    changes = contrast(brain_features(visual,indices),pairs)
    events,kept,threshold = motion(visual[-1][1],indices)
    raw,extra = contrast(events,pairs),contrast(kept,pairs)
    base = np.column_stack([*shared,changes,raw])
    return base,extra,raw,changes,threshold


def increment(base,extra,y,train,test):
    old,_ = fit(base,y,train,test)
    new,coef = fit(np.column_stack([base,extra]),y,train,test)
    return mean(abs(y[test]-old))-mean(abs(y[test]-new)),float(coef[-1])


def comparison(base,extra,y,train,test):
    old,_ = fit(base,y,train,test)
    new,coef = fit(np.column_stack([base,extra]),y,train,test)
    errors = abs(y[test]-old)-abs(y[test]-new)
    return dict(gain=mean(errors),slope=float(coef[-1]),base=mean(abs(old-y[test])),
                augmented=mean(abs(new-y[test])),signed_base=mean(old-y[test]),
                signed_augmented=mean(new-y[test]))
