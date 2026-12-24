"""Read the two S5 panels independently in original raster coordinates."""
import gzip
import numpy as np
from .batch import DATA, main
from .loop import propagate, reference, purity, population

# Q1 blue, Q2 red, Q3 green. Width and strength are stress tests, not fits.
def read_xy(times, shift, vertical, width, threshold):
    raw = gzip.decompress((DATA/"s5.rgb.gz").read_bytes())
    rgb = np.frombuffer(raw,np.uint8).reshape((629,1015,3)).astype(np.int16)
    def panel(x0,x1,y0,y1,scale,dx,dy):
        values = np.full((len(times),3),np.nan)
        for j,c in enumerate((2,0,1)):
            mask = (rgb[:,:,c]-np.max(np.delete(rgb,c,axis=2),axis=2)) >= threshold
            for i,t in enumerate(times):
                x = round(x0+t*(x1-x0)/600+dx)
                y,_ = np.where(mask[y1-4:y0+5,x-width:x+width+1])
                if len(y):
                    values[i,j] = 1-scale*(np.median(y)+y1-4-y1-dy)/(y0-y1)
        return values
    return (panel(100,972,204,69,1.,0,0),
            panel(101,975,555,230,.5,shift,vertical))


def run(shift, vertical, width, threshold):
    t = np.arange(5,600,5)
    p, q = read_xy(t, *map(int,(shift,vertical,width,threshold)))
    finite = population(propagate(128,0,1,3,t))
    conventional = population(reference(1,3,t))
    reverse = population(reference(-1,3,t))
    valid = np.isfinite(p) & np.isfinite(q)
    def score(prediction,target):
        delta = (prediction-target)[valid]
        return dict(bias=float(delta.mean()),rms=float(np.mean(delta**2)**.5),
                    maximum=float(abs(delta).max()))
    def values(a):
        return [[float(v) if np.isfinite(v) else None for v in row] for row in a]
    # Pure single excitation and the diagonal separable mixture give the
    # same local purity. A discrepancy here cannot establish joint coherence.
    return dict(paired=int(valid.sum()),possible=int(valid.size),
                internal=score(purity(p),q),
                models={k:dict(p=score(model,p),q=score(purity(model),q))
                        for k,model in (("fixed",finite),("drive",conventional),("reverse",reverse))},
                ns=t.tolist(),p=values(p),q=values(q),local_minus_observed=values(purity(p)-q))


def reduce(rows):
    nominal = rows["0","0","2","60"]
    return dict(nominal=nominal,
                sensitivity={"/".join(k):[v["paired"],v["internal"]["rms"],
                            v["models"]["fixed"]["q"]["rms"],v["models"]["drive"]["q"]["rms"]]
                             for k,v in sorted(rows.items())})


if __name__ == "__main__":
    main(run,reduce)
