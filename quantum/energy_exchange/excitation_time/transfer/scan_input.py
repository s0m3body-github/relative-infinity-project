"""Recover the pulse maps, phase points and delays in the Cheng v1 figures."""
import gzip
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from . import microwave as m
from .figures import DATA

ROOT = Path(__file__).with_name("scans")


def rgb(o):
    raw = gzip.decompress((ROOT/f"s7-{o}.rgb.gz").read_bytes())
    return np.frombuffer(raw, np.uint8).reshape((1600, 3) if o == 30 else (41, 5981, 3))


def maps():
    # Pixel centres relative to the zero and two-unit ticks of the colour scale.
    bar = rgb(30)
    scale = ((np.arange(1600)+.5)*155.0687736/1600 + 630.8545039-631.3346)*2/(768.3062-631.3346)
    colors, group = np.unique(bar, axis=0, return_inverse=True)
    group = group.ravel()
    mid = np.bincount(group, weights=scale)/np.bincount(group)
    tree = cKDTree(colors)
    # Use the graph's time and power axes. PDF rows run from the top down.
    x = 305.5979108 + (np.arange(5981)+.5)*342.16908/5981
    t = (x-460.8409)*5/(632.4243-346.3789)
    height = 87.5446422 + (40.5-np.arange(41))*224.9537153/41
    p = -150 + (height-118.4695)*10/(173.3363-118.4695)
    result = []
    stats = []
    for o in (28,29):
        d, ix = tree.query(rgb(o))
        vals = mid[ix]
        stats.append(dict(rgb_gap=float(d.max()),palette=len(colors),levels=len(np.unique(ix)),
                          low=float(vals.min()),high=float(vals.max())))
        result.append(vals)
    return t, p, *result, stats


def markers(name):
    x,y,w = np.loadtxt(name, usecols=(0,1,2)).T
    return x+w/2,y-w/2


def spectra():
    x,y = (a.reshape(2,2,300) for a in markers(ROOT/"phase-slope.txt"))
    delta = (x-753.3804)*300/(919.3804-587.3804)
    phase = (y[0]-537.0679)*450/199
    slope = (y[1]-184.5)*60/199
    return delta, phase, slope


def bias():
    x,y = markers(DATA/"frequency.txt")
    xr,yr = markers(ROOT/"reflect.txt")
    np.testing.assert_allclose(x[:23],xr,atol=.01)
    f = 7850-(x-1043.3574)*250/(1296.9774-1043.3574)
    delays = (y-479.3179)*400/199
    rates = []
    for file in ("first.txt","second.txt"):
        vertices = m.vertices(file)
        dx,dy = (2.5,0) if file=="first.txt" else (0,-3.8)
        series = []
        for color in ("red","orange","green"):
            a,b = vertices[color].T
            series.append(np.array([7600+250*(a+dx-992.3691)/(1306.9991-992.3691),
                                    (b+dy-94.5542)*30/(256.9342-94.5542)]))
        rates.append(np.array(series))
    return f,delays,(yr-379.8179)/199,rates


def inspect():
    t,p,measured,theory,stats = maps()
    curves = m.vertices("device2.txt")
    rows = []
    for color, nominal in (("red",-152.1),("orange",-138.1),("purple",-115.1)):
        x,y = curves[color].T
        time = (x-1182.6729)*5/(1353.6729-1068.5428)
        obs = (y-79.3042)*2/(264.1842-79.3042)
        idx = np.argmin(abs(p-nominal))
        same = np.interp(t,time,obs)
        err = np.mean((measured-same)**2,axis=1)**.5
        row = measured[idx]
        offsets = np.arange(-12,13)
        errors = [float(np.mean((row-np.interp(t+.001*a,time,obs))**2)**.5) for a in offsets]
        rows.append(dict(color=color,index=int(idx),closest=int(err.argmin()),
                         marked_dbm=float(p[idx]),n=len(x),duration=[float(time[0]),float(time[-1])],
                         peak=[float(obs.max()),float(row.max())],rms=float(err[idx]),
                         shift_ns=int(offsets[np.argmin(errors)]),shift_rms=min(errors)))
    delta,phase,slopes = spectra()
    f,y,r,rates = bias()
    return dict(maps=stats, power=p.tolist(), edges=t[[0,-1]].tolist(),checks=rows,
                spectral_centers=delta[:,:,149:152].tolist(),phase=phase[:,149:152].tolist(),
                spectral_delays=slopes[:,149:152].tolist(),frequencies=f.tolist(),delay=y.tolist(),
                magnitude=r.tolist(),rates=[a.tolist() for a in rates])


if __name__=="__main__":
    from rip_queue.science import evidence, verdict
    evidence("input",inspect())
    verdict("diagnostic")
