"""Mirror transfer of the optical interference term. Time in fs, delay in as."""
import numpy as np
from .figures import DATA, read


def published():
    data = {}
    for typ, p in read(DATA/"Fig.3f.fig"):
        if typ not in ("specgraph.errorbarseries","graph2d.lineseries"):
            continue
        key = p["DisplayName"][0]
        if "Theo" in p["DisplayName"]:
            key += "_ref"
        np.testing.assert_array_equal(p["XData"],[8,10,12])
        data[key] = dict(y=p['YData'].tolist())
        if "LData" in p:
            np.testing.assert_array_equal(p["LData"],p["UData"])
            data[key]["err"] = p["LData"].tolist()
    return data


def harmonic(t, y, period, drift=False):
    a = 4*np.pi*t/period
    # Positive rotation advances the optical reference by twice the IR phase.
    x = [np.ones_like(a),np.cos(a),np.sin(a)]
    if drift:
        x.append(t-t.mean())
    beta = np.linalg.lstsq(np.column_stack(x),np.asarray(y).T,rcond=None)[0]
    return beta[1]+1j*beta[2]


def delay(t, a, b, period, drift=False):
    f = harmonic(t,a,period,drift)
    g = harmonic(t,b,period,drift)
    return 1000*period*np.angle(f*g.conjugate())/(4*np.pi)


def angles(name, period, drift):
    props = next(p for t,p in read(DATA/name) if t=="image" and np.shape(p["CData"])==(19,49))
    t = np.linspace(*props["XData"],49)
    values = props["CData"]
    # The paper marks a later phase as negative relative to 90 degrees.
    return delay(t,values[9],values,period,drift)


def rms(x):
    return float(np.mean(x*x)**.5)


def analyze():
    d = published()
    r,s = (np.array(d[a]['y']) for a in ('R','S'))
    er,es = (np.array(d[a]['err']) for a in ('R','S'))
    # The cancellation error includes both experiments, with correlation unknown.
    d["mirror"] = dict(expected=(-r).tolist(),residual=(r+s).tolist(),
                       z_zero_cov=((r+s)/np.hypot(er,es)).tolist(),
                       error_limits=[abs(er-es).tolist(),(er+es).tolist()],
                       even_residual=(s-r).tolist(),zero_residual=s.tolist())
    for key in ('R','S'):
        obs = np.array(d[key]['y'])
        d[key]["standard_z"] = ((obs-d[key+'_ref']['y'])/d[key]['err']).tolist()
    profiles = []
    for period in (800/299.792458, 5.29/2, 5.304/2):
        for drift in (False,True):
            traces = {}
            for sb in (8,10,12):
                for name in (f"Fig.3d_SB{sb}.fig", f"Fig3e_sb{sb}.fig"):
                    ch = {p["DisplayName"].split()[0]:p for typ,p in read(DATA/name)
                          if typ=="graph2d.lineseries"}
                    f,b = ch["Forward"],ch["Backward"]
                    np.testing.assert_array_equal(f["XData"],b["XData"])
                    traces[name] = float(delay(f["XData"],f["YData"],b["YData"],period,drift))
            a,b = [angles(f"Fig4{x}.fig",period,drift) for x in ("a_R_mol","b_S_mol")]
            profiles.append(dict(period_fs=period,linear_background=drift,trace_peak_lag=traces,
                                 R=a.tolist(),S=b.tolist(),mirror_residual=(b-a[::-1]).tolist(),
                                 mirror_rms=rms(b-a[::-1]),same_rms=rms(b-a),zero_rms=rms(b)))
    lines = [p['YData'] for t,p in read(DATA/"Fig4c_compare_delay.fig")
             if t=="line" and len(p["YData"])==19]
    return dict(published=d,profiles=profiles,unnamed_4c=[l.tolist() for l in lines],
                matching_rms=[[rms(l-profiles[0][key]) for key in ("R","S")] for l in lines])
