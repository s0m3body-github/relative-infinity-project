"""Hold the light example fixed and locate clock and energy loss in time."""
import json
import numpy as np
from rip_queue.data import sha
from . import scheduled, ring_escape as e, moment_link as m


def response(a,L):
    z = 1/(2*L*np.sin(a))
    if np.any((z<=0)|(z>=1)):
        raise ValueError("outside transform strip")
    return np.pi*z*np.cos(a*z)/np.sin(np.pi*z)


def load(name):
    return json.loads((scheduled.AREA/(name+"_results.json")).read_bytes())["rows"]


def form_check():
    data = load("moment_tangent")
    dr = dc = 0.
    for k,a in m.ANGLES.items():
        for L in (32,64,128):
            v = data[k+"_bare_long"][str(L)]
            R = response(a,L)
            z = 1/(2*L*np.sin(a))
            dz = -z/np.tan(a)
            D = dz/z-np.tan(a*z)*(z+a*dz)-np.pi*dz/np.tan(np.pi*z)
            dr = max(dr,abs(v["ratio"]-R))
            dc = max(dc,abs(v["clock"]-R*(1+np.tan(a)*D)))
    return dict(ratio=float(dr),clock=float(dc))


def inspect(t,x,y,a,c,L):
    end,why = e.r.gate(t*(96/L),x*(96/L),y*(96/L),a,c)
    panel = dict(last=float(t[end-1]),reason=why,first=None,back=None,net=None)
    if end<len(t):
        panel.update(first=float(t[end]),
            velocity=[float((z[end]-z[end-1])/(t[end]-t[end-1])) for z in (x,y)],
            phase=[float(-np.diff(np.unwrap(np.angle(z)))[end-1]) for z in (a,c)],
            amplitude=[float(abs(z[end])) for z in (a,c)])
    if end>2 and t[end-1]>=576:
        s = np.array([0.,576.])
        T,X = t[:end],x[:end]
        try:
            turn = e.o.travel(T,X,X,s,L)
            back = e.o.travel(T,-X,-X,turn,L)
            rate = -np.unwrap(np.angle(a[:end]))
            v = np.interp(back,T,rate)-np.interp(s,T,rate)
            panel.update(back=float(back[1]),net=float(v[1]/v[0]-1))
        except ArithmeticError:
            pass
    return panel


def trial(key):
    size,mode,grid = key.split("_")
    L,n = int(size),int(grid)
    light = mode=="light"
    a,_ = e.launch("AB",20,L,n,.01 if light else 0.,"light" if light else "off")
    if mode in ("plus","minus"):
        j = L*n//2
        value = a.z[0,0,j]
        a.z[0,0,j] = np.nextafter(value.real,np.inf if mode=="plus" else -np.inf)+1j*value.imag
    shift = np.exp(2j*np.pi*e.grid(L,n)/L)
    prev = np.array([0.,20.])
    E = float(e.p.energy(a,n).sum()) if light else None
    marks,charge,energy = [],[],[]
    ok = True
    for i in range(9217):
        if i:
            e.q.step(a,n,n//8)
        if light and i%32==0:
            energy.append(float(e.p.energy(a,n).sum()/E-1))
        points = [e.centre(z,n,shift,prev[j],L) for j,z in enumerate(a.z)]
        if not np.all(np.isfinite(points)) or min(k[2] for k in points)<.25:
            break
        prev = np.array([u[0] for u in points])
        charge.append((i/8,*prev,points[0][1],points[1][1]))
        if ok:
            try:
                xs = []
                for z,j in zip(a.z,prev):
                    mid = int(round(n*j))
                    xs.append(mid/n+e.f.mark(np.roll(z,-mid,axis=1),n))
                marks.append((i/8,*xs,*[e.tap(z,n,j) for z,j in zip(a.z,xs)]))
            except ArithmeticError:
                ok = False
    out = dict(energy=energy)
    if light:
        above = np.flatnonzero(abs(np.array(energy))>.01)
        out.update(drift=max(map(abs,energy)),early=max(map(abs,energy[:145])),
                   first_drift=4*int(above[0]) if len(above) else None)
    for k,data in (("marks",marks),("charge",charge)):
        if len(data)<2:
            raise ArithmeticError("no record")
        out[k]={}
        for step in (1,2):
            v = inspect(*map(np.array,zip(*data[::step])),L)
            if v["reason"]=="horizon" and len(data)<9217:
                v["reason"]="root" if k=="marks" and not ok else "dispersion"
            if light and v["back"] is not None:
                v.update(through=max(map(abs,energy[:int(np.ceil(v["back"]/4))+1])))
            out[k][str(step)] = v
        if not light:
            out[k]["long"] = e.r.evaluate(data,2)["long"]
    return out


def reduce(rows,flags):
    old,new = load("span_guard"),load("crossed_echo")
    controls = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        L,mode,n = key.split("_")
        if mode=="light":
            if v["first_drift"] is not None:
                flags.append(key+" drift")
            continue
        name = "AB_20_rest_off_"+n
        for det in ("marks","charge"):
            a = old[name][det]["long"]
            b = new[name][det]["reference"]["long"]
            c = rows["96_base_"+n]
            if "lost" in c:
                continue
            z = c[det]["long"]
            q = v[det]["long"]
            j = min(map(len,(a,b,z,q)))
            if not j:
                flags.append(key+" empty")
                continue
            def change(x,limit):
                return float(max(abs(np.subtract(x[:limit],q[:limit]))))
            controls[key+"_"+det] = dict(count=j,initial=change(a,j),replay=change(b,j),
                perturbed=change(z,j),early=change(z,min(j,37)))
    check = form_check()
    if max(check.values())>1.e-8:
        flags.append("static range")
    return dict(controls=controls,form=check)


if __name__=="__main__":
    scheduled.study("ring-check","ring_check",{k:sha(scheduled.AREA/k) for k in (
        "crossed_echo_results.json","span_guard_results.json","moment_tangent_results.json",
        "moment_link.py","crossed_audit_results.json","ring_escape.py","return_span.py",
        "field_fall.py","scale_release.py","second_scale.py","background_binding.py",
        "binding_order.py","carrier.py","passage.py","signal_order.py")},trial,reduce)
