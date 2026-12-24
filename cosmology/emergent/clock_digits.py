"""Centred response by a decimal power-series propagator independent of the spectral solve."""
from contextlib import contextmanager
from decimal import Decimal as D, localcontext, getcontext
from rip_queue.data import sha
from . import scheduled

PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679")
R0,R2 = D(".26595975542542"),D("-.13789078948")
LEVELS = {"low":(52,116,60),"high":(72,152,80),"digits":(72,116,60),"series":(72,152,60)}


@contextmanager
def context(precision):
    with localcontext() as c:
        c.prec = precision
        yield c


def cs(a):
    s,c,t,u = a,D(1),a,D(1)
    for i in range(2,2*getcontext().prec,2):
        t *= -a*a/(i*(i+1))
        u *= -a*a/(i*(i-1))
        s,c = s+t,c+u
        if s+t==s and c+u==c:
            break
    return s,c


def K(a):
    s,c = cs(a)
    return -a/(4*s*c)-(PI**2/3-a*a)/(8*s*s)


def angle(letter):
    if letter!="C":
        return D(dict(A=".6",B=".85",D="1.29877495384")[letter])
    target = K(D(".60"))
    lo,hi = D("1.2"),D("1.4")
    for _ in range(4*getcontext().prec):
        x = (lo+hi)/2
        if x==lo or x==hi:
            break
        if K(x)<target:
            hi = x
        else:
            lo = x
    return (lo+hi)/2


def static(a,k):
    s,c = cs(a)
    z = k/(2*s)
    dz = -z*c/s
    f,g = (a*z).exp(),(PI*z).exp()
    return PI*k/(2*c)*( (f-1/f)*(z+a*dz)/(g-1/g) -
                          (f+1/f)*(g+1/g)*PI*dz/(g-1/g)**2 )


def mul(a,b):
    v = [D(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                v[i+j] += x*y
    return v


def coefficients(z,s,c,sh,ch,u):
    # Polynomials in w. Pad to D^2 degree throughout the numerator.
    Z = [z,-z]
    Z2 = mul(Z,Z)
    Z3 = mul(Z2,Z)
    den = mul(Z2,Z2)
    den[0] += 1
    for i,v in enumerate(Z2):
        den[i] += 2*c*v
    A = [2*s*ch*(x+y) for x,y in zip(Z+[0,0],Z3)]
    B = [2*s*sh*(x-y) for x,y in zip(Z+[0,0],Z3)]
    A.append(D(0))
    B.append(D(0))
    den2 = mul(den,den)
    q = [s*(p-r) for p,r in zip(den2+[0],[0]+den2)]
    matrices = []
    for h,aa,ab,bb,af,bf in zip(den2,mul(A,A),mul(A,B),mul(B,B),mul(A,den),mul(B,den)):
        plus = (1+c)*h
        minus = (c-1)*h
        matrices.append(((-2*ab,-plus-aa-3*bb,0,h,-bf),
                         (minus+3*aa+bb,2*ab,-h,0,-af),
                         (0,u*h,-2*ab,-plus+aa-bb,0),
                         (-u*h,0,minus+aa-bb,2*ab,0)))
    return q,matrices


def shoot(a,k,nu,count,order):
    """Odd boundary conditions on b and t, gain -r(0)/(omega*A(0))."""
    if not nu:
        raise ValueError("use the static transform at zero frequency")
    s,c = cs(a)
    sh,ch = cs(a/2)
    h = D(".5")
    z = D(1)
    # Columns are homogeneous seeds a and r, then the imposed cosine.
    state = [[D(int(i==2*j)) if j<2 else D(0) for i in range(4)] for j in range(3)]
    cp,sp = D(1),D(0)
    beta = k/s
    for _ in range(count):
        q,M = coefficients(z,s,c,sh,ch,nu*nu)
        drives = [cp]
        ct,st = cp,sp
        for n in range(order):
            ct,st = (n*ct-beta*st)/(n+1),(n*st+beta*ct)/(n+1)
            drives.append(ct)
        # Drive evaluated analytically at the next left endpoint.
        z *= h
        sp,cp = cs(-beta*z.ln())
        for col in range(3):
            y = [state[col]]
            for n in range(order):
                b = [D(0)]*4
                for j in range(min(n+1,9)):
                    v = y[n-j]
                    d = (n-j)*q[j+1]
                    for i,row in enumerate(M[j]):
                        t = (row[0]*v[0]+row[1]*v[1]+row[2]*v[2]+row[3]*v[3]-d*v[i])
                        if col==2:
                            t += row[4]*drives[n-j]
                        b[i] += t
                y.append([v/((n+1)*q[0]) for v in b])
            v = y[-1]
            for w in reversed(y[:-1]):
                v = [x+h*t for x,t in zip(w,v)]
            state[col] = v
    x,y,f = state
    r = (x[3]*f[1]-x[1]*f[3])/(x[1]*y[3]-x[3]*y[1])
    return -r/(c*(2*sh))


def interpolate(x,y):
    # Ascending powers of the interpolating polynomial.
    z = list(y)
    for j in range(1,len(x)):
        for i in range(len(x)-1,j-1,-1):
            z[i] = (z[i]-z[i-1])/(x[i]-x[i-j])
    coef = [z[-1]]
    for i in range(len(x)-2,-1,-1):
        coef = [v-x[i]*w for v,w in zip([z[i]]+coef,coef+[0])]
    return coef


def trial(key):
    level,letter,tag,num = key.split("_")
    prec,order,steps = LEVELS[level]
    with context(prec):
        a,k = angle(letter),D(num)
        r = R0+R2*k*k
        slopes = dict(line=R0,curve=r,near=r+D("1e-8"),off=r+D(".0001"),null=D(1))
        nu = k if tag=="time" else k*slopes[tag]
        v = shoot(a,0 if tag=="time" else k,nu,steps,order)
        return dict(value=str(v),static=str(static(a,k)),angle=str(a),K=str(K(a)))


def reduce(rows,flags):
    out = {}
    with context(62):
        valid = {k:v for k,v in rows.items() if "value" in v}
        for key,row in valid.items():
            level,letter,tag,num = key.split("_")
            if tag=="null":
                if abs(D(row["value"])-1)>D("1e-23"):
                    flags.append(key+" null")
                continue
            if letter=="A":
                continue
            base = valid.get("_".join((level,"A",tag,num)))
            if not base:
                flags.append(key+" base")
                continue
            panel = out.setdefault(letter,{}).setdefault(num,{}).setdefault(level,{})
            k = D(num)
            delta = D(row["value"])-D(base["value"])
            panel[tag] = str(delta)
            if tag=="time":
                spatial = D(row["static"])-D(base["static"])
                panel.update(negative_space=str(-spatial),geometry=str(delta+spatial),
                             quartic=str((delta+spatial)/k**4),time2=str(delta/k**2))
        roots = {}
        for letter,series in out.items():
            for num,levels in series.items():
                k = D(num)
                for level,panel in levels.items():
                    if all(name in panel for name in ("curve","near","off")):
                        x = [D(panel[name]) for name in ("curve","near","off")]
                        gap = interpolate(x,[D(0),D("1e-8"),D(".0001")])[0]
                        panel.update(gap=str(gap),apparent_r4=str(gap/k**4))
                        if level=="high" and letter=="C":
                            roots[k*k] = R0+R2*k*k+gap
                    if level!="high" or "low" not in levels:
                        continue
                    for tag in ("line","curve","time","geometry"):
                        if tag not in panel or tag not in levels["low"]:
                            continue
                        q = D(panel[tag])
                        change = abs(q-D(levels["low"][tag]))
                        panel[tag+"_change"] = str(change)
                        panel[tag+"_resolved"] = bool(abs(q)>4*max(change,D("1e-28")))
                        if tag=="geometry":
                            continue
                        for little,u in series.items():
                            v = u.get(level,{})
                            if 2*D(little)==k and tag in v and D(v[tag]):
                                panel[tag+"_ratio"] = str(q/D(v[tag]))
        fits = []
        for n in (3,4,5,6):
            if len(roots)>=n:
                x = sorted(roots)[:n]
                fits.append([str(z) for z in interpolate(x,[roots[t] for t in x])[:3]])
    return dict(panels=out,root_coefficients=fits)


if __name__=="__main__":
    scheduled.study("clock-digits","clock_digits",{"forecast":sha(scheduled.AREA/"scale_forecast.md")},
                    trial,reduce)
