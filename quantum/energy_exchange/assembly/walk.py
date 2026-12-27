"""Extract Preiss et al. Fig. 3 and propagate two particles at the published settings."""
from base64 import b64decode
from itertools import combinations_with_replacement
from pathlib import Path
from zlib import decompress
import numpy as np
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import expm_multiply

# Frequencies in cycles/s, final duration in ms. Table I, same-site panel IV only.
SETTINGS = [(227, 12, 161, 274, 2.1), (160, 9, 216, 168, 3.),
            (108, 4, 255, 109, 5.), (59, 3, 299, 34, 10.9)]
CAP = [.06, .11, .23, 1.10]
CENTRES = [149.6694, 387.5034, 625.4199, 863.2520]
TICKS = [(234.4551, 275.9321, .2), (474.4971, 515.9746, .2),
         (710.1592, 768.8027, .4), (948.3291, 994.2119, 1.)]


def histogram(bins, cap):
    # A full bin either side of each colour boundary, treating end colours as clipped.
    unit = cap/100
    lo = np.maximum(0, bins-1)*unit
    hi = np.where(bins == 99, 2., (bins+2)*unit)
    mid = np.where(bins == 0, 0., (bins+.5)*unit)
    off = ~np.eye(len(bins), dtype=bool)
    return dict(lower=max(lo.trace(), 2-hi[off].sum())/2,
                upper=min(hi.trace(), 2-lo[off].sum())/2,
                midpoint=mid.trace()/2, visible_sum=mid.sum(),
                sum_range=[lo.sum(), hi.sum()], saturated=int((bins == 99).sum()),
                asymmetry=int(abs(bins-bins.T).max()), cells=bins.tolist())


def extract(i, reference=False):
    data = [b64decode(b) for b in Path(__file__).with_name("figure-input.txt").read_bytes().splitlines()]
    which = 0 if i == 0 and not reference else 1
    width, x0, top = [(627, 74.6225586, 395.3051758), (3598, 75.1225586, 395.4702149)][which]

    def array(a):
        return np.frombuffer(a, dtype=np.uint8)

    def image(a):
        return array(decompress(a)).reshape(-1, width)

    def colours(a):
        return array(a).reshape(-1, 3).astype(int)

    img, alpha = image(data[which]), image(data[5+which])
    lut, scale = colours(data[3+which]), colours(data[2])
    dist = ((lut[:, None]-scale)**2).sum(axis=2)
    s = np.arange(-11, 12)
    x = ((CENTRES[i]+6.54*s-x0)/.24).astype(int)
    y = ((top-(126.85 if reference else 319.85)-6.54*s)/.24).astype(int)
    pal = dist.argmin(axis=1)

    def sample(dx, dy):
        return pal[img[y[:, None]+dy, x+dx]]

    cells = sample(0, 0)
    record = histogram(cells, CAP[i])
    record.update(shift=max(int(abs(cells-sample(dx, dy)).max()) for dx in (-3, 0, 3) for dy in (-3, 0, 3)),
                  palette_error=int(dist.min(axis=1)[img[y[:, None], x]].max()),
                  min_alpha=int(alpha[y[:, None], x].min()))
    if not reference:
        # The beside-panel density comes from the same observations.
        curve = data[7].decode().splitlines()[24*i:24*(i+1)]
        x0, x1, tick = TICKS[i]
        start = float(curve[0].split()[5])
        density = np.array([(start+float(r.split()[0])-x0)*tick/(x1-x0) for r in curve[1:]])[::-1]
        record.update(density=density.tolist(), total=density.sum(), center=density[11])
    return record


def walk(n, j, u, ms, slope=0.):
    x = np.arange(n)-n//2
    hop = diags([-j, slope*x, -j], [-1, 0, 1], shape=(n, n))
    h = kron(hop, eye(n))+kron(eye(n), hop)+diags(u*np.eye(n).ravel())
    start = np.zeros(n*n)
    start[n*n//2] = 1.
    z = expm_multiply(-2j*np.pi*ms*.001*h.tocsr(), start)
    return 2*abs(z.reshape(n, n))**2


def occupations(n, j, u, ms, slope):
    # Direct Fock-space check. Each column hops to a neighbour with a bosonic factor.
    basis = list(combinations_with_replacement(range(n), 2))
    loc = {b: i for i, b in enumerate(basis)}
    h = np.zeros((len(loc), len(loc)))
    for b, col in loc.items():
        h[col, col] = u*(b[0] == b[1])+slope*(sum(b)-n+1)
        for k in set(b):
            other = sum(b)-k
            for y in (k-1, k+1):
                if 0 <= y < n:
                    row = loc[tuple(sorted((y, other)))]
                    h[row, col] = -j*np.sqrt(b.count(k)*(1+b.count(y)))
    e, v = np.linalg.eigh(h)
    p = abs(v@(np.exp(-2j*np.pi*ms*.001*e)*v[loc[(n//2, n//2)]]))**2
    result = np.zeros((n, n))
    for (a, b), w in zip(basis, p):
        result[a, b] += w
        result[b, a] += w
    return result


def compare(gamma, obs, cap):
    z = np.asarray(obs["cells"])
    step = cap/100
    diff = gamma-np.where(z == 0, 0., (z+.5)*step)
    distance = np.maximum(0., np.maximum(z*step-gamma, np.where(z == 99, 0., gamma-(z+1)*step)))
    pred = gamma.trace()/2
    score = dict(double=pred, central=gamma[11].sum(), delta=pred-obs["midpoint"],
                 interval=[pred-obs["upper"], pred-obs["lower"]],
                 outside=int((distance > step+1e-12).sum()), max_bins=float(distance.max()/step),
                 rms=float(np.sqrt((diff**2).mean())))
    if "density" in obs:
        d = gamma.sum(axis=1)-obs["density"]
        score.update(density_rms=float(np.sqrt((d*d).mean())), center_residual=d[11])
    return score


def trial(i, part):
    j, dj, u, fit, t = SETTINGS[i]
    obs, ref = extract(i), extract(i, True)
    if part == "read":
        return dict(measured=obs, printed=ref, settings=SETTINGS[i], cap=CAP[i], flags=[])
    if part.startswith("scan"):
        trials = [(j+dj*(int(part[-1])-2)/2, u*(1+.015*k), 0) for k in range(-2, 3)]
    elif part == "gradient":
        trials = [(j, u, g) for g in (-20, 20)]
    else:
        trials = [(fit if part == "fit" else j, 0 if part == "free" else u, 0)]
    flags, cases = [], []
    for J, U, G in trials:
        g = walk(23, J, U, t, G)
        x = compare(g, obs, CAP[i])
        x.update(j=J, u=U, gradient=G, norm=abs(g.sum()-2))
        if x["norm"] > 1e-10:
            flags.append("norm")
        if not part.startswith("scan"):
            h = walk(41, J, U, t, G)
            x.update(reference=compare(g, ref, CAP[i]), gamma=g.tolist(),
                     size=abs(h.trace()-g.trace())/2, extended=h.trace()/2,
                     size_max=abs(h[9:-9, 9:-9]-g).max(),
                     fock=abs(g-occupations(23, J, U, t, G)).max())
            if x["fock"] > 1e-10:
                flags.append("coordinates")
        cases.append(x)
    return dict(cases=cases, flags=flags)
