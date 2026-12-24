"""An ordinary route for setup and a possible short route following contact."""
import numpy as np
from .records import table, residual

AXES = "XYZ"
# Uniform two-bit Pauli frame, ordered by X and Z signs. Y is their product.
FRAME = np.array([[1, 1, 1], [1, -1, -1], [-1, -1, 1], [-1, 1, -1]])


def states():
    return {r["states"]: (int(r["events"]), float(r["fids"]), float(r["fids_err"]))
            for r in table("teleportation_data") if r["states"] != "Avg"}


def gates():
    data = {r[""]: r for r in table("sweep_window_length_teleportation")}
    return {" ".join(k.split()): {a: (float(data[a][k]), float(data[a+" u"][k]))
            for a in ("X", "Y", "Z", "avg")} for k in data["avg"] if k}


def messages():
    a, b = table("sweep_BSM_Charlie")
    return {k: (float(a[k]), float(b[k])) for k in a if k}


def link(name, herald=None):
    rows = table(name+"_correlations")
    aligned = []
    for h in (0, 1) if herald is None else (herald,):
        values = []
        for axis in AXES:
            key = axis*2 + "_psi" + str(h)
            p = np.array([float(r[key]) for r in rows])
            if abs(p.sum()-1)>1e-8:
                raise ValueError(key)
            sign = -1 if axis=="Z" or h==1 else 1
            values.append(sign*(p @ np.array([1,-1,-1,1])))
        aligned.append(values)
    return np.mean(aligned, axis=0)


def recover(v, message):
    # Average unreported signs before taking the best decision on each known frame.
    groups = {"none": [[0,1,2,3]], "x": [[0,1],[2,3]],
              "z": [[0,2],[1,3]], "both": [[0],[1],[2],[3]]}
    visible = sum(abs(FRAME[g].sum(axis=0)) for g in groups[message])/4
    return (1 + visible*v)/2


def model():
    v = link("AB")*link("BC")
    gain = (2*gates()["15 ns"]["Z"][0]-1)/v[2]
    return v, gain


def comparison():
    v, gain = model()
    if not 0 <= gain <= 1:
        raise ValueError("unphysical calibration")
    variants = {"links_only": v, "pooled_Z": gain*v, "no_resource": v*0,
                "rotated_XY": gain*v[[1,0,2]], "isotropic_budget": np.full(3, 1-2*.305)}
    for a in (0,1):
        for b in (0,1):
            variants[f"herald{a}{b}"] = gain*link("AB",a)*link("BC",b)
    reports = {}
    for key, visibility in variants.items():
        p = recover(visibility, "both")
        reports[key] = dict(
            six={s: residual(p[AXES.index(s[-1])], (y,u)) for s, (_,y,u) in states().items()},
            gates={k: {axis: residual(pred, values[axis]) for axis, pred in
                   zip(("X","Y","Z","avg"), [*p, np.mean(p)])} for k, values in gates().items()},
            messages={k: residual(.5 if k=="no ff" else np.mean(p), obs)
                      for k, obs in messages().items()})
    return dict(link_AB=link("AB").tolist(), link_BC=link("BC").tolist(), gain=gain,
                frames={k: recover(v*gain, k).tolist() for k in ("none","x","z","both")},
                tests=reports, pfaff=dict(calibration=[.77,.03], relabelled=residual(.5,(.50,.03))))


def timeline(distance, shortcut, mode, resource):
    if not 0 < shortcut < distance or mode not in ("readable","masked"):
        raise ValueError("invalid paths")
    if resource not in ("spent","retained","renewed"):
        raise ValueError("invalid consumption")
    ready = distance
    return ready, ready + (shortcut if mode=="readable" else distance), resource!="spent"


def joint_record(strength, alpha):
    """Signed differences in local probabilities between two new sender inputs."""
    if max(abs(strength), abs(alpha))>1:
        raise ValueError("unphysical contrast")
    mass = {}
    for bit in (1, -1):
        mass[bit] = {(r,t): sum((1+r*bit*f*strength)*(1+t*alpha*f)/8
                                 for f in (1,-1))
                     for r in (1,-1) for t in (1,-1)}
    delta = {k: mass[1][k]-mass[-1][k] for k in mass[1]}
    return dict(readout=sum(v for (r,t),v in delta.items() if r==1),
                probe=sum(v for (r,t),v in delta.items() if t==1),
                product=sum(v for (r,t),v in delta.items() if r==t),
                tv=sum(map(abs,delta.values()))/2)


def relay(mode, resource, seed, n=2**20, fraction=1., alpha=0.):
    # All variants use matched bits, errors and frames. No previously known payload.
    if not 0 <= fraction <= 1 or abs(alpha)>1:
        raise ValueError("invalid signal")
    v, gain = model()
    visibility = v*gain
    ready, read, again = timeline(64, 1, mode, resource)
    rng = np.random.default_rng(746321+seed)
    axes = rng.integers(3, size=n)
    bit = rng.integers(2, size=n)*2-1
    frame = FRAME[rng.integers(4, size=n), axes]
    error = np.where(rng.random(n) < (1+visibility[axes])/2, 1, -1)
    open_channel = (rng.random(n) < fraction) & (mode=="readable")
    early = bit*error*np.where(open_channel, 1, frame)
    late = bit*error
    second_capacity = visibility[axes] if again else np.zeros(n)
    second = rng.random(n) < (1+second_capacity)/2
    probe = np.where(rng.random(n) < (1+alpha*frame)/2, 1, -1)
    def contrast(x):
        return float(np.mean(x[bit==1]==1)-np.mean(x[bit==-1]==1))
    strength = float(visibility.mean())
    early_gain = strength*fraction if mode=="readable" else 0.
    return dict(count=n, setup=ready, earliest_spin_information_tick=read if fraction else 128,
                second_setup_cost=64 if resource=="renewed" else 0,
                observed=dict(early=float(np.mean(early==bit)), corrected=float(np.mean(late==bit)),
                              second=float(np.mean(second)),
                              signed=contrast(early), probe=contrast(probe),
                              joint=contrast(early*probe)),
                expected=dict(early=(1+early_gain)/2, corrected=(1+strength)/2,
                              second=(1+strength*again)/2, signed=early_gain,
                              probe=0., joint=alpha*(strength-early_gain)))
