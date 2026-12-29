"""What can late-cued population means require of a retained state?

Arrays have rows SL, LS and columns first, second. In the optimization the
unit of time is the hypothetical upper limit on the recorded reproduction.
"""
from itertools import product
from math import exp

import numpy as np
from scipy.optimize import linprog

WINDOWS = (2080, 3120, 4160, 6240)
CUTS = (0., .0319, .1, .2)


def by_order(y):
    short, long = y
    return np.array([[short[0], long[1]], [long[0], short[1]]], dtype=float)


def minimum(y, q):
    if y.shape != (2, 2) or not np.all((0 <= y) & (y <= 1)) or not 0 <= q < 1:
        raise ValueError("Check window, shape or deletion rate")
    return max(0., float((1-q)*max(abs(y[1]-y[0])) - q))


def construct(y, q):
    """Three states. Make binary outputs and drop a chosen mass from each tail."""
    v = minimum(y, q)
    # Intervals of possible pre-selection Bernoulli means.
    left = (1-q)*y
    right = left+q
    common = left.max(axis=0)
    full = np.minimum(common, right)
    # Common state of mass 1-v and two order-specific states of mass v.
    base = np.minimum(full.min(axis=0), 1-v)
    decoder = np.zeros((3, 2))
    if v < 1:
        decoder[0] = base/(1-v)
    if v > 1e-14:
        decoder[1:] = (full-base)/v
    states = np.array([[1-v, v, 0.], [1-v, 0., v]])
    achieved = states @ decoder
    dropped_one = achieved-left
    dropped_zero = q-dropped_one
    if (decoder.min() < -1e-10 or decoder.max() > 1+1e-10 or
            min(dropped_one.min(), dropped_zero.min()) < -1e-10 or
            np.max(abs(achieved-full)) > 1e-10):
        raise ValueError("Invalid constructed law")
    # Put machine roundoff at the closed endpoints back on the probability simplex.
    decoder = np.clip(decoder, 0., 1.)
    dropped_one = np.clip(dropped_one, 0., q)
    dropped_zero = q-dropped_one
    recovered = (states @ decoder-dropped_one)/(1-q)
    if np.max(abs(recovered-y)) > 1e-10:
        raise ValueError("Selected means changed")
    return dict(distance=v, states=states.tolist(), decoder=decoder.tolist(),
                dropped_one=dropped_one.tolist(), dropped_zero=dropped_zero.tolist())


def linear(y, q):
    """Independent optimization over latent tables and selective acceptance.

    Randomized bounded readout can be rounded to an endpoint by a common
    random threshold independent of order. Pre-draw one such answer per cue.
    Variables are the two table distributions, accepted submasses by cue,
    then absolute differences of table masses.
    """
    minimum(y, q)  # input validation only
    tables = np.array(list(product((0, 1), repeat=2)))
    eye = np.eye(28)
    p = eye[:8].reshape(2, 4, 28)
    a = eye[8:24].reshape(2, 2, 4, 28)
    diff = eye[24:]
    rhs, eq = [], []
    for i in (0, 1):
        eq.append(p[i].sum(axis=0))
        rhs.append(1.)
        for c in (0, 1):
            eq.extend((a[i, c].sum(axis=0), tables[:, c] @ a[i, c]))
            rhs.extend((1-q, (1-q)*y[i, c]))
    ub = np.vstack(((a-p[:, None]).reshape(-1, 28), p[0]-p[1]-diff, p[1]-p[0]-diff))
    sol = linprog(.5*diff.sum(axis=0), A_ub=ub, b_ub=np.zeros(len(ub)),
                  A_eq=eq, b_eq=rhs, bounds=(0, 1), method="highs")
    if not sol.success:
        raise ValueError(sol.message)
    return float(sol.fun)


def bit(y):
    """Most overlapping two-state solution at zero loss, with a fixed decoder."""
    minimum(y, 0.)
    delta = y[1]-y[0]
    if not delta.any():
        return dict(distance=0., residual=0., decoder=y.tolist(), probabilities=[0., 0.])
    # Intersect the line y0 + t*delta with the unit square.
    bounds = [sorted([-x/d, (1-x)/d]) for x, d in zip(y[0], delta) if d]
    a, b = max(k[0] for k in bounds), min(k[1] for k in bounds)
    prob = (np.array([0., 1.])-a)/(b-a)
    decoder = y[0]+np.outer([a, b], delta)
    if np.min(decoder) < -1e-10 or np.max(decoder) > 1+1e-10:
        raise ValueError("Decoder beyond window")
    decoder = np.clip(decoder, 0., 1.)
    observed = np.column_stack((1-prob, prob)) @ decoder
    return dict(distance=float(prob[1]-prob[0]), decoder=decoder.tolist(),
                probabilities=prob.tolist(), residual=float(np.max(abs(observed-y))))


def budget(d, total):
    """Weaker bound when only a sum of average cell loss rates is available."""
    return float(max(0., max(d)-total, (sum(d)-total)/2))


def no_ceiling(y):
    """Two states, no other decoder input, no loss, nonnegative duration in seconds."""
    low, high = y.min(axis=0), y.max(axis=0)
    if low.min() < 0 or np.prod(y[1]-y[0]) >= 0:
        raise ValueError("Need opposite changes and nonnegative outputs")
    ratios = low/(high-low)
    distance = float(1/(1+ratios.sum()))
    # Independent finite-square construction. Choose a ceiling above both axis intercepts.
    u = float(high.max()*(1+ratios.sum()) + 1.)
    witness = bit(y/u)
    if abs(witness["distance"]-distance) > 1e-10:
        raise ValueError("The line segment and ratio calculations disagree")
    return dict(distance=distance, probabilities=witness["probabilities"],
                decoder_seconds=(np.array(witness["decoder"])*u).tolist())


def sensitivity(panel):
    """Post hoc check prompted by the identical two-state bounds for three windows."""
    reads = panel["fits"]["single-late"]["reads"]
    y = by_order(reads["central-22"]["seconds"])
    ranges = {}
    for key, w in panel["windows"]["late"].items():
        bounds = np.array(w["seconds"])
        near = no_ceiling(by_order([bounds[0, :, 1], bounds[1, :, 0]]))
        far = no_ceiling(by_order([bounds[0, :, 0], bounds[1, :, 1]]))
        ranges[key] = [near["distance"], far["distance"]]
    return dict(central=no_ceiling(y), rectangles=ranges,
                traces=[no_ceiling(by_order(row["seconds"]))["distance"] for row in reads.values()],
                three_state_examples=[dict(ceiling=u, distance=minimum(y/u, 0.))
                                      for u in (10., 100., 1000.)])


def conditional_tables():
    # Reported coefficients in Tables S11, S12. Zero participant random intercept.
    result = {}
    for late in (0, 1):
        short = [1.04*exp(.051-.044*j) for j in (0, 1)]
        long = [2.08*exp(-.057-.007*late+.033*j-.101*late*j) for j in (0, 1)]
        result["late" if late else "early"] = dict(seconds=[short, long],
                                                  contrast=np.subtract(long, short).tolist())
    return result


def compare(panel):
    estimates = panel["fits"]["single-late"]
    out = {}
    for mode in ("early", "late"):
        row = panel["fits"]["single-"+mode]["reads"]["central-22"]
        y = by_order(row["seconds"])
        blind = y.mean(axis=0)
        template = np.array([[1.04, 2.08], [2.08, 1.04]])
        out[mode] = dict(SL_LS=y.tolist(), mean_contrast=float(np.mean(row["contrast"])),
                         blind_fit=blind.tolist(), blind_errors=(blind-y).tolist(),
                         template_errors=(template-y).tolist())
    out["model_tables"] = conditional_tables()
    out["all_traces"] = len(estimates["reads"])
    return out


def evaluate(panel, ms):
    u = ms/1000
    fits = panel["fits"]["single-late"]["reads"]
    y = by_order(fits["central-22"]["seconds"])/u
    d = abs(y[1]-y[0])
    critical = float(max(d)/(1+max(d)))
    calculations = []
    peak = 0.
    for q in (*CUTS, critical):
        lower = minimum(y, q)
        lp = linear(y, q)
        peak = max(peak, abs(lower-lp))
        calculations.append(dict(removed=q, minimum=lower, independent=lp,
                                 witness=construct(y, q)))
    # Every trace is a separate sensitivity calculation. Their spread is not a CI.
    for row in fits.values():
        trace = by_order(row["seconds"])/u
        for q in CUTS:
            construct(trace, q)
            peak = max(peak, abs(minimum(trace, q)-linear(trace, q)))
    response = bit(y)
    if response["residual"] > 1e-10 or peak > 1e-8:
        raise ValueError("Independent check failed")
    low = np.array([a/u for a, _ in panel["windows"]["late"]["1"]["contrast"]])
    return dict(window=u, critical=critical, cuts=calculations, two_states=response,
                max_lp_error=peak, lp_checks=len(calculations)+len(fits)*len(CUTS),
                rectangle_zero_loss_lower=float(max(low)),
                pooled_sensitivity={str(n): dict(central=budget(d, n*.0319),
                                                 rectangle=budget(low, n*.0319))
                                    for n in (12, 16)})
