"""Audit published integration and render a trace from the same scored inputs."""
import numpy as np
from .study import integrate, ratio, exchange


def audit(p):
    # Fig 2 shows the continuous cutoff and the sampled phase. Check three
    # conventional reductions for all seven panels, with no row-specific choices.
    lo, hi = p.window

    def reduce(t, trace):
        return integrate(np.interp(t, p.t, trace), t) / integrate(np.interp(t, p.t, p.base), t)

    inside = p.t[(p.t >= lo) & (p.t <= hi)]
    nearest = np.argmin(abs(p.window[:, None] - p.t), axis=1)
    times = dict(inside=inside, linear=np.r_[lo, inside, hi],
                 nearest=p.t[nearest[0]:nearest[1]+1])
    run = exchange(p.pulse, p.od, 512, .125)
    return dict(reductions={k: reduce(t, p.phase) for k, t in times.items()},
                fine_grid_ratio=ratio(run, p.window),
                peak_distance_mrad=float(np.max(abs(p.qm - p.phase))))


def trace_chart(p, data):
    # Plot on a common scale. The phase traces share the measured baseline gain.
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="286" viewBox="0 0 900 286">',
           '<rect width="900" height="286" fill="#ffffff"/>',
           '<g font-family="DejaVu Sans" font-size="16" fill="#334a5c">']
    def x(t):
        return 96+(t+265)*1.32
    def y(v):
        return 111-4050*v

    def line(x1, y1, x2, y2, color, width=1, dash=""):
        out.append(f'<path d="M{x1:.2f} {y1:.2f} L{x2:.2f} {y2:.2f}" fill="none" stroke="{color}" stroke-width="{width}" {dash}/>')

    def label(a, b, text, anchor="middle"):
        out.append(f'<text x="{a:.2f}" y="{b:.2f}" text-anchor="{anchor}">{text}</text>')

    lo, hi = p.window
    out.append(f'<rect x="{x(lo)}" y="24" width="{x(hi)-x(lo)}" height="222" fill="#e2f2ef"/>')
    for v in [-.03, -.02, -.01, 0, .01, .02]:
        label(83, y(v)+5, f"{v:.2f}", "end")
        line(95, y(v), 870, y(v), "#708699" if v==0 else "#cfdce3")
    for t in [-200, -100, 0, 100, 200, 300]:
        label(x(t), 267, str(t))
    label(95, 16, "Probe phase (mrad)", "start")
    label(869, 16, "36 ns   /   optical depth 3.1", "end")
    label(460, 284, "Position in the pulse record (ns)")
    for t, v, err in zip(p.t, p.phase, p.sem):
        line(x(t), y(v-err), x(t), y(v+err), "#40556d", 1.6)
        out.append(f'<circle cx="{x(t)}" cy="{y(v)}" r="3.6" fill="#253b56"/>')
    for vs, color, dash in [(data["exchange_unselected_mrad"], "#128072", 'stroke-dasharray="6 4"'),
                            (data["exchange_mrad"], "#bd491e", "")]:
        for a,b,c,d in zip(p.t, vs, p.t[1:], vs[1:]):
            line(x(a), y(b), x(c), y(d), color, 3.5, dash)
    return "".join(out+['</g></svg>'])
