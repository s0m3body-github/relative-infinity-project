"""Event-to-event free fall in the static spherical process model (GM/c² = 1)."""
from fractions import Fraction as F
from math import ceil, floor

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational


def cost(u):
    return 1 + u + u*u/2


def radial_drop(release, crossing):
    """Squared speed in units of c², measured locally after release from rest."""
    release, crossing = map(rational, (release, crossing))
    if not 0 <= release <= crossing:
        raise ValueError("Use an inward crossing after release.")
    return 1 - (cost(release)/cost(crossing))**2


def drop_cycles(release, detector, tolerance):
    """Bound body cycles times (light-length per rest cycle)/(source mass length)."""
    a, b, tol = map(rational, (release, detector, tolerance))
    if not (0 < a < b and tol > 0):
        raise ValueError("Use two finite stations with 0 < release < detector potential.")
    sa = cost(a)
    cells = 1
    while True:
        scale = max(100, ceil(4/tol))*cells
        lower = upper = 0
        for i in range(cells+1):
            u = a + (b-a)*F(i, cells)**2
            s = cost(u)
            squared = 4*(b-a)*(sa*s/u**2)**2/((1+(u+a)/2)*(s+sa))
            lo, hi = root_bounds(squared, scale)
            if i > 0:
                lower += lo
            if i < cells:
                upper += hi
        if (upper-lower)/cells <= tol:
            return lower/cells, upper/cells
        cells *= 2


def launch_constants(u, radial_speed2, tangential_speed2):
    """Construct orbit labels from squared local speed ratios to light."""
    u, vr2, vt2 = map(rational, (u, radial_speed2, tangential_speed2))
    if u <= 0 or vr2 < 0 or vt2 < 0 or vr2+vt2 >= 1:
        raise ValueError("Require a finite station and local subluminal motion.")
    boost2 = 1/(1-vr2-vt2)
    return boost2/cost(u)**2, boost2*vt2*(cost(u)/u)**2


def orbit_constants(a, b):
    """Energy and angular momentum squared from the two stationary turning radii."""
    sa, sb = cost(a), cost(b)
    determinant = b*b*sa**4 - a*a*sb**4
    if determinant <= 0:
        raise ValueError("This pair does not define the required bound orbit.")
    energy2 = (b*b*sa**2 - a*a*sb**2)/determinant
    angular2 = (energy2*sb**4 - sb**2)/b**2
    if not (0 < energy2 < 1 and angular2 > 0):
        raise ValueError("Require a bound timelike orbit with angular momentum.")
    return energy2, angular2


def radial_slope2(u, energy2, angular2):
    s = cost(u)
    return (energy2*s**4 - s**2)/angular2 - u*u


def shell_curvature(left, right, f_left, f_mid, f_right):
    return 2*(2*f_mid - f_left - f_right)/(right-left)**2


def shell_step(u, slope, parameter, center, curvature):
    """One signed local conic step, restricted by the caller to the current shell."""
    u, slope, t, center, k = map(rational, (u, slope, parameter, center, curvature))
    if k <= 0:
        raise ValueError("This step requires positive curvature.")
    w = k*t*t
    return (center + ((1-w)*(u-center) + 2*t*slope)/(1+w),
            ((1-w)*slope - 2*t*k*(u-center))/(1+w))


def atan_small(x, scale):
    """Alternating rational enclosure for 0 <= x <= 1/2."""
    value, power, n = x, x, 0
    while True:
        n += 1
        power *= -x*x
        term = power/(2*n+1)
        if abs(term)*scale <= 1:
            return min(value, value+term), max(value, value+term)
        value += term


def atan_bounds(x, pi, scale):
    if x > 1:
        lo, hi = atan_bounds(1/x, pi, scale)
        return pi[0]/2-hi, pi[1]/2-lo
    if x > F(1, 2):
        lo, hi = atan_small((1-x)/(1+x), scale)
        return pi[0]/4-hi, pi[1]/4-lo
    return atan_small(x, scale)


def advance_bounds(apocentre_u, pericentre_u, tolerance):
    """Bound advance in turns on a finite mesh and all its refinements."""
    a, b, tol = map(rational, (apocentre_u, pericentre_u, tolerance))
    if not (0 < a < b < 1 and tol > 0):
        raise ValueError("Require 0 < u_apo < u_peri < 1 and positive tolerance.")
    energy2, angular2 = orbit_constants(a, b)
    # Absolute derivative bounds for (E² s⁴ - s²)/j² on [a,b].
    s, ds = cost(b), 1+b
    second = (energy2*(12*s*s*ds*ds + 4*s**3) + 2*ds*ds + 2*s)/angular2
    third = (energy2*(24*s*ds**3 + 36*s*s*ds) + 6*ds)/angular2
    lower_shape = 1 - second/2
    if lower_shape <= F(1, 2):
        raise ValueError("This weak-field refinement certificate does not cover the orbit.")
    cells = 2
    while True:
        h = (b-a)/cells
        delta = third*h*h/(12*(b-a))
        # Both the target mesh and each subdivision are within 2*delta of
        # the smooth comparison angle (in turns). Allow both displacements.
        if lower_shape-delta <= F(1, 2) or 8*delta >= tol:
            cells *= 2
            continue
        scale = max(10**16, ceil(1/tol)**2) * cells**2
        at5 = atan_small(F(1, 5), scale)
        at239 = atan_small(F(1, 239), scale)
        pi = 16*at5[0]-4*at239[1], 16*at5[1]-4*at239[0]
        low_sum = high_sum = 0
        left, f_left, root_left = a, F(0), (F(0), F(0))
        for i in range(1, cells+1):
            right = a + i*h
            f_right = radial_slope2(right, energy2, angular2)
            f_mid = radial_slope2((left+right)/2, energy2, angular2)
            k = shell_curvature(left, right, f_left, f_mid, f_right)
            root_right = root_bounds(f_right, scale)
            kl, kh = root_bounds(k, scale)
            small = root_left[0]+root_right[0]
            if not small or not kl:
                # Increase arithmetic precision for near-coincident turning radii.
                break
            zl = F(floor(scale*kl*h/(root_left[1]+root_right[1])), scale)
            zh = F(ceil(scale*kh*h/small), scale)
            low_sum += floor(scale*2*atan_bounds(zl, pi, scale)[0]/kh)
            high_sum += ceil(scale*2*atan_bounds(zh, pi, scale)[1]/kl)
            left, f_left, root_left = right, f_right, root_right
        else:
            lo = low_sum/(scale*pi[1])-1 - 4*delta
            hi = high_sum/(scale*pi[0])-1 + 4*delta
            if hi-lo <= tol:
                return lo, hi, cells
        cells *= 2


def potential_at_radius(radius):
    """Choose a rational station on the exterior branch R = 1/u + 1 + u/2."""
    if radius <= F(5, 2):
        raise ValueError("The benchmark uses R > 2.5 in mass lengths.")
    lo, hi = F(0), F(1)
    for _ in range(96):
        mid = (lo+hi)/2
        if cost(mid) > radius*mid:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


if __name__ == "__main__":
    from gravity.orbits.finite_schwarzschild_orbit import advance_turns, s2_semilatus

    assert radial_drop("0.01", "0.01") == 0
    assert 0 < radial_drop("0.01", "0.02") < 1
    # Reversal and the quadratic invariant of an individual finite step.
    start = F(1, 4), F(2, 7)
    center, k, step = F(1, 3), F(7, 8), F(1, 70)
    new = shell_step(*start, step, center, k)
    assert shell_step(*new, -step, center, k) == start
    assert new[1]**2 + k*(new[0]-center)**2 == start[1]**2 + k*(start[0]-center)**2

    e = F("0.884649")
    p = s2_semilatus(F("4.261e6"), F("8.2467"), F("125.058"), e)
    targets = p/(1-e), p/(1+e)
    a, b = map(potential_at_radius, targets)
    outer, inner = cost(a)/a, cost(b)/b
    assert all(abs(x/y-1) < F("1e-23") for x, y in zip((outer, inner), targets))
    energy2, angular2 = orbit_constants(a, b)
    assert radial_slope2(a, energy2, angular2) == radial_slope2(b, energy2, angular2) == 0
    for turn in (a, b):
        speed2 = 1 - 1/(energy2*cost(turn)**2)
        assert launch_constants(turn, 0, speed2) == (energy2, angular2)
    tolerance = F("0.00001")/21600
    low, high, cells = advance_bounds(a, b, tolerance)
    gr_low, gr_high, _ = advance_turns(2*outer*inner/(outer+inner),
                                       (outer-inner)/(outer+inner), tolerance)
    print(f"Radial drop from u=0.01 to 0.02: local v²/c² = {float(radial_drop('0.01', '0.02')):.9f}")
    drop_lo, drop_hi = drop_cycles("0.01", "0.02", 1)
    assert drop_hi-drop_lo <= 1
    print(f"Onboard cycles in units of m/light-length per rest cycle: "
          f"[{floor(drop_lo*100)/100:.2f}, {ceil(drop_hi*100)/100:.2f}]")
    print(f"{cells} shells, advance in arcminutes per radial cycle:")
    for label, lo, hi in (("finite fall", low, high), ("Schwarzschild", gr_low, gr_high),
                          ("finite minus GR", low-gr_high, high-gr_low)):
        print(f"{label}: [{floor(lo*21600*10**6)/10**6:.6f}, {ceil(hi*21600*10**6)/10**6:.6f}]")
