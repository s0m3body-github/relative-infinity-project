"""Hajduch finite curvature and the Regge reference on a sourced timelike edge."""
from fractions import Fraction as F

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.orbits.finite_free_fall import atan_bounds, atan_small
from gravity.static_fields.finite_gravity import rational


def loop_curvature(plane, half_angles):
    """Compose rational normal-plane transports, oriented in the deficit convention.

    Inputs are tan(angle/2) for rotations or tanh(rapidity/2) for boosts.
    A rotation loop must be on the branch continuously connected to zero deficit.
    """
    if plane not in ("rotation", "boost"):
        raise ValueError("Specify the normal-plane rotation or boost.")
    sign = -1 if plane == "rotation" else 1
    diagonal, off = F(1), F(0)
    for half in map(rational, half_angles):
        if plane == "boost" and abs(half) >= 1:
            raise ValueError("Use a proper finite boost with |tanh(rapidity/2)| < 1.")
        denominator = 1-sign*half*half
        c, s = (1+sign*half*half)/denominator, 2*half/denominator
        diagonal, off = diagonal*c + sign*off*s, off*c + diagonal*s
    if plane == "rotation" and diagonal <= 0:
        raise ValueError("The supported rotation branch has |deficit| < pi/2.")
    return off


def edge_balance(hinges, volume_gradient=0, cosmological_constant=0, matter_term=0):
    """Assemble the dimensionless edge residual from compatible local geometry."""
    result = rational(matter_term) - rational(cosmological_constant)*rational(volume_gradient)
    for area_gradient, plane, transports in hinges:
        result += rational(area_gradient)*loop_curvature(plane, transports)
    return result


def static_gr_shell(mass_length, radius):
    """Rational Schwarzschild reference at exterior isotropic radius r, m = GM/c²."""
    m, r = map(rational, (mass_length, radius))
    if m < 0 or r <= m/2:
        raise ValueError("Use a nonnegative mass and exterior radius r > m/2.")
    half_u = m/(2*r)
    ruler = (1+half_u)**2
    lapse = (1-half_u)/(1+half_u)
    return r*ruler, ruler, lapse


def pi_bounds(scale):
    if not isinstance(scale, int) or scale < 1:
        raise ValueError("Use a positive integer precision.")
    a, b = atan_small(F(1, 5), scale), atan_small(F(1, 239), scale)
    return 16*a[0]-4*b[1], 16*a[1]-4*b[0]


def regular_star_boundary(side, outer):
    """Squared lengths giving non-null edges, triangles and tetrahedra at the tips."""
    return (0 < side < 3 * outer / 8 and 4 * side != outer and 3 * side != outer)


def mass_at_edge(q, side, outer, law, scale):
    """Enclose Gm/c² on the positive-deficit branch of the symmetric four-cell star.

    q is the signed interior interval squared. side and outer are squared
    intervals from either tip to a ring vertex and between ring vertices.
    """
    q, side, outer = map(rational, (q, side, outer))
    if law not in ("Hajduch", "Regge") or not isinstance(scale, int) or scale < 1:
        raise ValueError("Choose Hajduch or Regge and a positive integer precision.")
    s = side-q/4
    if not (regular_star_boundary(side, outer) and 3*outer/8 <= s <= outer/2):
        raise ValueError("Require a nondegenerate timelike edge on the chosen branch.")
    z = (s-outer/2)/(2*s-outer/2)  # cos of the normal-plane dihedral angle
    if z == -F(1, 2):
        return F(0), F(0)
    root_s = root_bounds(s, scale)
    while root_s[0] == 0:
        scale *= 2
        root_s = root_bounds(s, scale)
    pi = pi_bounds(scale)
    sine = root_bounds(1-z*z, scale)
    if sine[0] == 0:  # sin(theta) >= sqrt(3)/2 on this branch
        sine = root_bounds(1-z*z, 2*scale)
    if law == "Hajduch":
        # sin(2*pi - 3*theta) from the signed finite loop rotation.
        factor = 1-4*z*z
        low, high = sine[0]*factor/(4*pi[1]), sine[1]*factor/(4*pi[0])
    else:
        # theta = pi/2 + atan(-cos(theta)/sin(theta)).
        a_low = atan_bounds(-z/sine[1], pi, scale)[0]
        a_high = atan_bounds(-z/sine[0], pi, scale)[1]
        low = max(F(0), F(1, 8)-3*a_high/(4*pi[0]))
        high = F(1, 8)-3*a_low/(4*pi[1])
    numerator = side-q/2
    return numerator*low/root_s[1], numerator*high/root_s[0]


def solve_edge(side, outer, mass_length, tolerance, law="Hajduch"):
    """Enclose the unique q at fixed boundary and source, in squared-length units."""
    side, outer, mass, tol = map(rational, (side, outer, mass_length, tolerance))
    if (law not in ("Hajduch", "Regge") or not regular_star_boundary(side, outer)
            or tol <= 0 or mass < 0):
        raise ValueError("Use an admissible boundary, source, tolerance and law.")
    left, right = 4*side-2*outer, 4*side-3*outer/2
    if mass == 0:
        return right, right
    # pi² < 10 gives a sufficient interior-source bound for both laws.
    if 160*mass**2*(outer/2) >= (outer-side)**2:
        raise ValueError("Source outside the certified positive-deficit domain.")
    scale = 10**6
    while right-left > tol:
        third = (right-left)/3
        probes = (left+third, right-third)
        for q in probes:
            lo, hi = mass_at_edge(q, side, outer, law, scale)
            if mass < lo:
                left = q
                break
            if mass > hi:
                right = q
                break
        else:
            # At most one of the two distinct probes can be the exact root.
            scale *= 4
    return left, right


def split_edge_residual_squared(q, side, outer):
    """Exact Hajduch residual squared on a new midpoint-to-outer-vertex edge.

    Inherit the coarse four-cell geometry and bisect its timelike source edge.
    The two curved triangle pieces have the original rotation deficit.
    """
    q, side, outer = map(rational, (q, side, outer))
    s = side - q / 4
    if not (regular_star_boundary(side, outer) and 3 * outer / 8 <= s < outer / 2):
        raise ValueError("Use the regular rotation branch of the symmetric star.")
    z = (s - outer / 2) / (2 * s - outer / 2)
    curvature_squared = (1 - z*z) * (1 - 4*z*z)**2
    return (-q) * curvature_squared / (16 * s)


if __name__ == "__main__":
    from gravity.orbits.finite_free_fall import cost

    half = F(1, 7)
    for plane, sign in (("rotation", -1), ("boost", 1)):
        assert loop_curvature(plane, [half, -half]) == 0
        combined = 2*half/(1+sign*half**2)
        assert loop_curvature(plane, [half, half]) == loop_curvature(plane, [combined])
    hinges = [(2, "rotation", [half]), (1, "boost", [-half])]
    assert edge_balance(hinges, 3, "0.01") == 2*F(7, 25)-F(7, 24)-F("0.03")
    m = F(1)
    for r in map(F, (2, 4, 8)):
        u = m/r
        s = cost(u)
        old_mass = r*s*(1-((1-u*u/2)/s)**2)/2
        assert old_mass/m == 1 + u/(2+2*u+u*u)
        areal, ruler, lapse = static_gr_shell(m, r)
        assert areal*(1-lapse*lapse)/2 == m
        next_areal, _, _ = static_gr_shell(m, 2*r)
        assert (next_areal-areal)/r == 1-u*u/8
    assert static_gr_shell(0, 4) == (4, 1, 1)
    tol = F("1e-8")
    results = {}
    side = F(5, 2)
    for null_side in (0, 2, F(8, 3)):
        try:
            solve_edge(null_side, 8, 0, tol)
        except ValueError:
            pass
        else:
            raise AssertionError("Null boundary admitted to the regular star")
    for law in ("Regge", "Hajduch"):
        assert solve_edge(side, 8, 0, tol, law) == (-2, -2)
        lo, hi = solve_edge(side, 8, "0.05", tol, law)
        assert hi-lo <= tol
        assert mass_at_edge(lo, side, 8, law, 10**16)[0] >= F("0.05")
        assert mass_at_edge(hi, side, 8, law, 10**16)[1] <= F("0.05")
        results[law] = lo, hi
        print(f"{law}: q approximately {float((lo+hi)/2):.9f}; "
              f"certified width {float(hi-lo):.2g} squared length units")
    assert results["Hajduch"][1] < results["Regge"][0]
    assert split_edge_residual_squared(-2, side, 8) == 0
    # The rational point is a geometry check. Its residual can be obtained
    # independently from the Gram area gradients of the two triangle pieces.
    q = F(-5, 2)
    a, x = q / 4, side - q / 4
    z = (x - 4) / (2*x - 4)
    two_area_gradients_squared = 4 * a**2 / (16 * (-a*x))
    assert split_edge_residual_squared(q, side, 8) == two_area_gradients_squared * (1-z*z) * (1-4*z*z)**2
    # Bound the positive residual on the inherited geometry of the actual coarse root.
    low_q, high_q = results["Hajduch"]
    pi_low, pi_high = pi_bounds(10**12)
    low_residual = pi_low * F("0.05") * root_bounds(-high_q, 10**12)[0] / (side - low_q / 2)
    high_residual = pi_high * F("0.05") * root_bounds(-low_q, 10**12)[1] / (side - high_q / 2)
    assert F("0.06575044") < low_residual <= high_residual < F("0.06575045")
    print(f"Inherited midpoint edge residual: {float(low_residual):.10f} to "
          f"{float(high_residual):.10f} (rounded display)")
