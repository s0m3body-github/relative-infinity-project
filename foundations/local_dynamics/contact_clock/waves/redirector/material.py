"""One released torsion pair feeding two outgoing shear characteristics.

Time inside the material step is measured in inverse empty mechanical frequency.
The input angle, initial elastic energy and clock scale are normalized separately.
"""

from fractions import Fraction as Q

from gravity.static_fields.finite_gravity import rational

OMEGA_T = Q(22, 7)
GAMMA_T = Q(1, 50)
GAMMA_OVER_OMEGA = GAMMA_T / OMEGA_T


def collision():
    """Equal timelike particles reflect relative momentum in the 45-degree face."""
    before = ((Q(5, 4), Q(3, 4), Q(0)), (Q(5, 4), Q(-3, 4), Q(0)))
    # Specular reflection with unit normal (1,-1)/sqrt(2) interchanges px and py.
    after = tuple((e, py, px) for e, px, py in before)
    return before, after


def shape_change(stresses, initial_rate=0):
    """Integrate D''=Pi for a compact free cell over constant-stress intervals."""
    change = Q(0)
    rate = rational(initial_rate)
    for duration, stress in stresses:
        t, pi = map(rational, (duration, stress))
        if t <= 0:
            raise ValueError("A stress interval must have positive duration")
        change += rate * t + pi * t * t / 2
        rate += pi * t
    return change, rate


def step(s, u, delta, gamma):
    """One local implicit midpoint contact; u is the conjugate rotor speed / omega."""
    s, u, delta, gamma = map(rational, (s, u, delta, gamma))
    if delta <= 0 or gamma < 0:
        raise ValueError("Use a positive step and nonnegative radiation coupling")
    half = delta / 2
    s_mid = (s + half * u) / (1 + half * gamma + half * half)
    new_u = u - delta * s_mid
    new_s = 2 * s_mid - s
    return new_s, new_u, 2 * delta * gamma * s_mid * s_mid


def surface_exchange(left_in, right_in, source):
    """Match the field and the action's normal-derivative jump at a sheet.

    source is B*Pi. Energies are in characteristic units 1/(2B) and normal
    momentum rates in 1/(2Bc), per area. Each input denotes a signed strain rate.
    """
    a, b, w = map(rational, (left_in, right_in, source))
    right = a + w
    left = b + w
    sheet = a + left
    return {
        "right_out": right,
        "left_out": left,
        "sheet_rate": sheet,
        "field_energy_gain": right**2 + left**2 - a * a - b * b,
        "source_work": 2 * w * sheet,
        "source_normal_impulse_rate": a * a - b * b - right**2 + left**2,
    }


def _port(reflection):
    r = rational(reflection)
    if not -1 < r <= 1:
        raise ValueError("The returning port needs finite steady response")
    return r


def two_gates(early, late, reflection=1):
    r = _port(reflection)
    return r * early, r * late + (1 - r * r) * early


def half_cycle(amplitude_ratio, reflection=1):
    a = rational(amplitude_ratio)
    if not 0 <= a <= 1:
        raise ValueError("A released underdamped source loses amplitude")
    return two_gates((1 + a) / 2, (1 - a * a) / 2, reflection)


def encode_decay(ratio):
    a = rational(ratio)
    if not 0 <= a <= 1:
        raise ValueError("A passive half-cycle amplitude ratio is in [0,1]")
    index = min(31, (32 * a) // 1)
    return index, Q(2 * index + 1, 64)


def release(cells, reflection=1):
    """Source and optical integrations on independent variables for one causal record."""
    if type(cells) is not int or cells < 1:
        raise ValueError("Use a positive number of equal cells per arm time")
    r = _port(reflection)
    g = GAMMA_OVER_OMEGA
    delta = OMEGA_T / cells
    s, u = Q(1), Q(0)
    height = area = emitted = left_energy = right_energy = normal_impulse = (
        transmitted
    ) = Q(0)
    source_gates = []
    light_gates = []
    # One physical circuit of duration T divided into cells; m_actual=k*m here.
    loop = [Q(0)] * cells
    for j in range(2 * cells):
        new_s, new_u, loss = step(s, u, delta, g)
        incident = (s + new_s) / 2
        surface = surface_exchange(0, 0, incident)
        incoming = loop[j % cells]
        outgoing = r * incident + (1 - r * r) * incoming
        loop[j % cells] = incident - r * incoming
        next_height = height + delta * outgoing
        area += delta * (height + next_height) / 4
        emitted += loss
        left_energy += g * delta * surface["left_out"] ** 2
        right_energy += g * delta * surface["right_out"] ** 2
        normal_impulse += g * delta * surface["source_normal_impulse_rate"]
        transmitted += g * delta * outgoing**2
        height = next_height
        s, u = new_s, new_u
        if (j + 1) % cells == 0:
            # TT angle x=s+lambda*h from the material coordinate and canonical speed.
            x = s - g * u
            source_gates.append((1 - x) / 2)
            light_gates.append(area)
    stored = g * delta * (1 - r * r) * sum(m * m for m in loop)
    if transmitted + stored != right_energy:
        raise ArithmeticError("The marked port lost energy")
    return {
        "phase_from_source": two_gates(*source_gates, r),
        "phase_from_light": tuple(light_gates),
        "emitted_fraction": emitted,
        "remaining_fraction": s * s + u * u,
        "opposite_flux_sum": right_energy + left_energy,
        "net_normal_impulse": normal_impulse,
        "transmitted_side": transmitted,
        "stored_in_port": stored,
        "angular_impulses": (u, -u),
    }


def refinement_bound(cells, reflection=1):
    """Absolute per-gate error against continuous propagation, for any finer grid."""
    if type(cells) is not int or cells < 1:
        raise ValueError("Use a positive number of equal cells per arm time")
    r = _port(reflection)
    strength = 1 + GAMMA_OVER_OMEGA
    first = strength**4 * OMEGA_T**3 / (24 * cells * cells)
    return abs(r) * first, (2 * abs(r) + 1 - r * r) * first
