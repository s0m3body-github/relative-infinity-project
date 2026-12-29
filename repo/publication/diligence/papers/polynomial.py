"""Exact integer-polynomial checks of the local inverse and characteristic."""

from flint import fmpz_mpoly_ctx


def verify():
    variables = "A B w u C H a b r t f g ell U V l"
    ctx = fmpz_mpoly_ctx.get(tuple(variables.split()))
    A, B, w, u, C, H, a, b, r, t, f, g, ell, U, V, l = ctx.gens()
    D = A * A + B * B
    Ax = -(1 + w + D) * B
    Bx = (w - 1 + D) * A
    Dx = 2 * (A * Ax + B * Bx)
    Axx = -(1 + w + D) * Bx - Dx * B
    Bxx = (w - 1 + D) * Ax + Dx * A

    def amplitude(x, y):
        return (
            -2 * A * B * x - (1 + w + D + 2 * B * B) * y,
            (w - 1 + D + 2 * A * A) * x + 2 * A * B * y,
        )

    def phase(x, y):
        return (
            -2 * A * B * x + (-1 - w - D + 2 * A * A) * y,
            (w - 1 + D - 2 * B * B) * x + 2 * A * B * y,
        )

    identities = {}

    def eq(name, *terms):
        identities[name] = all(not term for term in terms)

    # Translation and pure-phase generators.
    p, q = amplitude(Ax, Bx)
    eq("translation", Axx - p, Bxx - q)
    p, q = phase(A, B)
    eq("phase", Ax - p, Bx - q)
    p, q = phase(r, t)
    rx = p + u * b + f
    tx = q - u * a + ell * A + g
    eq(
        "flux",
        Ax * t
        + A * tx
        - Bx * r
        - B * rx
        + u * (A * a + B * b)
        - ell * A * A
        - A * g
        + B * f,
    )

    # W = (U,V) = derivative of the stationary profile with respect to w.
    Ux, Vx = amplitude(U, V)
    Ux -= B
    Vx += A
    ax, bx = amplitude(a, b)
    ax -= l * B + B * C
    bx += l * A - A * C
    determinant = Ux * b + U * bx - Vx * a - V * ax
    eq(
        "static_projection",
        determinant + A * a + B * b - l * (A * U + B * V) + C * (A * U - B * V),
    )

    # Twice the characteristic solution removes all denominators.
    # C'= -u H, H'=C. No relation between C and H is needed.
    X = A * C + 2 * H * Ax
    Y = B * C + 2 * H * Bx
    R = -2 * w * A * C + u * B * H
    T = -2 * w * B * C - u * A * H
    Xx = 3 * Ax * C - u * A * H + 2 * H * Axx
    Yx = 3 * Bx * C - u * B * H + 2 * H * Bxx
    Rx = -2 * w * (Ax * C - u * A * H) + u * (Bx * H + B * C)
    Tx = -2 * w * (Bx * C - u * B * H) - u * (Ax * H + A * C)
    p, q = amplitude(X, Y)
    h, j = phase(R, T)
    eq(
        "characteristic",
        Xx - p - T + 2 * B * C,
        Yx - q + R + 2 * A * C,
        Rx - h - u * Y,
        Tx - j + u * X,
    )
    eq("charge_primitive", A * X + B * Y - Dx * H - D * C)
    return dict(
        identities=identities,
        mutants={
            "opposite_mass_sign_detected": bool(Yx - q + R - 2 * A * C),
            "reversed_frequency_detected": bool(Rx - h + u * Y),
            "missing_charge_tangent_detected": bool(
                determinant + A * a + B * b + C * (A * U - B * V)
            ),
            "missing_flux_sign_detected": bool(
                Ax * t
                + A * tx
                - Bx * r
                - B * rx
                - u * (A * a + B * b)
                - ell * A * A
                - A * g
                + B * f
            ),
        },
    )
