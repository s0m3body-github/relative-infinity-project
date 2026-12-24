"""Linearized electron mass work at a baryon–scalar contact in synchronous gauge."""


def mass_density_contrast(rho, delta_n, charge, delta_x):
    """Absolute perturbed baryon energy density from particle number and local mass."""
    return rho * delta_n + charge * delta_x


def balance(
    *,
    a,
    hubble,
    mass2,
    coefficient,
    field,
    velocity,
    density,
    delta_n,
    theta,
    wave2,
    delta_x,
    delta_v,
    metric_rate,
):
    """Exact total continuity and Euler residuals for one longitudinal Fourier mode.

    Density units are 8 pi G / 3, hubble is conformal, and metric_rate is h'/2.
    coefficient is the bare electron density times d. It redshifts as a^-3.
    """
    a2 = a * a
    charge = coefficient * field
    acceleration = -2 * hubble * velocity - a2 * (mass2 * field + 3 * charge)
    delta_acceleration = (
        -2 * hubble * delta_v
        - metric_rate * velocity
        - (wave2 + a2 * (mass2 + 3 * coefficient)) * delta_x
        - 3 * a2 * charge * delta_n
    )
    rho_prime = -3 * hubble * density + charge * velocity
    charge_prime = -3 * hubble * charge + coefficient * velocity
    delta_n_prime = -theta - metric_rate
    force = charge * (wave2 * delta_x - velocity * theta)
    theta_prime = -hubble * theta + force / density
    delta_b = mass_density_contrast(density, delta_n, charge, delta_x)
    delta_b_prime = (
        rho_prime * delta_n
        + density * delta_n_prime
        + charge_prime * delta_x
        + charge * delta_v
    )
    kinetic = velocity * delta_v / (3 * a2)
    potential = mass2 * field * delta_x / 3
    delta_field, delta_pressure = kinetic + potential, kinetic - potential
    delta_field_prime = (
        (acceleration - 2 * hubble * velocity) * delta_v + velocity * delta_acceleration
    ) / (3 * a2)
    delta_field_prime += mass2 * (velocity * delta_x + field * delta_v) / 3
    scalar_momentum = wave2 * velocity * delta_x / (3 * a2)
    momentum = density * theta + scalar_momentum
    momentum_prime = rho_prime * theta + density * theta_prime
    momentum_prime += (
        wave2
        * ((acceleration - 2 * hubble * velocity) * delta_x + velocity * delta_v)
        / (3 * a2)
    )
    energy = (
        delta_b_prime
        + delta_field_prime
        + 3 * hubble * (delta_b + delta_field + delta_pressure)
        + momentum
        + (density + velocity * velocity / (3 * a2)) * metric_rate
    )
    euler = momentum_prime + 4 * hubble * momentum - wave2 * delta_pressure
    return {
        "energy_residual": energy,
        "momentum_residual": euler,
        "force": force,
        "density_work": charge * delta_x,
        "omitted_force_residual": euler - force,
    }
