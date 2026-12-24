"""Numerical cross-checks of the charged lattice and detector."""

from unittest import TestCase


class SpatialCurrentTests(TestCase):
    def test_column_integral_and_plaquette_mode_from_the_space_operators(self):
        from math import exp, pi

        import numpy as np

        from . import hydrogen, maxwell

        for spacing in (".15", ".75", "1.5", "3"):
            y = float(spacing)

            def tail(x):
                return (2 + x) * exp(-x) / 4

            amplitude = (
                1
                - 2 * tail(y / 2)
                + 2
                * sum(
                    (-1) ** j * (tail((j - 0.5) * y) - tail((j + 0.5) * y))
                    for j in range(1, 320)
                )
            )
            enclosure = hydrogen.column_staggered(spacing)
            self.assertLess(abs(float(enclosure.low) - amplitude), 3e-15)
            self.assertLess(enclosure.high - enclosure.low, 1e-25)
        q = 2 * pi * 9 / 64
        wave = np.exp(1j * q * np.arange(64))
        centre = lambda a: (np.roll(a, -1) - np.roll(a, 1)) / 2
        laplace = np.roll(wave, -1) - 2 * wave + np.roll(wave, 1)
        for inflow in (0, 0.8, 1.25):
            w = maxwell.network(q, inflow)
            equation = (
                -w * w * wave
                + 2j * w * inflow * centre(wave)
                + inflow**2 * centre(centre(wave))
                - laplace
            )
            self.assertLess(max(abs(equation)), 5e-14)

    def test_inclusive_strength_survives_an_elastic_zero(self):
        from .ladder import sidebands

        for contrast, elastic in ((0, 0), ("4/5", 0.64)):
            bands = sidebands(4, contrast)
            self.assertAlmostEqual(bands[0]["strength"], elastic)
            self.assertAlmostEqual(sum(b["strength"] for b in bands), 1)
            self.assertAlmostEqual(
                sum(b["energy_in_hopping"] * b["strength"] for b in bands),
                bands[0]["expected_energy_weighted_sum"],
            )
            self.assertGreater(bands[1]["energy_in_hopping"], 0)

    def test_elastic_density_is_normalized_and_uses_the_same_atom(self):
        from .atom_grid import atom_run

        _, columns = atom_run(1, 8, False)
        self.assertAlmostEqual(
            sum(v for obs, _, v in columns if obs == "charge_elastic_y"), 1
        )

    def test_bond_current_is_the_phase_derivative_and_satisfies_site_continuity(self):
        from .ladder import audit

        for contrast in ("0", "4/5"):
            result = audit(4, contrast)
            for name in (
                "gauge_error",
                "continuity_error",
                "transverse_error",
                "eigen_error",
                "phase_derivative_error",
            ):
                self.assertLess(result[name], 1e-8, name)

    def test_real_space_coulomb_solve_has_the_transverse_current_profile(self):
        from .atom_grid import atom_run

        r, _ = atom_run(0.5, 12, False)
        self.assertLess(abs(r["transverse_ka1"] - 81 / 169), 0.09)
        self.assertLess(abs(r["sum_current_minus_gap_dipole"]), 1e-10)
        self.assertGreater(r["p_energy"] - r["s_energy"], 0.32)
        self.assertLess(r["p_energy"] - r["s_energy"], 0.40)
        shifted, _ = atom_run(0.5, 12, True)
        self.assertLess(abs(shifted["staggered_amplitude"]), 1e-11)

    def test_derived_spatial_profiles_change_what_the_far_station_collects(self):
        from .flight import late_count

        smooth = late_count(16, 0, 0)
        mixed = late_count(16, 0.8, 0.8)
        self.assertLess(smooth["outermost_emitting_site"], 1)
        self.assertGreater(
            mixed["detection_probability"], smooth["detection_probability"]
        )
        self.assertLess(abs(mixed["norm_balance"] - 1), 5e-5)
