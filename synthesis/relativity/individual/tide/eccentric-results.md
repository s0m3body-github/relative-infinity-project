# B1913 and J1757 with a varying tidal direction

22 December 2026 · [Protocol and analytic bounds](eccentric.md) · [Calculation](eccentric.py) · [Signed results](eccentric.json)

All 108 forward trials, two tests and the reduction completed. The inertial control recovered each published calculation in the project archive to within 10⁻⁹ of the power fraction. The last two grids differed by less than 10⁻¹⁴ for the unrounded timing choices. The [full record](eccentric.json) retains the directional lag, rounding sensitivity, signed residuals, VLBI control and the three J1757 distance estimates.

| System and delay | Observed fs/s | GR at nominal inputs | Tidal half | Tidal quarter | Original range criterion for both tidal shares |
|---|---:|---:|---:|---:|---|
| B1913, crossing | −2398 ± 4 | −2402.63 | −2402.58 | −2402.59 | Pass |
| B1913, long | −2398 ± 4 | −2402.63 | −1260.47 | −1546.01 | Miss |
| J1757, crossing | −5282 ± 2 | −5294.67 | −5294.54 | −5294.57 | Pass |
| J1757, long | −5282 ± 2 | −5294.67 | −2869.83 | −3476.04 | Miss |

B1913's short prediction also lies in the alternate VLBI band. J1757's central NE2025 prediction misses with both short-delay shares and GR. The accepted J1757 comparison allows the original 0–20 kpc range and external accelerations. The guarantee uses that same interval criterion. The 264,906.76 s delay is excluded on both systems even after the orientation change. For instance, on J1757 the power cannot exceed 0.992389 with the delayed quarter, giving a most negative apparent derivative no lower than −5260.97 fs/s. The accepted interval ends at −5278 fs/s.

The directional rule has a measurable consequence in principle away from uniform motion. The existing observations permit the small short-delay differences and reject the long delay. The calculation conditions on a resolved axis and leading Kepler currents, leaving stellar dynamics and strong-field corrections to separate tests.
