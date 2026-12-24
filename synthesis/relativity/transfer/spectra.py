"""Rebuild the signed products in the frozen 90–230 Hz experiment, before summing."""

from pathlib import Path
import numpy as np
from scipy import signal
from foundations.local_dynamics.contact_clock.waves import network as net, reduce as raw


def build(folder):
    archive = net.archive()
    strain = raw.load_strain(folder, False)
    filt = archive["filter"]
    f = np.arange(int(230 / raw.DF) + 1) * raw.DF
    selected = f >= 90
    taper = signal.windows.tukey(raw.DURATION * raw.FS, alpha=2 / raw.DURATION)

    def noise(y):
        freq, p = signal.welch(
            raw.window(y, raw.START + 64, 512),
            raw.FS,
            nperseg=4 * raw.FS,
            noverlap=2 * raw.FS,
            average="median",
        )
        return np.interp(f, freq, p)

    stations = [archive["stations"][s] for s in net.SITES]
    sky = net.sky_basis(*(archive[k] for k in ("ra", "dec", "gmst")))
    a, b = net.donor_weights([net.antenna(s, sky)[:2] for s in stations])
    psd = [noise(y) for y in strain]
    common = psd[0] + a * a * psd[1] + b * b * psd[2]
    base = np.conj(raw.orbital_template(filt["chirp_mass_solar"])) * np.exp(
        2j * np.pi * f * filt["tc_offset_s"] - 1j * filt["phase_rad"]
    )
    taps = [
        base[selected]
        / common[selected]
        * np.exp(2j * np.pi * f[selected] * s["delay_s"])
        for s in stations
    ]
    results = []
    for record in [archive["event"], *archive["controls"]]:
        z = (
            np.array(
                [
                    (
                        np.fft.rfft(raw.window(y, record["gps"], raw.DURATION) * taper)[
                            : len(f)
                        ]
                        / raw.FS
                    )[selected]
                    * tap
                    for y, tap in zip(strain, taps)
                ]
            )
            / filt["common_scale"]
        )
        bands = raw.split_scores(z, f[selected])
        expected = np.array(record["bands"])
        np.testing.assert_allclose(
            bands, expected[..., 0] + 1j * expected[..., 1], atol=2e-10, rtol=0.0
        )
        results.append(z)
    return np.array(results, dtype="<c16")


if __name__ == "__main__":
    out = Path(__file__).parent / "gw170817.npy"
    np.save(out, build(Path("build/contact-wave")), allow_pickle=False)
