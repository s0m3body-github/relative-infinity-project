"""Three detector products with a single-site filter. No sky coordinates enter the reduction."""

from pathlib import Path
import numpy as np
from scipy import signal
from foundations.local_dynamics.contact_clock.waves import reduce as raw


def build(folder):
    strain = raw.load_strain(folder, False)
    f = np.arange(int(230 / raw.DF) + 1) * raw.DF
    selected = f >= 90
    taper = signal.windows.tukey(raw.DURATION * raw.FS, alpha=2 / raw.DURATION)

    def spectrum(y, gps):
        return np.fft.rfft(raw.window(y, gps, raw.DURATION) * taper)[: len(f)] / raw.FS

    def noise(y):
        freq, p = signal.welch(
            raw.window(y, raw.START + 64, 512),
            raw.FS,
            nperseg=4 * raw.FS,
            noverlap=2 * raw.FS,
            average="median",
        )
        return np.interp(f, freq, p)

    psd = np.stack([noise(y) for y in strain])
    mass, t, phi = raw.fit_donor(spectrum(strain[1], raw.EVENT), f, psd[1], 0.0)
    print("Livingston local filter", mass, t, phi)
    template = raw.orbital_template(mass)
    common = (
        np.conj(template[selected])
        * np.exp(2j * np.pi * f[selected] * t - 1j * phi)
        / psd[:, selected].sum(axis=0)
    )
    epochs = [
        raw.EVENT,
        *range(raw.START + 576, 1187008704 - raw.DURATION + 1, raw.DURATION),
    ]
    return np.array(
        [[spectrum(y, g)[selected] * common for y in strain] for g in epochs],
        dtype="<c16",
    )


if __name__ == "__main__":
    np.save(
        Path(__file__).parent / "sky.npy",
        build(Path("build/contact-wave")),
        allow_pickle=False,
    )
