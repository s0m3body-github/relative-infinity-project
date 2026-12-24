"""Independent two-electron exterior-complex-scaling partial waves for Williams."""

from math import isfinite, pi, sqrt
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile
from quantum.electron_current.collision_light.angular import cg
from quantum.electron_current.radiation.impact import HARTREE_EV
from .science import dataset, evidence, verdict, work

EV = 54.4
RY = EV * 2 / HARTREE_EV
SOURCE = "0d7291d7d404dff1bbedb5f929b4728e116cad18"
# Real and complex extents and counts; angular levels cover both electron orderings.
GRIDS = {
    "base": (40, 39, 16, 17, 2),
    "radial": (48, 57, 20, 26, 2),
    "angular": (40, 39, 16, 17, 3),
    "joint": (48, 57, 20, 26, 3),
}


def parameters(j, grid, beam=EV):
    radius, real, tail, rotated, levels = GRIDS[grid]
    return f"""4 0.63
L 0 0 4
L 0.1 2.0 20
L 3 {radius} {real}
-1
-1
L 0 {tail} {rotated}
-1
1 -1
*
*
1 2 -1
* *
-1
{j} * 0 {levels} -1 1
1 -1
E {2 * beam / HARTREE_EV - 1:.12g} -1
-1
0
"""


def bray_t(m_zero, j, l, ell):
    # Match the coefficient of Y_ell,0 in Hex -T/(2 pi) and the project detector.
    return m_zero / (
        4 * pi * pi * sqrt(pi * (2 * j + 1)) * 1j ** (j - ell) * cg(l, 0, ell, 0, j)
    )


def read_tmat(content, j, beam=EV):
    rows = {}
    for line in content.splitlines():
        if not line.startswith('INSERT OR REPLACE INTO "tmat" VALUES ('):
            continue
        values = line.partition("VALUES (")[2].removesuffix(");").split(",")
        ni, li, mi, nf, lf, mf, total, spin = map(int, values[:8])
        energy, ell, re, im = values[8:]
        if (ni, li, mi, total) != (1, 0, 0, j) or abs(float(energy) - 2 * beam / HARTREE_EV) > 6e-6:
            raise ValueError(
                "Hex energy, initial state or total angular momentum differs"
            )
        if mf != 0:
            continue
        key = (spin, nf, lf, int(ell))
        if key in rows or not all(isfinite(float(z)) for z in (re, im)):
            raise ValueError("Invalid or duplicate Hex amplitude")
        rows[key] = complex(float(re), float(im))
    expected = {
        (s, n, l, ell)
        for s in (0, 1)
        for n, l in ((1, 0), (2, 0), (2, 1))
        for ell in (range(abs(j - 1), j + 2, 2) if l else [j])
    }
    if set(rows) != expected:
        raise ValueError(
            f"Incomplete Hex spin/channel set at J={j}: {sorted(expected - rows.keys())}"
        )
    return rows


def run(j, grid, beam=EV):
    from quantum.electron_current.collision_light.response import benchmark
    from quantum.electron_current.collision_light.response.distorted_return import model

    src = dataset("hex-ecs") / "build/brain-compute/parallel"
    with tempfile.TemporaryDirectory(dir=work() / "scratch") as tmp:
        folder = Path(tmp)
        executable = folder / "hex-ecs"
        shutil.copyfile(src / "hex-ecs.bin", executable)
        executable.chmod(0o750)
        shutil.copyfile(src / "hex-common.bin", folder / "libhex-common.so")
        deck = parameters(j, grid, beam)
        (folder / "ecs.inp").write_text(deck)
        with (folder / "hex.log").open("w") as stream:
            result = subprocess.run(
                [executable, "--preconditioner", "KPA", "--tolerance", "1e-8"],
                cwd=folder,
                env={
                    **os.environ,
                    "LD_LIBRARY_PATH": os.pathsep.join(
                        (
                            str(folder),
                            "/usr/lib/x86_64-linux-gnu/blas",
                            "/usr/lib/x86_64-linux-gnu/lapack",
                        )
                    ),
                },
                stdout=stream,
                stderr=subprocess.STDOUT,
            )
        log = (folder / "hex.log").read_text(errors="replace")
        print(log[-2500:], flush=True)
        if result.returncode or log.count("Convergence reached, final residual") != 2:
            raise RuntimeError(f"Hex solver failed, return code {result.returncode}")
        raw_file = folder / f"tmat-L{j}-Pi0.sql"
        rows = read_tmat(raw_file.read_text(), j, beam)
        shutil.copyfile(raw_file, work() / "raw" / raw_file.name)
        shutil.copyfile(folder / "hex.log", work() / "raw" / "hex.log")
    out = []
    printed = benchmark.entries(model.DATA / "bray1992-table2.csv")
    for (spin, n, l, ell), z in sorted(rows.items()):
        t = bray_t(z, j, l, ell)
        label = f"{n}{'sp'[l]}"
        row = dict(
            spin=spin,
            target=label,
            ell=ell,
            hex_m0=[z.real, z.imag],
            bray_T=[t.real, t.imag],
        )
        if j <= 4 and beam == EV:
            ref = printed[j, spin, label, ell]
            for k in ("70", "80"):
                value, width = benchmark.published(ref, k)
                delta = t - value
                row[k] = dict(
                    reference=[value.real, value.imag],
                    half_last_place_radius=width,
                    difference=[delta.real, delta.imag],
                )
        out.append(row)
    evidence(
        "hex-incident",
        dict(source=SOURCE, J=j, grid=grid, input=deck, energy_eV=beam, rows=out),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(int(sys.argv[1]), sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else EV)
