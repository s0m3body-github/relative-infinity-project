"""One common shell-strength calibration after propagation in a specified collision field."""

from dataclasses import dataclass
from pathlib import Path
from ... import generate, readout
from .. import mixture
from ..pair_contact import fit
from ..separated_pair import material as shell
from ..spectral_target import reduce
from . import distortion

WORK = Path("build/hydrogen-distorted-return")
DATA = Path(__file__).parent / "data"
ION = (57.0, 77.0, 107.0, 147.0, 197.0)
PRIOR_G = readout.archive(shell.DATA / "fit-d1-r8-a6.json")["primary"]["strength"]
SCALE = readout.archive(fit.DATA / "fit.json")["scale"]


@dataclass(frozen=True)
class Field:
    name: str
    potential: str = "channel"
    mesh: tuple = (44.0, 2.0, 10)
    phased: bool = True
    orders: tuple = (8, 6)

    def source(self, n, e):
        return WORK / "collision" if e in (*ION, 55.4, 58.6) else shell.source(n, e)

    def sectors(self, n, direct, data):
        def factory(states, energy, d, orders):
            return distortion.Kernel(
                states, energy, d, orders, self.potential, self.mesh, self.phased
            )

        return shell.eigensystems(
            data,
            direct,
            1,
            self.orders,
            n,
            cache_dir=WORK / self.name,
            kernel_factory=factory,
        )

    def prepare(self, n, e, angles):
        cfg, direct, data = reduce.load(n, 40, float(e), self.source(n, e))
        ss = self.sectors(n, direct, data)
        blocks, _ = shell.outgoing(ss, direct, 0.0, SCALE)
        low = reduce.low_columns(data, direct, cfg, blocks)
        return (
            shell.Detector(data, direct, low, ss, angles, SCALE),
            ss,
            direct,
            low,
            data,
            cfg,
        )

    def train(self):
        rows = list(mixture.measurements())
        det, *_ = self.prepare(34, 100, [r["angle_deg"] for r in rows])
        return dict(
            field=self.name,
            scale=SCALE,
            training=rows,
            coarse=fit.fit(det, rows, 512),
            primary=fit.fit(det, rows, 2048),
        )


FIELDS = {
    v.name: v
    for v in [
        Field("channel"),
        Field("standing", phased=False),
        Field("ground", potential="ground"),
        Field("fine", mesh=(60.0, 1.0, 12), orders=(12, 10)),
        Field("free", potential="free"),
    ]
}


def load_fit(f):
    return readout.archive(DATA / f"fit-{f.name}.json")
