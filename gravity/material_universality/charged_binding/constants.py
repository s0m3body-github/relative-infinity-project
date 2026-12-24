"""Constants in the units and editions used for the molecular analysis."""

from fractions import Fraction as F
from pathlib import Path

DATA = Path(__file__).parent / "data"
ELECTRON_U = F("0.000548579909065")
EV_PER_U = F("931494102.42")
PROTON_U = F("1.007276466598")
DEUTERON_U = F("2.013553212535")
MASS_RATIO = {
    "HD+": (PROTON_U / ELECTRON_U, DEUTERON_U / ELECTRON_U),
    "H2+": (PROTON_U / ELECTRON_U, PROTON_U / ELECTRON_U),
}
