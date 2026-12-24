"""Figure 3 pulse tables. Angles and phases are expressed in units of pi."""

from math import atan, pi, sqrt

PI_TIME = 0.360  # microseconds, waveform generator
X = 2 * atan(1 / sqrt(2)) / pi
# Entries: lower level, angle/pi, carrier phase/pi. Read Fig. 3 left to right.
COMMON = [
    (1, 0.5, -5 / 6),
    (0, 1, 0),
    (1, 1, 0),
    (0, 1, 0.5),
    (1, 1, 0),
    (0, 1, 0),
    (0, X, -1 / 6),
    (0, 1, 0),
    (1, 1, 0),
    (0, 1, -0.5),
    (1, 1, 0),
    (0, 1, 0),
]
A = COMMON + [
    (0, 0.5, -1 / 3),
    (1, 1, -0.5),
    (0, 1, -1 / 6),
    (1, 1, 0.5),
    (0, 1, 0),
    (1, 1, 1 / 6),
]
B = COMMON + [
    (0, 0.5, -1 / 3),
    (0, 1, 0.5),
    (1, 1, -1 / 6),
    (0, 1, -0.5),
    (1, 1, 0),
    (0, 1, 1 / 6),
]
PLAIN = [
    (1, 0.5, -5 / 6),
    (1, 1, -0.5),
    (0, X, -1 / 6),
    (1, 1, 0.5),
    (0, 0.5, -1 / 3),
    (0, 1, 0),
    (0, 1, -0.5),
    (1, 1, 0),
    (1, 1, -5 / 6),
]
PREP = {
    "0": [],
    "1": [(0, 1, 0)],
    "2": [(0, 1, 0), (1, 1, 0)],
    "01": [(0, 0.5, 0)],
    "12": [(0, 1, 0), (1, 0.5, 0)],
}
