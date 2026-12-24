"""Five real coordinates of a resonantly driven spin-1 density matrix per sector."""

import numpy as np
from scipy.linalg import expm

# Basis |0>, i(|+>+|->)/sqrt(2), (|+>-|->)/sqrt(2).
DRIVE = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
ZEEMAN = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]])
BASIS = [np.diag([1.0, -1.0, 0.0]) / np.sqrt(2), np.diag([1.0, 1.0, -2.0]) / np.sqrt(6)]
for i, j in [(0, 1), (0, 2), (1, 2)]:
    b = np.zeros((3, 3))
    b[i, j] = b[j, i] = 1 / np.sqrt(2)
    BASIS.append(b)
BASIS = np.stack(BASIS)
INITIAL = BASIS[:, 0, 0]


def comm(a, b):
    return a @ b - b @ a


def generator(drive, axial, decay):
    angular = 2 * np.pi * (drive * DRIVE + axial * ZEEMAN)
    transformed = comm(angular, BASIS) + np.pi * decay * comm(
        ZEEMAN, comm(ZEEMAN, BASIS)
    )
    return np.einsum("iab,jab->ij", BASIS, transformed)


def populations(params, times, waits):
    drive, field, offset, hyperfine, decay = params
    if offset != 0:
        raise ValueError("Five real coordinates require zero common detuning")
    rabi, ramsey = np.zeros(len(times)), np.zeros(len(waits))
    for n in (-1, 0, 1):
        axial = field + n * hyperfine
        g = generator(drive, axial, decay)
        rabi += np.array([INITIAL @ expm(t * g) @ INITIAL for t in times])
        tip = expm(0.044 * generator(drive, axial, 0.0))
        free = generator(0.0, axial, decay)
        ramsey += np.array(
            [INITIAL @ tip @ expm(t * free) @ tip @ INITIAL for t in waits]
        )
    return 2 / 3 - rabi / 3, 2 / 3 - ramsey / 3
