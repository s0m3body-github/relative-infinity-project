"""Bit-parallel worlds. Bit zero is the first physical question."""
import numpy as np


def machine(u, g, donor, deliveries, kind, cut="live", flip="none"):
    if (kind not in ("frozen","cell","chain") or cut not in ("out","back","live")
            or flip not in ("original","logical","none") or not 0<=deliveries<64):
        raise ValueError("Unregistered treatment")
    # NumPy promotes shifts by a Python integer on scalar inputs to int64.
    u,g,donor = np.broadcast_arrays(*(np.asarray(x,dtype=np.int64) for x in (u,g,donor)))
    cells = [np.zeros_like(u) for _ in range(6)]
    actions = np.zeros_like(u)
    errors = np.zeros_like(u)
    in_flight = np.zeros_like(u)
    for j in range(6):
        active = j if kind=="chain" else 0
        if j==2 and flip!="none":
            cells[active if flip=="logical" else 0] ^= 1
        question = (u >> j) & 1
        # The answer is written before the carrier can arrive back.
        z = question ^ cells[active]
        actions |= z << j
        sent = ((donor >> j) & 1) if cut=="out" else question
        response = sent ^ ((g >> j) & 1)
        received = ((donor >> j) & 1) if cut=="back" else response
        in_flight |= received << j
        mismatch = (z ^ received) if deliveries & (1<<j) else np.zeros_like(z)
        errors |= mismatch << j
        if j != 5:
            if kind=="chain":
                cells[j+1] ^= cells[j] ^ mismatch
            elif kind=="cell":
                cells[0] ^= mismatch
    return dict(action=actions, errors=errors, port=in_flight, storage=cells)
