"""Preserve detector inputs so the final angle calculation can be replayed independently."""
from base64 import b64encode, b64decode
from hashlib import sha256
import json
from math import atan2, cos, sin
from struct import Struct
from zlib import compress, decompress

import numpy as np
from simulator.present.field import reference
from .launch_study import CASES, D
from .push import layers, step
from .radar import fit, reports, Return
from .shape_study import WINDOWS
from .shape import witnessed, transfer

PACKET = Struct("<bdd?dd")


def difference(x, y):
    if x is None or y is None:
        return 0 if x == y else 1
    if isinstance(y, dict):
        return max(difference(x[k], v) for k, v in y.items())
    if isinstance(y, list):
        return max(difference(a, b) for a, b in zip(x, y, strict=True))
    return abs(x-y)


def checksum(records):
    return sha256(json.dumps(records).encode()).hexdigest()


def capture(key):
    c = CASES[key]
    original, shape = [json.loads((D/(s+".json")).read_text())["results"][key]
                       for s in ("launch", "shape")]
    x, previous, now = layers(c)
    level = reference(0., c.u, c.a)["threshold"]
    data, corrected = [], [[], [], []]
    for tick in range(1, 168*c.n+1):
        previous, now = now, step(c, previous, now)
        if tick < 88*c.n or 120*c.n < tick < 136*c.n:
            continue
        for p in reports(previous[0], now[0], level, tick, c.n):
            j = len(x)//2+p.station*(192*c.n-round((p.received-p.sent)*c.n/2))
            value = now[0][j]
            data.append((p, value))
        for i, r in enumerate((level/2, level*.75, level)):
            corrected[i].extend(witnessed(previous[0], now[0], r, tick, c.n))
    data.sort(key=lambda t: t[0].received)
    raw = b"".join(PACKET.pack(*p[:4], v.real, v.imag) for p, v in data)
    packets = [p for p, _ in data]
    errors = [abs(len(packets)-original["packets"])]
    for name, (start, end) in zip(("early", "late"), WINDOWS):
        errors.append(difference(fit(packets, start, end), original[name]))
        panels = [fit(series, start, end) for series in corrected]
        errors.append(difference(panels, shape[name]["panels"]))
        errors.append(difference(transfer(panels, level), shape[name]["fit"]))
    return dict(raw=b64encode(compress(raw)).decode(), digest=sha256(raw).hexdigest(),
                values=checksum(packets), count=len(data), error=max(errors),
                old=original["packet_hash"], revised=shape["replay"],
                flags=[] if max(errors) < 1e-10 else ["reading"])


def repeat(row, rotation):
    raw = decompress(b64decode(row["raw"]))
    if sha256(raw).hexdigest() != row["digest"]:
        raise ArithmeticError("changed input")
    native, changed, delta = [], [], 0.
    c, s = cos(rotation), sin(rotation)
    for station, sent, received, inside, x, y in PACKET.iter_unpack(raw):
        record = Return(station, sent, received, inside, atan2(y, x))
        native.append(record)
        changed.append(record._replace(phase=atan2(c*y+s*x, c*x-s*y)))
        delta = max(delta, abs(record.phase-float(np.arctan2(y, x))))
    shifts = [difference(fit(native, a, b), fit(changed, a, b)) for a, b in WINDOWS]
    digest = checksum(native)
    kind = "old" if digest == row["old"] else "revised" if digest == row["revised"] else "other"
    return dict(kind=kind, native=digest, angle=delta, rotation=max(shifts), error=row["error"],
                samples=row["count"], input=row["digest"])
