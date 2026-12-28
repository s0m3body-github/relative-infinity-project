"""Cross-worker trace of an actual mismatch, with a variable input-precision control."""
from hashlib import sha256
import json
from math import sqrt
import numpy as np
from simulator.present.field import reference
from .push import Trial, layers, step
from .radar import reports


def fingerprint(bits):
    c = Trial(8)
    x, previous, now = layers(c)
    level = reference(0., c.u, c.a)["threshold"]
    phases = {}
    witness = {}

    def record(label, q, position=0):
        phases[label] = sha256(q.tobytes()).hexdigest()[:20]
        i = len(x)//2+position
        if label in ("argument", "cosh", "pulse_cos", "pulse_power", "amplitude", "pulse_phase"):
            witness[label] = [float(t).hex() for t in q.real[i:i+48]]

    argument = 2*c.a*x
    pulse = (x+48)
    angle = np.clip(pulse/c.length, -.5, .5)*np.pi
    record("argument", argument)
    record("cosh", np.cosh(argument))
    record("amplitude", np.sqrt(2*c.a*c.a/(1+sqrt(1-4*c.a*c.a)*np.cosh(argument))))
    record("pulse_angle", angle)
    record("pulse_cos", np.cos(angle), -384)
    record("pulse_power", np.cos(angle)**4, -384)
    record("pulse_phase", np.exp(1j*(np.pi/4)*pulse), -384)
    record("clock", now[0])
    record("incident", now[1])
    record("past_clock", previous[0])
    record("past_incident", previous[1])
    # Exact dyadic site inputs bypass every transcendental in preparation.
    sample = ((np.arange(x.size) % 17-8)/32).astype(complex)
    record("binary_step", step(c, (sample, sample), (sample, sample))[0])
    packets = []
    for tick in range(1, 168*c.n+1):
        previous, now = now, step(c, previous, now)
        if tick in (1, 8, 384, 704):
            record(f"clock_{tick}", now[0])
        if 88*c.n <= tick <= 120*c.n or 136*c.n <= tick:
            packets.extend(reports(previous[0], now[0], level, tick, c.n))
    packets.sort(key=lambda t: t.received)
    phases["packets"] = sha256(json.dumps(packets).encode()).hexdigest()
    scale = 2**bits
    angles = np.array([t.phase for t in packets])
    rounded = np.rint(angles*scale)/scale
    return dict(stages=phases, values=witness, bits=bits,
                max_angle_error=float(np.max(abs(angles-rounded))), flags=[])


def summarize(rows, original):
    traces = [z for k, z in rows.items() if k.startswith("trace")]
    paths = {}
    for z in traces:
        paths[z["stages"]["packets"]] = z
    counts = {key:len({z["stages"][key] for z in traces}) for key in traces[0]["stages"]}
    witnesses = {}
    for label in traces[0]["values"]:
        for i, sequence in enumerate(zip(*(z["values"][label] for z in paths.values()))):
            if len(set(sequence)) > 1:
                witnesses[label] = [i, sequence]
                break
    return dict(variants=counts, first=witnesses, archived=sorted(paths) == sorted(original))
