"""The same train circuit under total order, all extensions and local inputs."""
from math import isclose

from simulator.causal import Gate, audit, distinguish, local, partition, serial
from .train import Event, boost, panel


def copy_packet(value):
    return value


def latch(phases, ray):
    # The coasting solution advances the local oscillators by the optical leg.
    # This gate acts only at coincidence. The pulse has no timing payload.
    if ray != "light":
        raise ValueError("missing flash")
    return {key: phase+leg for key, (phase, leg) in phases.items()}


def experiment(train):
    """Prepare local initial data before allowing any execution order."""
    points = {}
    gates = {}

    def add(name, event, inputs, act):
        points[name] = event
        gates[name] = Gate(inputs, act)

    add("flash", Event(0, 0), (), lambda: "light")
    for s, wall in [(-1, "r:"), (1, "f:")]:
        x = s*train.length/2
        # Coasting intercepts are initial data on the P cut through the flash.
        # The free flight from T=0 to the impact takes |X| in the final chart.
        initial = {k: (v, abs(x)) for k, v in train.phases(s).items()}
        add(wall+"ready", Event(-train.speed*x, x), (), lambda p=initial: p)
        add(wall+"hit", train.point(s, "hit"), (wall+"ready", "flash"), latch)
        add(wall+"echo", train.point(s, "echo"), (wall+"hit",), lambda _: "reflection")
        for a, b in [("hit", "write"), ("write", "send"), ("send", "receive")]:
            add(wall+b, train.point(s, b), (wall+a,), copy_packet)
    last = max(points["r:receive"].time, points["f:receive"].time)
    add("display", Event(last, 0), ("r:receive", "f:receive"), panel)
    return gates, points


def laws(points, frame):
    # Equal-time ties keep the declared local port order.
    return sorted(points, key=lambda k: boost(points[k], frame).time)


def cones(points):
    """Further restrict the serializations by the geometric light cone."""
    return {k: {p for p, a in points.items()
                if b.time > a.time and (b.time-a.time >= abs(b.x-a.x)
                or isclose(b.time-a.time, abs(b.x-a.x), rel_tol=1e-14))}
            for k, b in points.items()}


def probe(allow_return):
    # A hypothetical global latch has left a record outside the instrument.
    # The reference can be attached, then a later interaction can bring it back.
    read = {(bit, step): bit if step == 2 else None
            for bit in (0, 1) for step in (range(3) if allow_return else range(2))}
    actions = {"wait": {s: s for s in read},
               "attach": {(b, j): (b, max(j, 1)) for b, j in read}}
    if allow_return:
        actions["return"] = {(b, j): (b, 2 if j else 0) for b, j in read}
    classes = partition(read, actions)
    a, b = (0, 0), (1, 0)
    return dict(classes=len(set(classes.values())), equivalent=classes[a] == classes[b],
                witness=distinguish((a, b), read, actions))


def contrast(train):
    gates, points = experiment(train)
    markers = ("r:hit", "f:hit")
    report = audit(gates, cones(points), markers)
    unrestricted = audit(gates)
    reference = report.pop("wires")
    flags = []
    if not (unrestricted["wires"] == reference == local(gates) and
            reference["display"] == train.compare()):
        flags.append("local")
    first = []
    for frame in (-.9, train.speed, 0., .9):
        schedule = laws(points, frame)
        if serial(gates, schedule) != reference:
            flags.append("fixed")
        first.append(min(markers, key=schedule.index))
    sealed, returned = probe(False), probe(True)
    if set(report["marked"]) != set(markers) or set(first) != set(markers):
        flags.append("positive control")
    if not sealed["equivalent"] or returned["equivalent"]:
        flags.append("reference")
    return dict(**report, input_extensions=unrestricted["extensions"],
                input_cuts=unrestricted["cuts"], input_diamonds=unrestricted["diamonds"],
                fixed=first, equivalent_without_return=sealed["equivalent"],
                equivalent_with_return=returned["equivalent"], witness=returned["witness"],
                payload=reference["display"], flags=flags)
