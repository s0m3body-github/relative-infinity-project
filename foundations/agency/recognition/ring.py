"""Two identical shutters per site. Global inspection is confined to the bench."""
import numpy as np

KINDS = ("live", "copy", "ignore", "freeze", "redraw", "uniform", "zero", "known")
SIZES = (4, 6, 8, 12)
WIDTHS = (1, 2, 4)
LANES = 4096


def mate(packet):
    """One message per nearest-neighbour directed socket, left then right."""
    return np.stack((np.roll(packet[:, :, 1], 1, axis=1),
                     np.roll(packet[:, :, 0], -1, axis=1)), axis=2)


def update(prior, proposal, probe, substitute, kind):
    """No indices, membership, remote offers, diagnostics or reward reach a latch."""
    busy = prior.any(axis=2, keepdims=True)
    enabled = proposal if kind in ("redraw", "freeze") else np.where(busy, prior, proposal)
    emitted = np.where(enabled, probe, 0)
    incoming = mate(emitted)
    # A listening socket echoes what arrived. An idle one emits a replacement.
    # The substitute is prepared at the reflecting end of each directed port.
    if kind == "copy":
        substitute = incoming
    answer = mate(np.where(enabled, incoming, substitute))
    if kind == "ignore":
        return enabled
    return enabled & (answer == probe)


def scalar(prior, proposal, probe, substitute, kind):
    """Independent one-world routing, directly by neighbour coordinates."""
    n = len(prior)
    offer = [choice if kind in ("redraw", "freeze") or not any(g) else g
             for g, choice in zip(prior, proposal)]
    new = []
    for i in range(n):
        local = []
        for j in (0, 1):
            k = (i+2*j-1) % n
            reply = probe[i][j] if offer[k][1-j] or kind == "copy" else substitute[k][1-j]
            local.append(offer[i][j] and (kind == "ignore" or reply == probe[i][j]))
        new.append(local)
    return new


def pulse(claims):
    """Probe the working contacts on separate copies, one initial pulse per site.

    Parallel bit lanes represent interventions. Actual payloads are single bits.
    A sending socket and the receiving socket must each be open locally.
    """
    count, n, _ = claims.shape
    memory = np.broadcast_to(np.arange(n, dtype=np.int64), (count, n))
    memory = 1 << memory
    for _ in range(n-1):
        packet = np.where(claims, memory[:, :, None], 0)
        incoming = np.where(claims, mate(packet), 0)
        memory |= incoming[:, :, 0] | incoming[:, :, 1]
    return memory


def links(claims):
    return claims[:, :, 1] & np.roll(claims[:, :, 0], -1, axis=1)


def connected(edges):
    """Offline comparator. Walk each possible path without simulating the payload."""
    count, n = edges.shape
    reach = np.broadcast_to(1 << np.arange(n), (count, n)).copy()
    joined = np.ones_like(edges)
    for k in range(1, n):
        joined &= np.roll(edges, 1-k, axis=1)
        reach |= np.where(joined, 1 << ((np.arange(n)+k) % n), 0)
        reach |= np.where(np.roll(joined, k, axis=1), 1 << ((np.arange(n)-k) % n), 0)
    return reach


def initial(n):
    # All offer patterns. Force all unmatched responses wrong, then all equal.
    offers = ((np.arange(4**n)[:, None] >> np.arange(2*n)) & 1).astype(bool).reshape(-1, n, 2)
    blank = np.zeros_like(offers)
    held = update(blank, offers, blank, ~blank, "live")
    copied = update(blank, offers, blank, blank, "live")
    edges = links(offers)
    patterns = int(np.unique(held.reshape(len(held), -1), axis=0).shape[0])
    flags = []
    if (not np.array_equal(held, offers & mate(offers)) or not np.array_equal(copied, offers)
            or not np.array_equal(pulse(held), connected(edges))
            or not np.array_equal(pulse(held), pulse(copied))
            or int(edges.sum()) != n*4**(n-1) or patterns != 2**n):
        flags.append("enumeration")
    # Two positive-probability steps used in the convergence proof.
    clear = update(offers, blank, blank, ~blank, "live")
    fill = update(clear, ~blank, blank, ~blank, "live")
    empty = ~fill.any(axis=2)
    if not np.array_equal(clear, held) or np.any(fill != mate(fill)) or np.any(
            empty & np.roll(empty, 1, axis=1)):
        flags.append("settling")
    return dict(n=n, trials=len(offers), mutual=int(edges.sum()), patterns=patterns, flags=flags)


def measure(g):
    e = links(g)
    reach = pulse(g)
    if not np.array_equal(reach, connected(e)):
        raise ValueError("payload")
    claimed = g.sum(axis=(1, 2))
    work = e.sum(axis=1)
    wrong = claimed-2*work
    alone = ~(e | np.roll(e, 1, axis=1))
    groups = np.maximum(1, g.shape[1]-work)
    sealed = (wrong == 0) & ~(alone & np.roll(alone, 1, axis=1)).any(axis=1)
    if not np.array_equal(groups, 1+(reach[:, 1:] != reach[:, :-1]).sum(axis=1)
                           - ((reach[:, 0] == reach[:, -1]) & (groups > 1))):
        raise ValueError("component count")
    return dict(links=int(work.sum()), isolated=int(alone.sum()), false_claims=int(wrong.sum()),
                all_correct=int((wrong == 0).sum()), settled=int(sealed.sum()),
                partial=int(((groups > 1) & (work > 0)).sum()),
                components=np.bincount(groups, minlength=g.shape[1]+1).tolist())


def batch(n, b, kind, lanes=LANES):
    # The same per-port tapes are used across all gate controls and both damage arms.
    rng = np.random.default_rng([27122026, n])
    size = (lanes, n, 2)
    blank = np.zeros(size, dtype=bool)
    gates = blank.copy()
    earlier = {}
    later = {}
    flags = []
    lost = used = 0
    for t in range(1, 33):
        draw = rng.integers(0, 2, size, dtype=np.uint8).astype(bool)
        q = rng.integers(0, 16, size, dtype=np.uint8) % (1 << b)
        w = rng.integers(0, 16, size, dtype=np.uint8) % (1 << b)
        if t == 1:
            first = draw.copy()
        if kind == "uniform":
            draw, q, w = [np.broadcast_to(z[:, :1, :1], size) for z in (draw, q, w)]
        if kind == "freeze":
            draw = first
        if kind in ("zero", "known"):
            q.fill(0)
        if kind == "known":
            w.fill(0)
        args = (gates, draw, q, w)
        new = update(*args, kind)
        if t <= 16:
            used += int((draw if kind in ("redraw", "freeze") else
                         np.where(gates.any(axis=2, keepdims=True), gates, draw)).sum())
        if t in (1, 4, 16, 17, 32):
            for transform in (lambda x: np.roll(x, 1, axis=1), lambda x: x[:, ::-1, ::-1]):
                if not np.array_equal(update(*map(transform, args), kind), transform(new)):
                    flags.append(["symmetry", t])
            if not np.array_equal(update(*[x.copy() for x in args], kind), new):
                flags.append(["replay", t])
            for lane in range(min(lanes, 8)):
                if not np.array_equal(scalar(*(x[lane].tolist() for x in args), kind), new[lane]):
                    flags.append(["scalar", t, lane])
            earlier[str(t)] = measure(new)
        lost += int((links(gates) & ~links(new)).sum())
        gates = new
        if t == 16:
            original = pulse(gates)
            damaged = gates.copy()
            damaged[:, 0, :] = False
            pulse_at_cut = pulse(damaged)
            erased = int((original != pulse_at_cut).any(axis=1).sum())
        if t > 16:
            damaged = update(damaged, draw, q, w, kind)
            if t in (17, 32):
                normal, injury = pulse(gates), pulse(damaged)
                later[str(t)] = dict(diff=int((normal != injury).any(axis=1).sum()),
                    recovered=int(((normal == injury).all(axis=1) &
                                  (original != pulse_at_cut).any(axis=1)).sum()),
                    crossings=int(((normal & ~original) != 0).any(axis=1).sum()),
                    changed_after_cut=int(((injury & ~original) != 0).any(axis=1).sum()),
                    damaged=measure(damaged))
    if lost and kind != "redraw":
        flags.append("lost")
    if kind == "uniform" and any(v["partial"] for v in earlier.values()):
        flags.append("uniform")
    return dict(size=n, bits=b, kind=kind, lanes=lanes, before=earlier, after=later, erased=erased,
                lost=lost, probes_to_16=used, flags=flags)
