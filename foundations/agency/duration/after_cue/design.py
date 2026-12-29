"""A four-interval delayed reproduction test with a fixed total and fixed rank."""
from itertools import combinations, product
from math import comb

MID = (360, 640, 920, 1200)
BITS = tuple(product((0, 1), repeat=2))
PROFILES = tuple(tuple(m + (2*b-1)*80 for m, b in zip(MID, (a, 1-a, c, 1-c)))
                 for a, c in BITS)
ANSWERS = tuple(tuple(int(x > m) for x, m in zip(row, MID)) for row in PROFILES)


def score(ms, position, trial):
    if ms is None or ms == MID[position]:
        return 0
    return int((ms > MID[position]) == ANSWERS[trial][position])


def best(size, weights=(1, 1, 1, 1), leak=False):
    """Enumerate all encodings. Decode by the majority at each state and position."""
    if len(weights) != 4 or min(weights) < 0 or not sum(weights):
        raise ValueError("Invalid request distribution")
    wins, count, winner = -1, 0, None
    for code in product(range(size), repeat=4):
        groups = {}
        for trial, stored in enumerate(code):
            key = (stored, BITS[trial][0] if leak else None)
            groups.setdefault(key, []).append(ANSWERS[trial])
        correct = sum(w*max(col.count(0), col.count(1)) for group in groups.values()
                      for w, col in zip(weights, zip(*group)))
        if correct > wins:
            wins, count, winner = correct, 1, code
        elif correct == wins:
            count += 1
    return dict(score=wins/(4*sum(weights)), maximizers=count, witness=list(winner),
                encodings=size**4)


def codebook(size):
    """Reverse the search. Choose answer strings first, then the best state per trial."""
    patterns = list(product((0, 1), repeat=4))
    return max(sum(max(sum(a == b for a, b in zip(row, choice)) for choice in book)
                   for row in ANSWERS) for book in combinations(patterns, size))/16


def jitter(error):
    # Times of the five physical boundaries can move independently by up to error ms.
    gap, margin = 10**6, 10**6
    for row in PROFILES:
        for offsets in product((-error, error), repeat=5):
            moved = [x+b-a for x, a, b in zip(row, offsets, offsets[1:])]
            gap = min(gap, min(y-x for x, y in zip(moved, moved[1:])))
            margin = min(margin, min((v-m)*(1 if x > m else -1)
                                     for v, m, x in zip(moved, MID, row)))
    return dict(minimum_gap=gap, minimum_margin=margin, increasing=gap > 0, correct=margin > 0)


def gate(n):
    """Smallest success count with an upper binomial tail at most one percent."""
    denominator = 4**n
    tail = 0
    for k in range(n, -1, -1):
        more = tail+comb(n, k)*3**k
        if 100*more > denominator:
            return dict(trials=n, required=k+1, tail=tail/denominator, one_less=more/denominator)
        tail = more


def evaluate(size):
    outcome = best(size)
    check = codebook(size)
    if outcome["score"] != check:
        raise ValueError("Encoder and decoder searches disagree")
    return dict(**outcome, decoder_check=check)


def controls():
    return dict(profiles=PROFILES, keys=ANSWERS, known_first_pair=best(2, (1, 1, 0, 0)),
                biased=best(2, (3, 3, 1, 1)), leaked_first_bit=best(2, leak=True),
                timing_ms={str(e): jitter(e) for e in (0, 10, 29, 30, 39, 40, 80)},
                cutoffs=[gate(n) for n in (64, 128, 256, 512)],
                drop_unknown_pair=dict(assigned=16, kept=8, correct=8,
                                       complete_case=1., all_trials=.5))
