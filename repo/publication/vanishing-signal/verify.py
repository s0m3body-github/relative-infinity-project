"""Verify the finite example and the saved interventions. Python 3.10+, standard library."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import importlib.util
import json
import re

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[2] / "synthesis/consolidation/world/relational/observer"
KIT = LAB / "calibration"
RANKS = (172, 173, 174)
ANSWERS = ["11", "01", "00"]


def require(condition, label):
    if not condition:
        raise ValueError(label)


def report(name):
    return json.loads((LAB / f"observer-{name}.json").read_bytes())


def observe():
    spec = importlib.util.spec_from_file_location("bank", KIT / "check.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    gains, cuts, d, j = m.grid(1024)
    require((len(gains), len(cuts), j, d) == (353, 352, 173, Fraction(9, 1999838)), "bank")
    require(m.counts(1024)["states"] == 241169, "states")
    cuts[172] -= Fraction(5, 10**6)
    cuts[173] += Fraction(5, 10**6)
    samples = (gains[172] + d, gains[173], gains[174] - d)
    require(all(g < samples[0] or g > samples[2] for g in cuts), "straddled threshold")
    traces, late, words = [], [], []
    for rank, sample in zip(RANKS, samples):
        vector = [m.observe(g, sample, 14) for g in cuts]
        require(all(done for _, _, done in vector), "unfinished contact")
        late.append(vector)
        trace = []
        for t in range(21):
            pair = []
            for g in cuts[172:174]:
                lo, hi, _ = m.observe(g, sample, t)
                a, b = [round(Fraction(v, m.Z), 6) for v in (lo, hi)]
                require(a == b, "ambiguous rounding")
                pair.append(float(a))
            trace.append(pair)
        traces.append(trace)
        angles = [abs((20 * gains[rank] * n + 176) % 360 - 180) for n in (1262, 1280)]
        require(all(abs(x - Fraction(1041074, 100000)) > Fraction(4, 100000)
                    for x in angles), "launch boundary")
        words.append("".join("1" if x < Fraction(1041074, 100000) else "0" for x in angles))
    require(late[0] == late[1] == late[2] and words == ANSWERS, "shared exit or answers")
    return traces, words


def motion(rows):
    """Read the actual target velocities at both terminal times, independent of expected words."""
    require(len(rows) == 2 and all(len(r) == 2 for r in rows), "targets")
    answers = []
    for velocities in rows:
        require(all(min(abs(x), abs(x + 1)) < 1e-5 for x in velocities), "off branch")
        answers.append("".join("1" if x < -.5 else "0" for x in velocities))
    require(answers[0] == answers[1], "inconsistent terminal times")
    return answers[0]


def check_records(traces, words):
    s = report("snapshot")["audit"]
    require(not s["flags"] and s["edges"] == 496 and not s["replay"]["flags"], "snapshot")
    require(s["fixed"][0] > 26227 * 10**115 and s["fixed"][1] > 20245 * 10**115, "gaps")
    old, new, separate = [report(n) for n in ("capture", "transfer", "separation")]
    require(len(old["audit"]["rejected"]) == 102, "lost capture failure")
    require(old["audit"]["groups"]["full"] == [[0, 0]] * 3, "loading control")
    a = new["audit"]
    require(a["corner"] == 96 and not a["rejected"] and not a["flags"], "corners")
    require(a["unflipped"] == [[0, 0], [1, 0], [1, 1]], "ports")
    require(a["reset"] < 1.8e-10 and a["loaded"] < 5.71e-12, "nominal reset and load")
    require(new["results"]["phaseplus-1"]["levels"][-1]["reset"][0] > .00321, "reset control")
    controls = {"full": words, "plain": words, "lead": ["11", "10", "00"], "lag": words,
                "off": ["11"] * 3, "late": ["01"] * 3, "phaseplus": words, "phaseminus": words}
    for group, expected in controls.items():
        for i in range(3):
            levels = new["results"][f"{group}-{i}"]["levels"]
            require(len(levels) == 2 and all(motion(v["speed"]) == expected[i] for v in levels),
                    f"delivery {group} {i}")
            if group == "full":
                require(len(levels[-1]["bank14"]) == 352 and levels[-1]["half"] < 1e-8, "writer")
    require(not separate["flags"] and not separate["audit"]["flags"], "swap")
    positions, deliveries = [], []
    for i in range(3):
        for full in range(2):
            for level in range(2):
                readings = []
                for early in range(2):
                    row = separate["results"][f"{i}-{full}-{early}-{level}"]
                    word = motion(row["actual"])
                    require(not row["flags"] and word == ("11" if early else words[i]), "export")
                    require(row["signed"] > .0232 and row["escaped"] < 1e-5, "separation")
                    for t in (10, 12, 14):
                        for v, w in zip(row["snapshots"][str(t)], traces[i][t], strict=True):
                            require(abs(v-w) < 5.1e-7, "contact reading")
                    readings.append(word)
                    if full and level and not early:
                        positions.append([round(x, 5) for x in row["positions"][0]])
                if full and level:
                    deliveries.append(readings)
    require(separate["audit"]["levels"][-1]["position"] < 1.02e-9, "timing intervention")
    return positions, deliveries


def prepare():
    traces, words = observe()
    positions, deliveries = check_records(traces, words)
    files = [KIT / x for x in ("check.py", "check_snapshot.py", "witnesses.json")]
    files += [LAB / f"observer-{n}.json" for n in ("snapshot", "capture", "transfer", "separation")]
    return dict(traces=traces, positions=positions, deliveries=deliveries, words=words,
                sha256={p.relative_to(LAB).as_posix(): sha256(p.read_bytes()).hexdigest() for p in files})


def verify():
    data = prepare()
    page = (HERE / "Keep-the-Signal.html").read_text(encoding="utf-8")
    payload = re.search(r'<script type="application/json" id="readings">(.*?)</script>', page, re.S)
    require(payload and json.loads(payload[1]) == data, "offline data or source digest changed")
    print("353 gains, 352 common exits, two probes sampled at 21 times.")
    print("Required:", *data["words"])
    print("After pickup:", *(r[0] for r in data["deliveries"]))
    print("Before pickup:", *(r[1] for r in data["deliveries"]))
    print("Verified 24 interventions, 96 corners, 102 initial rejections and the reset failure.")


if __name__ == "__main__":
    verify()
