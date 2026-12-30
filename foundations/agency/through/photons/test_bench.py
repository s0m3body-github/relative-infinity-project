"""Physical wiring predictions and deliberate failures for the proposed bench."""

import csv
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from . import bench as b


def records():
    for trial in range(1, 4*b.N+1):
        mode = b.MODES[(trial-1) % 4]
        x, y, j, spare = ((trial-1)//4 >> i & 1 for i in range(4))
        start = 100000 * trial
        first = 8*trial if mode == "stored" else start+1
        cue = (x, y)[j]
        action = spare if mode == "filter" else cue
        feedback = spare if mode == "cut" else action
        yield [trial, mode, start, first, first+1, first+2, first+3,
               start+5, start+6, start+7, start+8, x, y, j, cue, action, feedback, feedback]


class Bench(unittest.TestCase):
    def test_exact_selector_average(self):
        for x, y, out0, out1 in product((0, 1), repeat=4):
            scores = [b.score(x, y, z, (out0, out1)[z]) for z in (x, y)]
            self.assertEqual(sum(scores), 2*(x != y)*(out1-out0))
            self.assertLessEqual(abs(sum(scores)), 2*((out0, out1)[x] != (out0, out1)[y]))

    def test_fixture(self):
        result = b.audit(records())
        for name in b.MODES:
            row = result[name]
            self.assertEqual(row["different"], b.N//2)
            self.assertEqual(row["ones"], b.N//2)
            if name in ("live", "stored"):
                self.assertEqual(row["signed_mean"], 0.5)
                self.assertGreater(row["lower"], 0.35)
            else:
                self.assertEqual(row["lower"], 0.)
        # The outward action still responds after cutting the return.
        self.assertEqual(result["cut"]["outward_mean"], 0.5)
        self.assertEqual(result["filter"]["outward_mean"], 0.)

    def test_reject_incomplete_or_impossible_record(self):
        rows = list(records())
        for bad in (rows[:-1], [rows[0], *rows]):
            with self.assertRaises(ValueError):
                b.audit(bad)
        for column, value in [(0, 0), (1, "wrong"), (2, 0), (3, 5), (7, 100000),
                              (8, 100007), (9, 0), (11, 2), (13, -1), (14, 1)]:
            row = rows[0].copy()
            row[column] = value
            with self.assertRaises(ValueError):
                b.audit([row, *rows[1:]])

    def test_csv(self):
        with TemporaryDirectory() as root:
            file = Path(root) / "fixture.csv"
            with file.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(b.FIELDS)
                writer.writerows(records())
            self.assertEqual(b.read(file), b.audit(records()))
            file.write_text("trial,mode\n")
            with self.assertRaises(ValueError):
                b.read(file)

    def test_bypass_fools_the_score(self):
        # Wiring the cue straight to the last output gives a false return.
        def bypass():
            for row in records():
                if row[1] == "cut":
                    row[-1] = row[-4]
                yield row
        row = b.audit(bypass())["cut"]
        self.assertGreater(row["lower"], 0.35)
        self.assertEqual(row["readout_errors"], b.N//2)
