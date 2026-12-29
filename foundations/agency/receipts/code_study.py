"""Can memory replace a second return line?"""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .codes import search
from .contacts import GRID

PARTS = sorted(GRID)


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.receipts.test_codes",
                     "foundations.agency.receipts.test_contacts")
    return plain(search(*GRID[k]))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    return dict(flags=flags, tests=rows["tests"]["tests"], primary=rows["404"]["swapped"],
                extra=[k for k in PARTS if F(rows[k]["swapped"]["memory"]) >
                       F(rows[k]["persistent"]["0"]["memory"])],
                no_extra_memory=[k for k in PARTS if rows[k]["swapped"]["memory"] ==
                                 rows[k]["swapped"]["bare"]])


if __name__ == "__main__":
    submit("receiptcode", PARTS, ["codes.py", "test_codes.py", "test_contacts.py"],
           evaluate, review)
