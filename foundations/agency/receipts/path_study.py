"""Check both epochs with shared outgoing contacts."""
from .batch import plain, submit, tests
from .contacts import GRID, audit
from fractions import Fraction as F

PARTS = sorted(GRID)


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.receipts.test_contacts",
                     "foundations.agency.preservation.test_switch")
    return plain(audit(*GRID[k]))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    def beats(a, b):
        return [k for k in PARTS if F(rows[k]["scores"][a]) > F(rows[k]["scores"][b])]
    return dict(flags=flags, tests=rows["tests"]["tests"], primary=rows["404"]["scores"],
                full_over_parity=beats("fork", "parities"), remote_over_fork=beats("remote", "fork"),
                fork_over_remote=beats("fork", "remote"))


if __name__ == "__main__":
    submit("receiptpath", PARTS, ["test_contacts.py", "../preservation/test_switch.py"],
           evaluate, review)
