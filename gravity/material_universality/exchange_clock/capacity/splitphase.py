"""Test the scalar potential on the same pair of bounded material records."""
from . import perturb, ledger

CONFIG = dict(perturb.CONFIG,name="splitphase",kind="scalar")


if __name__=="__main__":
    from . import test_splitphase
    ledger.main(CONFIG,test_splitphase)
