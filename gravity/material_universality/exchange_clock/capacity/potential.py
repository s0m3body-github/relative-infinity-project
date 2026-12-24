"""An alternative work assignment adds a scalar phase after the mixing event."""
from . import ledger

CONFIG = dict(ledger.CONFIG,name="potential",kind="scalar")


if __name__=="__main__":
    from . import test_potential
    ledger.main(CONFIG,test_potential)
