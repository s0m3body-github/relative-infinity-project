# Predictions before scoring the switch trials

The [comparison plan](https://github.com/s0m3body-github/relative-infinity-project/commit/cb29be5e1296e63110a20219b1a99f0f750e17ef) specifies the estimand and controls. The 20 participants in [Bratzke and Bryce's deposit](https://osf.io/ygk96/) each have eight complete blocks with all 32 design cells. We verified the membership and parity answers from the stimuli. This stage uses 2,560 reports from repeated tasks and masks all 2,560 reports on switches. Both actual response times are available in every trial.

The SHA-256 digest of the 20 rows of predictions is

```
0b46f1073bfcac6015e868648d9b4de67bcc415bcd80d0115ec502860a119ecf
```

[The reader](readout.py) formats each row as an identifier followed by the storage, fixed item, second, whole and first forecasts, in milliseconds to eight decimal places, comma separated, with one final newline per row. The digest makes a later change to the forecasts detectable. The source data were publicly accessible throughout.

Download [Data.csv](https://osf.io/download/apcwj/) from the authors' folder without converting the decimal commas or line endings. Its SHA-256 digest is `1860b6f109201fa093962695c14dedf8ec8bf731bcbe2c53f5e2e1abb5b8896f`. From the repository root with Python 3.12 and the file in `build/Data.csv`, the following reproduces the digest.

```python
from pathlib import Path
from foundations.agency.duration.order import readout as r

forecasts = {}
for pid in r.PEOPLE:
    trials, issues = r.person(Path("build/Data.csv"), pid)
    assert not issues
    forecasts[pid] = r.forecast(trials)
print(r.seal(forecasts))
```
