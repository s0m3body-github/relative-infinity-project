"""Only replace the 40 timed count packets lost in the first reduction."""
import sys
from . import aperture, pilot, pilot_score

if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(pilot.trial)
    else:
        pilot_score.reduce_trials(resume=True)
