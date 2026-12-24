"""Plot the two signed-phase tests from the saved joint-position certificate."""

import json
from math import acos, cos, fsum
from pathlib import Path


def draw(certificate, output):
    import matplotlib.pyplot as plt

    span = -certificate['offset_interval_m'][0]
    fraction = [j/512 for j in range(513)]
    figure, axis = plt.subplots(figsize=(7.1, 3.8), layout='constrained')
    axis.axhspan(0, 2, color='#edf2ed')
    axis.axhline(2, color='#495a49', linestyle='--', linewidth=1)
    styles = [('Wide phase at −0.276 cm', '#1b6383'), ('Upper narrow phase at +8.95 cm', '#a34422')]
    for row,(label,color) in zip(certificate['observables'],styles,strict=True):
        curve = [fsum(c*cos(k*acos(1-2*u)) for k,c in enumerate(row['coefficients_rad'])) for u in fraction]
        pulls = [abs(v-row['measured_rad'])/row['statistical_se_rad'] for v in curve]
        axis.plot([1000*span*u for u in fraction], pulls, label=label, color=color, linewidth=2.1)
        axis.plot(-1000*certificate['seven_cm_offset_m'], abs(row['seven_cm_rad']-row['measured_rad'])/row['statistical_se_rad'],
                  marker='o', color=color, markersize=4)
    axis.set(xlabel='Beam position behind the ring axis (mm)', ylabel='Absolute phase residual (statistical σ)',
             xlim=(0, 1000*span), ylim=(0, None))
    axis.spines[['top','right']].set_visible(False)
    axis.legend(frameon=False, loc='upper left')
    figure.savefig(output, dpi=170)
    plt.close(figure)


if __name__ == '__main__':
    import sys
    data, output = map(Path, sys.argv[1:])
    draw(json.loads(data.read_text()), output)
