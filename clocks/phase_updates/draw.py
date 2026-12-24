"""Plot the analytic phase sensitivity. Sampled points are for display only."""
import math
from pathlib import Path

import matplotlib.pyplot as plt

theta = [math.pi * k / 300 for k in range(301)]
sensitivity = [math.sin(x) / x if x else 1.0 for x in theta]
fig, ax = plt.subplots(figsize=(7.0, 1.8), layout="constrained")
ax.plot(theta, sensitivity, color="#145c72", linewidth=2.3)
ax.set_xlim(0, math.pi)
ax.set_ylim(0, 1.06)
ax.set_xticks([0, math.pi/4, math.pi/2, 3*math.pi/4, math.pi],
              ["0", "π/4", "π/2", "3π/4", "π"])
ax.set_yticks([0, 0.5, 1])
ax.set_xlabel("Baseline phase per local update (radians)")
ax.set_ylabel("Fractional phase\nsensitivity")
ax.grid(axis="y", color="#e0e8e8")
ax.spines[["right", "top"]].set_visible(False)
fig.savefig(Path(__file__).with_name("phase_sensitivity.svg"), metadata={"Date": None})
