"""Illustrate the first four-line loop from the measured water network."""

from pathlib import Path
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(7.2, 2.1), layout="constrained")
pts = {"A": (0.18, 0.15), "B": (0.82, 0.15), "C": (0.18, 0.85), "D": (0.82, 0.85)}
labels = {"A": "(000) 10₁,₉", "B": "(000) 8₅,₃", "C": "(200) 9₄,₆", "D": "(101) 9₃,₆"}
# Parallel paths are distinguished by their signed contributions to the closure.
for x, y, tag, pos in [
    ("A", "C", "−63", 0.48),
    ("A", "D", "+69", 0.33),
    ("B", "C", "+72", 0.33),
    ("B", "D", "−89", 0.48),
]:
    a, b = pts[x], pts[y]
    ax.annotate(
        "",
        xy=b,
        xytext=a,
        arrowprops=dict(arrowstyle="->", lw=1.6, color="#296476", shrinkA=9, shrinkB=9),
    )
    mid = [v + (w - v) * pos for v, w in zip(a, b)]
    ax.text(
        *mid,
        tag,
        ha="center",
        va="center",
        color="#924d25",
        fontsize=11,
        bbox=dict(facecolor="white", edgecolor="none", pad=1)
    )
for k, (x, y) in pts.items():
    ax.scatter([x], [y], s=24, color="#193840")
    ax.text(x, y + (0.10 if y > 0.5 else -0.11), labels[k], ha="center", va="center", fontsize=11)
ax.set_xlim(0, 1)
ax.set_ylim(-0.10, 1.10)
ax.axis("off")
fig.savefig(Path(__file__).with_name("water_loop.svg"), metadata={"Date": None})
