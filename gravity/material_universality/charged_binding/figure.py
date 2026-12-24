"""Plot the two mass defects and the separately visible within-ion frequency changes."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .records import IONS, mass_record
from .study import plateau_changes


def plot(output):
    fig, (mass, ions) = plt.subplots(1, 2, figsize=(9, 3.8), layout="constrained")
    for i, ion in enumerate(IONS):
        r = mass_record(ion)
        m = r["mass_defect_on_nominal_carbon_eV"]
        mass.errorbar(
            m,
            i,
            xerr=r["inferred_binding_se_eV"],
            color="#145c6e",
            capsize=4,
            fmt="o",
            label="Measured mass defect" if i == 0 else None,
        )
        mass.plot(
            r["energies_eV"]["boost_binding_eV"],
            i + 0.15,
            marker="D",
            linestyle="none",
            mfc="white",
            mec="#b35027",
            label="Moving-charge prediction" if i == 0 else None,
        )
    mass.set(
        yticks=[0, 1],
        yticklabels=["HD⁺", "H₂⁺"],
        ylim=(-0.36, 1.58),
        xlabel="Binding mass × c² (eV)",
        title="Ground-state mass deficit",
    )
    mass.legend(loc="upper left", frameon=False, fontsize=9)
    for i, r in enumerate(plateau_changes()):
        center = r["central_jump_in_1e-10"]
        lo, hi = r["visible_ink_jump_interval_in_1e-10"]
        ions.plot([lo, hi], [i, i], color="#145c6e", lw=2)
        ions.scatter(center, i, s=30, color="#145c6e")
    ions.axvline(0, color="0.5", lw=1, ls="--")
    ions.set(
        yticks=[0, 1, 2],
        yticklabels=["Ion 1", "Ion 2", "Ion 3"],
        ylim=(-0.42, 2.38),
        xlabel="Late − early frequency ratio (10⁻¹⁰)",
        title="Frequency change in individual H₂⁺ ions",
    )
    for ax in (mass, ions):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", alpha=0.18)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    plot(parser.parse_args().out)
