"""Scheduler adapter. Publish only retrospective comparisons and synthetic controls."""
from pathlib import Path

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from simulator.candidates import audit, sampling

CHOICE = "foundations.local_dynamics.entanglement.connectivity.choice"
BAO = "cosmology.expansion_rate.acoustic"
CASES = {
    "tests": ["simulator.candidates.test_candidates", BAO+".test_reservation"],
    "clocks": ["synthesis.relativity.parity.test_clocks",
               "gravity.material_universality.exchange_clock.capacity.test_drift"],
    "original": ["repo.publication.clock_case.test_case", "gravity.orbits.radial.test_exterior"],
    "instrument": [CHOICE+".test_choice", CHOICE+".test_fraction",
                   "repo.publication.drafts.particle-love.test_model",
                   "repo.publication.drafts.particle-love.test_review"],
    "expansion": ["simulator.test_acoustic_distances", "simulator.test_field_growth"],
}
PARTS = [*CASES, "coefficients", "reserve", *(f"stream-{i}" for i in range(sampling.STREAMS))]
FILES = [
    *sorted(Path("simulator/candidates").glob("*.py")),
    "simulator/candidates/protocol.md", "simulator/measurement-results.csv",
    "synthesis/relativity/parity/clocks.py", CHOICE.replace(".", "/")+"/events.py",
    "repo/publication/clock_case/optics.py",
    *(name.replace(".", "/")+".py" for names in CASES.values() for name in names),
    *(Path(BAO.replace(".", "/"))/name for name in
      ("reservation.md", "reservation.py", "distances.py", "cmb_spa/CLASS_mean.txt",
       "cmb_spa/CLASS_MargeStats", "cmb_spa/CLASS_Cov_Mat.txt")),
    "rip_queue/recipes/thesis-search-run.json", "rip_queue/recipes/thesis-search-score.json",
    "rip_queue/studies/thesis-search.json",
]


def evaluate(part):
    if part in CASES:
        return tests(*CASES[part])
    if part == "reserve":
        from cosmology.expansion_rate.acoustic import reservation as r
        from cosmology.expansion_rate.acoustic.test_reservation import fixture
        mock = r.prepare(fixture())
        y = mock["microwave"]["prediction"]
        cov = [[.01 if i == j else .001 for j in range(4)] for i in range(4)]
        synthetic = r.open_group(mock, y, cov, set())
        return dict(flags=[] if synthetic["microwave"]["chi2"] == 0 else ["zero"],
                    status="reserved", example=mock, synthetic_only=synthetic)
    if part == "coefficients":
        from synthesis.relativity.parity.clocks import lithium
        from repo.publication.clock_case import optics
        data = audit.report()
        li = lithium("proper", 0.)
        new = data["lithium"]
        flags = []
        if (abs(new["speed"]-li["beta"]) > 1e-14
                or abs(new["product_minus_one_ppb"]-li["measured_ppb"]) > 1e-6
                or abs(new["sigma_ppb"]-li["sigma_ppb"]) > 1e-9):
            flags.append("original frequencies")
        for key, row in data["static"].items():
            clock = key.split("/")[0]
            if optics.beta("two" if clock == "split" else clock) != row["beta"]:
                flags.append(key)
        return dict(report=data, flags=flags)
    return sampling.stream(int(part.split("-")[1]))


def review(rows):
    sample = sampling.reduce_streams([rows[f"stream-{i}"] for i in range(sampling.STREAMS)])
    counts = {k: rows[k]["tests"] for k in CASES}
    return dict(flags=sample["flags"] + [k for k, n in counts.items() if not n],
                tests=counts, sample=sample)


if __name__ == "__main__":
    run("thesis-search", PARTS, FILES, evaluate, review)
