# Reproduce the comparisons

[Study](README.md) · [Original plan](plan.md) · [Stronger rival](budget-plan.md) · [Failed expectations](correction.md) · [Dependency inventory](inventory.json)

Use Python 3.12 and NumPy at the repository root. The new circuit calculations themselves use the standard library. The portable replay also runs the earlier spin and learning comparisons. The study has no new laboratory inputs. The [human comparison](../../aspect/control/README.md#reproduction) has its own source instructions.

~~~sh
python3 -m unittest foundations.agency.through.revision.test_witness foundations.agency.through.revision.test_learn foundations.agency.through.revision.test_budget
python3 -m foundations.agency.through.revision.replay
~~~

With the two local CSV files, add the argument below to reproduce all aggregate comparisons.

~~~sh
python3 -m foundations.agency.through.revision.replay --people
~~~

The distributed review passed 51 tests and 365 comparison groups. They comprise 32 response-table slices, 77 learning slices, 63 inspection slices, 46 human comparisons, 44 disruption checks, 12 fixed-weight controls and 91 earlier controls. The 1,155 learner designs include all 33 budgets at seven switch counts and five calibration choices. The [separate calculation](independent.py) verifies the learner on a named lane, compares thresholds by rational signs and reproduces all three exact inspection risks at every budget. The [figure](chart.py) uses the four-switch slice.

* [All local programs](witness.json). The archived reduction predates the added direct no-signalling counterexample. Keep its missing forecast check visible. The replay verifies the old scores, then reports the new 3.5 endpoint separately. Tables carry four times the left coefficient. The survey stores an integer histogram of sixteen times the squared quantum maximum.
* [The continuing receiver](learn.json). Small examples enumerate old and new errors and all ties. The two-lane controller also tests all binary memories and readings, both terminal interventions, a complete training flip and a burst-only flip. The larger examples sum probabilities analytically.
* [Perfect information](budget.json). Preserve the earlier failed sample-size assertion in the historical record. The replay checks every calculation and the corrected test separately. The [human archive](../../aspect/control/judgment.json) retains all three discrepancies. Reproducing them is required.
* [Replay code](replay.py). Integer and rational records must agree. Floating comparisons use relative and absolute tolerances of 1e-10 and 1e-12. Later decimal rounding in the article does not set the decision thresholds.

This verifies a model and a retrospective analysis. Human review of the derivations, a physical isolation test and an independently reserved cohort remain open.
