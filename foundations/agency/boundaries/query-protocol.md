# How many interventions suffice to locate every functional boundary?

Follow-up after [the first schedules](issued/contacts.json). The nonlinear counterexample in the worker was confirmed, but a separate unit test passed a mutable list to the cached exhaustive comparator. Keep the original reduction and [test](issued/test_contacts.py.txt), fix the caller and rerun those tests with this extension. No change to the propagation code or the archived schedules.

Prepare any $n\ge2$ bits independently on a line. Each output at a fixed deadline is an unknown deterministic Boolean function of its radius-$R$ interval, truncated at the ends. $R\ge1$. Declare algebraic degree at most $r\ge1$ in the unique multilinear binary expansion. Each trial returns all output bits. The question is to identify exactly all partitions within which these outputs depend only on their own block's initial inputs. No intermediate reading, extra side channel, missing samples, unknown noise, or free baseline. Sites and the radius bound are known. Allow constant outputs and independent programmable laws at every port. This is a more general interface than the predictive cell.

Predict that the *minimum worst-case number of preparations*, even for adaptive exact identification, is
$$
\sum_{j=0}^{\min(r,w)} {w\choose j},\qquad w=\min(2R+1,n).
$$
Use a repeating period of $w$ distinct input coordinates, toggling at most $r$ colours in one trial. Check the necessity of the constant term even though constants carry no cross influence. Challenge the count with arbitrary choices of trials, including unbalanced and nonperiodic ones. Check the boundary of the proof on a ring where the proposed schedule can fail.

Exhaust all 65,536 subsets of the sixteen four-site input words for radius one. For each degree 1, 2 and 3, enumerate admissible nonlocal truth tables at each site and test whether a table can hide on the chosen subset. Compare an independent algebraic calculation including the subspace of purely local functions. Test the design on longer paths to width nine. Preserve adverse controls that omit a sample, add an unpromised interaction or wrap the line. Grouping and complexity are relative to the imposed port interface. No claim about experience follows.
