# How fine must a link rule be?

30 December 2026 · [Calculation](pitch.py) · [Published limits and quotes](pitch_limits.json) · [Results](pitch_results.json) · [Cancelling step](pitch_magic_results.json) · [Handoff](../../../../../../repo/continuity/frontier.md#how-fine-must-a-link-rule-be)

A finite rule sends long waves slightly off the continuum speed. Take each wave operator used in the source studies. Solve its own recurrence for the frequency of a plane wave over 20,000 directions. Read the leading order and coefficient of the mean lag and of the directional spread. Turn two orthogonal arms through 400 frozen lattice orientations for the resonator signal. Convert published propagation limits into the largest pitch.

Every rule has a second-order mean lag. The gravitational-wave limits allow a pitch of tens of micrometres. If light shares the rule the photon delay requires a pitch below about 10⁻²⁷ m. No stable time step cancels the lag. Assumptions are listed in the result files.

~~~sh
python3 -S -m rip_queue.client start world-pitch
python3 -S -m rip_queue.client start world-pitch-magic
~~~
