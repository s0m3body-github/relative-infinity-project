# The cost of keeping time inside the observer

24 December 2026 · Mathematical note · [Recurrence](finite.md) · [Prediction problem and input estimates, §§1, 7–8](../../repo/publication/drafts/hidden-phase/paper.md)

## Three different tasks on one moving window

Fix the existence interval \(J\), shift \(p\) and moving centre \(X(t)=b_0t+p\) of the Hidden Phase draft with \(b_0\) interior to \(b(J)\). Retain the same aperture, normalization, causal deadline \(T\) and accuracy \(\epsilon=0.01\). Here we require readings at every permitted **integer** laboratory time. There is a common fixed start for all late readings. Write \(H\) for the last permitted integer time. Then \(H=\Theta(T)\). The world used for this mathematical target is the earlier scattering problem on the line. The scalar extension and a periodic simulation are separate problems.

An encoder can inspect the preparation. Compare a decoder which receives the query time with a finite autonomous classical machine which emits one reading per step. In the latter the encoder selects only the initial state, the output depends only on the present state, and the same transition is used every step. No external step index, future question or preparation-specific program is supplied. Include all timing and output memory. A different machine can be chosen for each deadline. Count distinguishable states, without charging for the description of the transition or requiring a spatially local realization.

| Task | Minimum labels or complete states | Fixed-length bits |
|---|---:|---:|
| Time supplied with the query | Θ(log T) | log₂ log T + O(1) |
| Autonomous production, arbitrary deterministic transition | Θ(T) | log₂ T + O(1) |
| Autonomous production, permutation of complete states | Θ(T log T) | log₂ T + log₂ log T + O(1) |

The last two rows concern a device that produces one receiver record. Even a machine simulating the full field would have to meet the corresponding lower bound if it implements this protocol. The upper bounds apply only to that output task.

## Input used in the proof

Put \(r=b(\theta)-b_0\). On \(J\) and for all \(t\ge t_*\) the true reading is within \(\eta=0.005\) of \(W_\theta(-rt)\) at the moving window. The common start can be increased to include the reporting and cone conditions. The cited profile estimates give

* \(W_\theta(d)>0.2574\) for \(|d|\le6\).
* \(W_\theta(d)<0.000013\) for \(|d|\ge42\).
* The family is compact in sup norm on a closed subinterval with the stated speed margin. Both \(|W'|\) and \(|dW'|\) are bounded uniformly. Write \(L>0\) for a bound on the first.

These are hypotheses inherited from the earlier mathematical result. In particular any successful machine produces more than 0.24 in the first range and less than 0.016 in the second. Its output differs by at most 0.015 from the profile. A late zero output suffices throughout the far range. The instantaneous profile may vary with the preparation.

## Time supplied versus time retained

For the first row the draft's geometric lower packing uses integer times \(8^j\), and its upper cover works also on the integer subset. More generally, if any finite complete state of a deterministic simulator suffices to answer all permitted queries to accuracy \(\epsilon\), the state itself can be sent as a prediction label. Thus \(M\ge N^*_\epsilon(T)\) for that query set. If a separate decoder introduces further error, use the combined tolerance. The array result in the draft yields \(\Omega(T)\) labels even for the common late snapshot. Its receiver and accessible extent differ from this moving window.

For an autonomous machine choose \(r=48/H\), possible at all sufficiently large horizons by the interior speed condition. All outputs from \(t_*\) through \(\lfloor H/8\rfloor\) are high and the output at \(H\) is low. A repetition of a state within the high block would trap the entire future in a high-output cycle. This requires \(\Omega(H)\) states even without reversibility.

For the matching upper bound, cover the fixed early histories to the target accuracy by finitely many output strings. Bin shapes to a sup error less than \((\epsilon-\eta)/3\). On each sign of \(r\), use geometric bins down to \(c/H\) with constant sufficiently small log width. The bound on \(|dW'|\) controls the effect of replacing the speed by a representative. For \(|r|\le c/H\) use zero offset and choose \(Lc<(\epsilon-\eta)/3\). The three errors together are strictly below the target, leaving room for finite output rounding.

Each noncentral bin with minimum absolute speed \(u\) needs a path only through \(\min(H,\lceil42/u\rceil)\), extended if necessary through the fixed early prefix. Every later output can use one shared zero state. There are boundedly many paths per bin, and their lengths sum as a geometric series to \(O(H)\). The central bin adds \(O(H)\). This construction can merge histories. To make a permutation instead, put each full length \(H+1\) record on its own cycle. There are \(O(\log H)\) such cycles.

## Why a permutation requires more states

Choose a geometric set of positive speeds from \(128/H\) up to a sufficiently small fixed speed available in \(b(J)-b_0\). Use a constant ratio \(R>8\) so large that \(38L/R<0.15\). Take the upper speed below one half and small enough that \(\lfloor6/r\rfloor\ge t_*\). There are \(\Theta(\log H)\) preparations. On every record mark the times from \(\lceil H/2\rceil\) through \(\lfloor3H/4\rfloor\). These blocks are entirely low since \(rt\ge64\) throughout.

No record repeats a marked state within its own block. A repeated state in a permutation gives a period at most \(H/4\) extending back to the high sample. That sample could be advanced by whole periods into the low part between \(H/2\) and \(H\).

Suppose two different records have a marked state in common. Label the corresponding marked times \(i\le j\) and put \(\delta=j-i\le H/4\). The rule is a permutation U. Applying \(U^{t-i}\), including negative exponents, gives identical states and outputs at t on the first record and \(t+\delta\) on the second, for \(0\le t\le H-\delta\). Call the first record the later starter. Its comparison samples \(a_r=\lfloor6/r\rfloor\) and \(b_r=\lceil42/r\rceil\) both belong to the overlap since \(t_*\le a_r\) and \(b_r+\delta\le42H/128+1+H/4\le H\) for large H. Thus the proof never needs an approximation during the scattering transient, nor any reading beyond the horizon.

* If the later starter is slower, its high sample at \(a_{r_{\rm slow}}\) coincides with a low sample since \(r_{\rm fast}(a_{r_{\rm slow}}+\delta)\ge R(6-r_{\rm slow})>42\).
* If the later starter is faster, its samples at \(a_{r_{\rm fast}},b_{r_{\rm fast}}\) differ by more than 0.224. Their separation is at most \(36/r_{\rm fast}+2\le38/r_{\rm fast}\). The slower profile has slope in time bounded by \(Lr_{\rm slow}\) throughout the shifted interval. Its machine outputs therefore differ by at most \(38L/R+2(\epsilon+\eta)<0.18\). This estimate applies at every allowed alignment, even when the profiles differ in shape.

Both cases contradict equality. All marked states across all these records must be distinct, proving \(\Omega(H\log H)\). Different preparations may still use disjoint arcs of a longer cycle. Only the marked blocks must be disjoint for this count. Together with the cycle construction this proves the stated rates.

The extra cost comes from retaining enough information for inverse evolution after the output has become uniformly small. This is a conditional deduction from the scattering estimates. It gives no universal physical cell size, no recurrence time for the observed universe and no bound on thermodynamic work.
