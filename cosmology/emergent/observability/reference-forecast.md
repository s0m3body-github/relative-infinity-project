# Can a shared orientation replace an absolute phase reference?

**Relative Infinity™ · Active Observability · 25 December 2026 UTC**

Martin Hajduch proposed the hidden reversal and shared calibration test. OpenAI Codex contributed to its design. This is a new decoder test of **existing** [phase-sensitive oscillator](selective-forecast.md) solutions. The seven oriented separations and one reverse-orientation control are already known. No randomized score or calibration comparison has been run at registration.

## What is hidden

Fix one of the seven interior occupations, $\lambda=1/3$, peak 3 and $g=1/2$. Draw a fair sign $S$ and an independent orientation $A$ taking values $+1,-1$. The physical coupling uses $AY$. Each fresh copy starts at rest with the same actuator and field. Ideal orientation is fixed throughout each shot. The input interaction energy is zero. This does not price the preparation or maintenance of the reference.

Set $Z=\mathrm{diag}(1,-1)$. The two incident vectors at fixed $p$ differ by $Z$ and a common phase because $c_1^*c_2=ih$. The projected current is unchanged and $ZYZ=-Y$. With the reaction transformed too, unique evolution predicts the same complete oscillator trace for $(S,A)$ and $(-S,-A)$. Thus the oriented template is indexed by $SA$. In particular the symmetry is about a change of **both** signs. Any readout error law must also respect this equivalence. No orientation tag, trial order, matter port or signed numerical residual reaches the decoder.

## Registered comparison

Use archived samples of $(q,s)$ at $x=1$ from 2 to 6 inclusive every 1/8. Keep the three-grid allowances per trace from the earlier test. The additional read error is bounded by $10^{-6}$ per coordinate. Use the strongest late coordinate per occupation, selected from the known templates before drawing trials. Record also the first qualifying sample. Distinct templates require separation greater than the sum of the two error radii including allowances. A template-free comparison of two noisy copies can use a distance threshold of twice the larger radius when separation exceeds four times that radius. Require all seven pairs to pass both criteria by 6. Keep the initial failed derivative check separate.

1. For a hidden reversal probability $r$ in $0,0.1,0.5,0.9,1$, predict optimal single-shot accuracy $\max(r,1-r)$. Adding a known positive copy with an independent orientation drawn from the same law leaves that optimum unchanged. A rule that always declares matching records positive then scores $(1-r)^2+r^2$.
2. Give both shots the same hidden orientation. Predict perfect matching-based recovery, even at $r=1/2$. Deliberately use opposite orientations at $r=1/2$. The matching rule must then fail on every trial, and a decoder told the relation must recover every sign.
3. For fair orientation marginals and a disagreement probability $d$ between copies, test $d=0,0.1,0.5,0.9,1$. Predict optimal accuracy $(1+|1-2d|)/2$. As a conditional timing model, independent Poisson reversals at rate $\nu$ **between** shots give $1-2d=\exp(-2\nu\Delta)$. Report the maximum allowed $\nu\Delta$ at 90%, 95% and 99% accuracy. This assumes a switching law. It measures no physical retention time.

Enumerate the complete signed probability tables with exact weights. Separately shuffle or independently draw 20,000 synthetic trials per occupation and condition with NumPy generator seed 20261225 and independent uniform read errors within the bound. Give each rule only the allowed reading or pair, predeclared calibration and channel law. Flag a deviation over 0.02 in any randomized score, a wrong exact result, failed numerical margin, missing trace or discrepancy above $10^{-8}$ in the existing reversal control. Keep the signed results. Statistical repetitions of a stored solution are validation of a decoding rule only. A distribution that leaks the hidden choices in its noise or an orientation changing within a shot requires a different experiment.
