# Energy contracting toward a relative centre

The observable is how tightly energy is concentrated about a centre defined by the system. The electron linewidth tests a separate assumption about how quickly coherence is lost. [Finite response and measured line](hajduch_contraction.py)

I interpret Hajduch’s premise here as **concentration**. Energy can occupy a smaller region around a centre defined by the system itself. That is a statement about where energy is, and it has a finite mathematical expression. Connecting it to the electron’s spin requires a further statement about what an apparatus can measure. Below, one specific connection gives a prediction that disagrees with a measured resonance width.

The follow-up paper develops a reversible four-state example in which the size and spin response can be calculated separately. It also bounds the fraction of the measured excess phase allowed by the dissipative rule below. [Paper](Hajduch_Coherent_Contraction.pdf) · [Exact arithmetic checks](hajduch_coherent_response.py)

## A definition independent of the choice of origin

Consider a finite set of positive energy weights Eᵢ at positions xᵢ, as assigned by one local observer under one fixed spatial measurement convention. As an explicit choice for the relative attraction point, use the energy centroid a. Define the total energy E and the mean squared concentration radius R² by

$$
 E=\sum_i E_i,\qquad a=\frac{\sum_i E_i x_i}{E},\qquad
 R^2=\frac{\sum_i E_i\lVert x_i-a\rVert^2}{E}.
$$

Translating every position shifts a by the same amount and leaves R² unchanged. This construction applies in a local Euclidean spatial frame. Its application to a physical electron would require a model that specifies the energy distribution and how it is probed. The weights are an effective description.

Use n to count completions of a chosen local reference cycle. Between two readings keep Eᵢ fixed and let each displacement obey

$$
 x_{i,n+1}-a_{n+1}=s_n U_n(x_{i,n}-a_n),\qquad 0<s_n<1 .
$$

Here Uₙ is a rotation; common motion of the centre is allowed. Summing squared distances gives **R²ₙ₊₁ = sₙ² R²ₙ**, with total energy conserved by construction. For any finite N updates the squared radius is multiplied by the finite product of the sₙ². A constant s below one eventually brings R below any stated positive resolution. Arbitrarily varying sₙ below one guarantees inward steps but need not give a zero limiting radius. The rule specifies kinematics; a physical interaction must account for forces, stresses and energy exchange.

The same shrinkage works with any rotation Uₙ, including zero rotation. Even adding angular-momentum conservation to a classical rigid ring leaves an obstacle. For co-moving charge q and mass m on a ring, L = mr²ω and μ = qr²ω/2. Shrinking r can raise ω at fixed L while leaving μ/L = q/(2m) unchanged. This is an orbital current example. Electron spin is an intrinsic quantum angular momentum.

## A specific coupling we can test

For this test, suppose the hypothesized inward motion damps the **coherence of the measured anomaly transition**. Write its two transverse quadratures as a complex number z. In this description (0,0) means zero transverse coherence relative to the apparatus. Its relation to the spatial radius above would itself be a physical postulate.

Here is one finite, energy-conserving exchange model. In the sector with one excitation shared between the measured system and an outgoing mode of equal excitation energy, give the symmetric combination phase 1 and the antisymmetric combination phase exp(2iδ), relative to the unexcited reference. In the original two-state basis the diagonal amplitude is A = (1+exp(2iδ))/2 and the transfer amplitude is B = 1−A. Their squared magnitudes sum to one. At each reference event take a fresh unexcited outgoing mode and sum over its final state. The retained coherence is then z′ = A z and the retained excited-state population is p′ = |A|²p. For |δ| < π/2,

$$
 A=e^{i\delta}\cos\delta,\qquad
 \text{coherence retained}=\cos\delta,\qquad
 \text{excitation transferred per initial excitation}=\sin^2\delta .
$$

This also admits exact rational updates. With t = tan δ use A = (1+it)/(1+t²). The exchange is unitary on the system and outgoing mode together. Irreversibility in the observed system comes from discarding each outgoing mode. The relation between phase and loss is a consequence of this chosen exchange law, not of concentration alone.

**One independent exchange per cyclotron cycle** is the additional timing assumption tested here. Assign the entire excess spin phase to that exchange, in a frame rotating at the unperturbed cyclotron rate. Then δ = 2πaₑ where aₑ = g/2−1. Fan and colleagues measured g/2 = 1.00115965218059(13), worked at approximately 149 GHz cyclotron frequency and observed an anomaly resonance linewidth of 0.06 Hz. The approximate trap frequency suffices for this scale comparison. Using the measured anomaly sets δ; the *other* recorded observable tests the resulting loss. [Fan et al., Fig. 3(b) and accompanying text](https://cfp.physics.northwestern.edu/documents/2023MeasurementElectronMangeticMoment.pdf)

| Quantity | Result |
| --- | ---: |
| Excitation transferred per initially excited turn under this law | 0.00005309 |
| Predicted intrinsic full resonance width at half maximum | approximately 1.26 million Hz |
| Reported anomaly linewidth | 0.06 Hz |

To get the width, put q = |A|. The first-order coherence after k cycles is proportional to qᵏ in the rotating frame. At frequency offset Δν, write x = 2πΔν/ν꜀. Its weak-probe line is proportional to (1−q²)/(1+q²−2q cos x). Setting the denominator to twice its on-resonance value gives

$$
 W=\frac{2\nu_c}{\pi}\arcsin\!\left(\frac{1-q}{2\sqrt q}\right)
 \quad \text{when }0< (1-q)/(2\sqrt q)<1 .
$$

The geometric correlation sum can also be truncated after M lags. The absolute omitted tail of the normalized two-sided sum is at most 2qᴹ⁺¹/(1−q), so every positive target tolerance is reached after finitely many terms. The executable uses rational trigonometric bounds on the width, spans one quoted standard uncertainty on aₑ and holds the rounded frequency fixed. [Exact arithmetic checks](hajduch_contraction.py)

The mismatch is over twenty millionfold. Fan et al. attribute the observed width to cyclotron decay and finite drive duration. Even assigning the entire 0.06 Hz to independent per-turn damping gives a coherence-loss ceiling of about πW/ν꜀ ≈ 1.3 × 10⁻¹² per cycle in this line model, since W ≥ ν꜀(1−q)/π. This is a scale bound, not a fitted confidence interval. A model that destroys the *measured* coherence on each turn by the amount required above is incompatible with this line. A coherent redistribution within the electron and its field, a different event interval, or a process acting on a different observable requires its own phase and linewidth calculation.

## How a contracting configuration could affect the magnetic moment

A possible alternative is that the internal energy settles into a stationary distribution while the observable spin phase stays coherent. The question then concerns the energy of that distribution in a magnetic field. Let ΔE(B) be the positive spin splitting computed from a finite electron–field interaction at weak field magnitude B. Write μ_B = |e|ℏ/(2mₑ). Between two fields in the linear-response regime the target is

$$
 \frac{g}{2}\simeq
 \frac{\Delta E(B_2)-\Delta E(B_1)}{2\mu_B(B_2-B_1)} .
$$

Any contraction energy common to both spin orientations cancels from their splitting. A viable mechanism must compute the part that depends on orientation relative to the magnetic field, while allowing the observed narrow transition. Supplying a fitted g in the energy law would already insert the answer. The attraction centre, its size and the electron–field coupling that would give this spin-dependent energy are open elements of the hypothesis. [Local phase and the independent QED target](../electromagnetism/hajduch_qed.md)
