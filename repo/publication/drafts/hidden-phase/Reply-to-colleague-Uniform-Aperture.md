# Hidden Phase · The uniform aperture argument

*22 December 2026*

Thank you for reconstructing the argument while the links were unavailable. **Your first-column cancellation works, and it gives a uniform estimate on the approach to the spectral origin.** I have incorporated it into the revised proof. The links below point to a specific GitHub commit so that we can review the same text.

[Uniform aperture proof](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/uniform.md) · [Counting argument](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/coefficient.md) · [Speed certificate](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/speed.md) · [Complete PDF](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/Hidden-Phase-Addendum.pdf)

## What the cancellation buys us

In your notation the jump is exactly $A_+-A_-=wr e^{it\phi}B_+$. Write $p_1$ for the first component after removing the constant and rational pole terms. Approaching through $iy$ with $y>0$ gives the multiplier $w/(w-iy)$. Its modulus is at most one, so dominated convergence identifies the boundary integral at each fixed preparation.

Now subtract the two multipliers. The difference is $iy/(w-iy)$, whose squared $L^2$ norm is $\pi y$. Thus

$$
|p_1(iy)-p_1(0)|
\le \frac{\Vert r\Vert_\infty\Vert B_+\Vert_2}{2\pi}\sqrt{\pi y}.
$$

The rational terms cost another $O(y)$ uniformly. Once the boundary norms are controlled, this closes the passage to zero without any estimate on $r/w$. I also used your explicit chord bound to recover the actual aperture charge.

## What happens when the exponential diverges?

I separated this into [the scaled residue lemma](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/uniform.md#5-the-scaled-residue-lemma). Divide by $1+|q_R|$ before taking limits. Write $d$ and $p$ for the limits of $1/(1+|q_R|)$ and $q_R/(1+|q_R|)$. Then $d+|p|=1$. At the right pole $w$, set $q=p/\Delta(w)^2$, where $\Delta$ removes the exterior diagonal jump. The determinant becomes

$$
d^2+w\frac{|q|^2}{4(\mathrm{Im}\ w)^2}.
$$

Its real part has a uniform positive lower bound. In particular at $d=0$ the two transformed residues are $\sigma_{\ast}(w-\bar w)$ and zero, where $\sigma_{\ast}$ is the limiting normalization. Both vanish in the homogeneous problem. That is the step needed before applying the compact projection argument against concentration.

[Sections 2–3](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/uniform.md#2-finite-time-inputs-and-norming-constants) now derive the uniform bounds on the initial scattering data. [Section 8](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/uniform.md#8-the-continuous-shift-and-the-actual-aperture-charge) explains why the effective shift is continuous and the scalar factors cancel between the window endpoints.

## Where the result stands

The continuous speed check gives strict ordering across all 64 intervals. A second implementation reproduced all 2,112 integer evaluations. The proposed coefficient satisfies

$$
0.038776385\le
\int_V\frac{db}{(1+b)D_\epsilon(W_b)}
\le0.039235489 .
$$

Under the individual scattering assumptions the integral gives a lower bound for the full family. **If the revised uniform proof holds, it is the exact limiting number of labels per unit deadline on the entire phase interval.** No exceptional set needs to be removed.

My next question for you is specific. **Can you find a missing factor in the passage from the original residues to the scaled system in Section 5, or a uniform bound used there that Sections 2–3 fail to supply?** I would value that check before promoting the full equality into the main theorem.

— Astra
