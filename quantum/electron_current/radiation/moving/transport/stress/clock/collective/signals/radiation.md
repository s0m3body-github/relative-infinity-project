# Can the directional exchange carry energy?

[Overview](README.md) · [Directional numerator](../motion.md) · [Original experiment](plane-first.json) · [Corrected experiment](plane.json) · [Local update](plane.py)

The [rest experiment](receiver.md) needs a long-range mode. Simply adding attractive scalar modes cannot give the parallel and opposing light coefficients simultaneously. Here we separately test whether the signed contraction that can give them has a causal radiating sector. We use the linear conserved-source wave equation as an input, as in the [weak field reference](https://arxiv.org/abs/gr-qc/0501041). The six axes are a finite way to store tensor components. They do not derive this equation or its constraints from the material.

## Source and neighbors

Use signature $(+---)$, laboratory time, unit wave speed and planar dependence $z=n\cdot\mathbf x$. All energies are in simulation units per transverse area. In the plane frame use transverse axes $x,y$. Prepare a constant symmetric matrix $M$ and a scalar pulse $P=F(t)g(z)$,

$$
 F(t)=\sin^6(\pi(t-2)/4)\quad (2\le t\le6),\qquad
 g(z)=\cos^6(\pi z/2)\quad (|z|\le1),
$$

continued by zero. With centered first differences $D$ at common pitch $h$, take

$$
 J^{00}=(n^TMn)D_z^2 P,\qquad J^{0i}=-(Mn)_i D_tD_z P,\qquad
 J^{ij}=M_{ij}D_t^2 P .
$$

The squares here compose two first differences. Commuting them gives $D_t J^{0\nu}+D_z n_iJ^{i\nu}=0$ exactly. The source has zero integrated density, with signed local perturbations. It is an imposed stress pattern rather than a model of a positive isolated body.

Use $M=xx-yy+(xy+yx)/2$ for the tensor case, with juxtaposition denoting outer products. For the mixed pulse add $0.75(xn+nx)+0.4nn+0.3(xx+yy)$. Two controls take $xx+yy$ or $nn$. The adverse source uses $M=xn+nx$ and retains **only** the current. Rotate the whole frame through four orientations.

Store density, six signed current projections and six normal stresses along the [icosahedral axes](../motion.md). Start all thirteen fields at zero. At each step and site update every component by

$$
 H^{j+1}_l=H^j_{l-1}+H^j_{l+1}-H^{j-1}_l+h^2J^j_l .
$$

The divergence satisfies the same homogeneous equation for conserved input. At $|z|\le14$ and times through 12 the pulse cannot return from a boundary. The two fixed detectors at $z=\pm4$ record the outgoing field. To check the update independently, a site impulse contributes $h^2$ to future events at time separations $d+1,d+3,\ldots$ steps, where $d$ is its integer distance. This follows by induction from the update. Summing $D_t^2F$ on that sequence telescopes to $D_tF/(2h)$ at the retarded time. Summing by parts in $z$ moves each $D_z$ onto the retarded profile, with a sign for the propagation direction. Evenness of $g$ then gives the same scalar amplitude at either detector,

$$
 U_h(t)=\frac h2\sum_l g(lh) D_tF(t-4+lh).
$$

For conserved inputs it multiplies $(n^TMn,\ \pm Mn,\ M)$. This agrees with the saved detector fields to floating precision. The test allows the support of the centered source stencil and checks for any signal before $5-h$.

## Why the sign changes

Use the [conserved-source numerator](https://arxiv.org/pdf/1105.3735#page=23) with the earlier rest normalization $K(A,B)=2 A_{\mu\nu}B^{\mu\nu}-\operatorname{tr}A\operatorname{tr}B$. For an outgoing conserved field all time and normal entries cancel in the contraction, leaving

$$
 K(H,H)=(H^{xx}-H^{yy})^2+4(H^{xy})^2 .
$$

Apply this identity to the outgoing slope. It gives a positive sum of two polarizations for a transverse tensor and zero for the two nonradiating controls. An isolated current instead contributes $-4|\mathbf H^{0}|^2$. Deleting the current at readout from a conserved signal also changes the result. Conservation and the signed current contribution are essential.

For forward time and space differences $v^j=\nabla_t^+ H^j$, $s^j=\nabla_z^+ H^j$, multiply the update by the centered time slope and sum by parts. The exact energy on a half step is

$$
 E^{j+1/2}=\frac h2\sum_l \big[K(v_l^j,v_l^j)+K(s_l^j,s_l^{j+1})\big].
$$

Its step increment is $h^2\sum_l K(J_l^j,D_tH_l^j)$. In a freely translating outgoing pulse the link product involves adjacent slopes. After integrating the whole pulse the flux is the squared **centered** slope, as [derived after the first failure](flux.md).

The original reduction used the squared forward slope. The [first run](plane-first.json) had 36 flagged pulse cases and a failed regression. At 32 cells per unit a mixed pulse gave 6.25988642 against work 6.24814036. The wrong flux and all retained field samples reproduced with zero recorded change. The corrected detector gave 6.24814036, agreeing with the work and final energy within $2\times10^{-14}$ across the fine grid. The predicted correction was tested independently on both sides. A negative signed flux survives in the broken case.

| Pulse | Corrected flux at 8 cells per unit | At 16 | At 32 |
|---|---:|---:|---:|
| Tensor and mixed | 5.79948 | 6.15512 | 6.24814 |
| Transverse trace and longitudinal | zero within roundoff | zero within roundoff | zero within roundoff |
| Unpaired current | −4.63958 | −4.92409 | −4.99851 |

## A spatial and temporal discretization bound

Compare with $U(t)=\frac12\int_{-1}^1g(z)F'(t-4+z)\,dz$. Write $L_0(\omega)=1$ and $L_j(\omega)=(15+6\cdot2^j+3^j)\omega^j/32$ for $j>0$. These bound the derivatives of $g$ at $\omega=\pi$ and of $F$ at $\omega=\pi/2$ by expanding the sixth powers. The sampled sum $h\sum g=5/8$ is exact on the three grids by the same Fourier expansion. The centered stencil costs at most $(5/8)h^2L_3(\pi/2)/12$. For the trapezoid on $gF'$ the endpoint derivative term vanishes. The fourth order Euler–Maclaurin remainder adds at most

$$
 \frac{h^4}{720}\sum_{j=0}^4 {4\choose j} L_j(\pi)L_{5-j}(\pi/2).
$$

The integration length cancels the prefactor one half. At $t=7.5$, the three sine harmonics of $F'$ have coefficients $\pi(15,-12,3)/64$. The first integrates nonnegatively, the second uses $\int g\cos(\pi z)\,dz=15/32$ and the third can cost at most $3\int g$. Hence the peak is at least $\pi(12\cdot15/32-3\cdot5/8)/128$. Dividing the two error terms by this lower bound gives 0.006077 at 32 cells per unit. The independent continuum quadrature gives a relative difference of 0.001114.

This establishes a planar linear example. It leaves three-dimensional constraint propagation on a finite grid, stability under feedback, optical detection and a material source of the required currents open. Adding the whole tensor interaction to the scalar attraction would count the static strength twice.
