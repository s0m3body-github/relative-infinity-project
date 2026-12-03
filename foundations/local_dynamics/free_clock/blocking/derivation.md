# Eliminating the lengths between two clock events

Take $S=S_R-\lambda V-m\sum\ell$, where $S_R$ includes the oriented exterior turns on the fixed boundary. Here $m=8\pi\mu$ is the source weight. A local exchange of a pair of material states supplies this last term when the source occupies its positive rest-energy branch. A dilute copy reads phase proportional to proper time. Transferring this material rule to the entire star is an assumption. The four angular sectors, fixed tip squared lengths 1 and ring squared lengths 8 are part of the preparation. Classical elimination of internal lengths has a precedent in the construction of improved Regge actions. The calculation below concerns this specific four-dimensional geometry with a material source. [Clock and source](../../../../repo/publication/2026-12-03-clock-and-gravity.md#a-clock-with-mass-added) · [Hartle and Sorkin on the Regge boundary term](https://web.physics.ucsb.edu/~quniverse/papers/boundary_terms_regge84-wSorkin.pdf) · [Bahr and Dittrich on improved and perfect actions](https://arxiv.org/abs/0907.4323)

## Both variations on a flat layer

Let $x,y$ be the squared radial lengths at its two ends and $l>0$ its proper time. Introduce the signed variables
$$
 u=(x-y)/(2l)-l/2,\qquad v=u+l,\qquad s=x+u^2=y+v^2 .
$$
They let a radial marker pass through a turning point. Each of four timelike triangles has area $l\sqrt{s}/2$. On one flat four-simplex the three spatial ring vectors projected perpendicular to the central worldline have diagonal Gram entries $s$ and off-diagonal entries $s-4$. Its determinant is $16(3s-8)$. Summing the four volumes gives $2l\sqrt{3s-8}/3$. The deficit on each central triangle is $\delta(s)=2\pi-3\arccos[(s-4)/(2s-4)]$. Define
$$
 A=2\sqrt{s}\,\delta-2\lambda\sqrt{3s-8}/3,\qquad
 H=\delta/\sqrt{s}-\lambda/\sqrt{3s-8},\qquad
 K=2\sqrt{s}\,\delta'=12/[(s-2)\sqrt{3s-8}].
$$
Then $A'=H+K$. At fixed $x,y$, $l\,\partial_l s=-2uv$. Varying all hinge areas and the volume, using cancellation of angle variations in $S_R$, gives the time-edge equation
$$
 A(s)-2uvH(s)=m. \tag{1}
$$

At a cut with squared radius $x$, take incoming end speed $v$, incoming length $l$, outgoing start speed $w$, outgoing length $h$. Write $H_v=H(x+v^2)$ and similarly for $H_w$. Varying the common radius gives the second independent equation
$$
 -(v-l)H_v+(w+h)H_w-\int_v^w K(x+r^2)\,dr=0. \tag{2}
$$
The first two terms are the timelike triangle and volume forces. The cut has six radial triangles, each of area $\sqrt{2|x-2|}$. To check the last term, let $q=\sqrt{2/|3x-8|}\,r/\sqrt{x+r^2-2}$. The one-sided normal angles on the regular components can be parametrized by $\operatorname{asinh} q$ for $x>8/3$, $\operatorname{sign}(q)\operatorname{acosh}|q|$ for $2<x<8/3$, and $\arccos q$ for $x<2$. The oriented difference times $12/\sqrt{2|x-2|}$ is the integral in (2). In the last case the actual future interior angle is $\arccos(-q)$, and a timelike area decreases as $x$ increases. The two signs give the same cut formula. These angles follow by projecting the tip and third ring vector perpendicular to the radial triangle. The product extends through $x=2$ and $8/3$ by continuity when $s>8/3$. The finite root checks have regular faces. Claims about a mesh with an exactly null face require this stated continuous force convention. [Oriented Lorentzian angles](https://arxiv.org/abs/1908.10022) · [Closed cut formula and checks](layers.py) · [Original eight-cell variations](../refinement.py)

Write $J(s,z)=K-H-2zH'$, $D(s,z)=K+H-2zH'$. Equation (2) is equivalently $\int_v^w J(x+r^2,r^2)\,dr=lH_v+hH_w$. Subtract (1) on the two layers. The identity
$$
 \frac{d}{dr}\left[A(x+r^2)-2r^2 H(x+r^2)\right]=2rJ(x+r^2,r^2)
$$
then gives $\int_v^w rJ\,dr=v l H_v+w h H_w$. With $d=w-v\ne0$ these two moment equations give the transfer
$$
 d\int_0^1(1-t)J\,dt=lH_v,\qquad
 d\int_0^1 tJ\,dt=hH_w,\quad r=v+td .
$$
One scalar solve determines the next jump and the other equation determines the next length when $H_w\ne0$. At the central reflection plane the condition is $(u+l)H=\int_0^u K(x+r^2)\,dr$. The computation stores one layer and the count to date, independently of the total number of layers. Independent solves with all time lengths and radial markers free check the transfer. Ring permutations make the radial first variations equal at symmetric solutions. This establishes stationarity there under the individual radial variations as well. Local uniqueness was certified in the ring-symmetric space, allowing independent changes along time. [Transfer calculation](study.py) · [All-edge numerical solve](direct.py) · [Interval existence and local uniqueness](finite_roots.py)

## What is left at the boundary

On the branch in the certificate the unique solution $S(z)$ of $A(S)-2zH(S)=m$ has $D>0$ and $S'=2H/D$. A layer has $s=S(uv)$. As layers become short the marker lies on $x=S(v^2)-v^2$. The exact identity $y-x=-(u+v)l$ supplies its proper-time rate $dx/d\tau=-2v$ in this reduction. Its proper duration is therefore the difference of the following primitive between two signed speeds,
$$
 B(b)-B(a)=\int_a^b F(v)\,dv,\quad F(v)=1-S'(v^2)=J/D.
$$
This remains regular at the centre $v=0$. On a complete crossing let $S(v_b^2)-v_b^2=1$, $v_b>0$. Then $\tau=2 B(v_b)$ with $B(0)=0$. Any number of arbitrarily placed intermediate cuts cancels by addition. A repeated radius needs a direction label to select the incoming or outgoing leg. [Numerical primitive](boundary.py) · [Finite enclosure of the integral](certificate.py)

There is also a reduced action. Choose a mass-independent reference speed $a(x)$ on the allowed component of a cut and write $I(x,v)=\int_{a(x)}^v K(x+r^2)\,dr$. Use zero near the turning point. On a stationary flat edge its initial and terminal radial derivatives are $+p(x,u)$ and $-p(y,v)$ in a common boundary convention. Equations (1) and (2) give, for a nonzero endpoint speed $r$,
$$
 p(x,r)=\frac{A(x+r^2)-m}{2r}-I(x,r),\qquad
 \partial_r p=H-\frac{A-m}{2r^2}.
$$
At a zero flat-edge speed use the original one-sided force from (2). On the refined branch $\partial_r p=0$ and $p=rH-I$. A monotone leg has the action $W(x_a,x_b)=-\int_{x_a}^{x_b}p(x)\,dx$. The signed initial and final derivatives match at any internal cut. Changing the reference moves a mass-independent endpoint term. Since $\partial_m p=-1/(2r)$ on this branch,
$$
 -\partial_m W=\int_{x_a}^{x_b}-\frac{dx}{2r}=\Delta\tau .
$$
The two traces agree at the turning point, so the moving internal endpoint also cancels there. This is the action normalization inherited from the source term. On a finite stationary mesh the same differentiation of its extremized action gives $-\partial_m W_N=\sum l$ by the chain rule, at fixed $\lambda$. Empty calibration determines $\lambda$ before this derivative is taken. The executable comparison splits a monotone leg at an arbitrary radius and checks the time against an independent variation in mass of its integrated action. [Boundary action and clock](boundary.py) · [Joined and split tests](../../../../simulator/test_clock_blocking.py)

## When any straight subdivision is exact

If $H(s_*)=0$ and $m=A(s_*)$, (1) holds for every endpoint product on that shape. Split the interval from $-\sqrt{s_*-1}$ to $+\sqrt{s_*-1}$ at any speeds, set $x=s_*-v^2$ and take $l$ equal to the difference of speeds. Each cut has $w=v$ and satisfies (2) separately. Conversely, inherited splits at all fractions vary $uv$ in (1) while fixing $s$, which requires $H=0$. Substituting $\lambda=\delta(s_*)\sqrt{3s_*-8}/\sqrt{s_*}$ gives
$$
 \mu_* = \frac{2\delta(s_*)}{3\pi\sqrt{s_*}},\qquad
 \tau_*=2\sqrt{s_*-1}.
$$
At the refined empty calibration this puts $\mu_*$ in $[0.0249913520,0.0249931770]$. Keep $\lambda$ fixed when partitioning this particular solution. Each coarse mesh's own empty calibration would give a different special mass. [Enclosures and nonuniform split test](results/proof.json)

## Changing the shape of the rods

Keep the tip rods fixed. Give the three opposite edge pairs of a tetrahedral ring positive squared lengths $d_1,d_2,d_3$ (a disphenoid). All four faces are congruent. On the four-cell patch set $s=1+l^2/4$, $g_i=s-d_i/2$, and $a=[(\sum d_i)^2-2\sum d_i^2]/4$. The spatial Gram determinant is $D_g=as-d_1d_2d_3/4$. The volume is $l\sqrt{D_g}/6$. The central triangle deficit uses the three angles with cosines
$$
 c_i=\frac{s g_i-g_jg_k}{\sqrt{(s^2-g_j^2)(s^2-g_k^2)}}.
$$
Put $\delta=2\pi-\sum_i\arccos c_i$. The four-cell force is
$$
 2(2s-1)\delta/\sqrt{s}-\frac{\lambda}{6}
 \left(\sqrt{D_g}+\frac{(s-1)a}{\sqrt{D_g}}\right)=m .
$$
Both choices $(8,8,8)$ and $(6,8,10)$ retain a regular root. Positive derivative is certified on $3\le s\le3.2$ before bisecting the force. The matched full-load clocks differ by more than 0.00441236. With the regular coefficient held fixed, the loaded-minus-empty responses differ by more than 0.00480861. These are four-cell statements. A corresponding refined shape measurement requires solving the deformed angular geometry under subdivision. [Exact inputs and finite calculation](shape.py) · [Matched and fixed-coefficient results](results/shape.json)
