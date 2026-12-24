# How much moving matter must a probe remember?

## Four bytes at one event

Specify one observation event, its empty radar chart and a query velocity $\mathbf p$ in units of $c$. Let there be any finite number of positive incoming source contributions $s_i$, already including rest mass, null propagation and the source proper-time Jacobian. Their separately supplied total is $S>0$. Ask for the gravitational work per unit of probe proper time, divided by its universal coupling and $S$. For the relative rule it is
$$
R(\mathbf p)=\sum_i h_i [2(U_i\cdot U_p)^2-1],\qquad h_i=s_i/S .
$$
For prescribed motion this work gives the first change in the matter action, hence in the accumulated phase of a coherent probe of known rest mass. Forces also require how the work varies with position. Unprepared incoming waves or signed stress sources require additional inputs. [Where the pair weight comes from](derivation.md#two-moving-ends)

There is an exact summary. The ten entries of the symmetric matrix $\sum_i s_i U_i^\mu U_i^\nu$ suffice for every timelike probe. Its Minkowski trace returns $S$. Ten independent *linear* response statistics, counting that total, can be necessary even at small speeds. Take ten velocities consisting of zero, both signs of each coordinate velocity $h\mathbf e_i$ and the three velocities $h(\mathbf e_i+\mathbf e_j)$ for $i<j$, with $h=1/20$. Rational elimination gives rank ten for their pair-weight matrix. This certifies the lower bound within additive linear factorizations. A normalized record with the trace already specified has nine remaining independent moment coordinates. [Rank certificate and encoder](packet.py)

There is also a physical obstruction. A positive set of identical scalar emission and absorption couplings would give a Gram matrix $K(a,b)=\sum_j g_j(a)g_j(b)$ with every principal determinant nonnegative. For relative speed $3c/5$ the two diagonal weights are 1 and the off-diagonal weight is $17/8$. The determinant is **−225/64**. It rules out any number of independent positive scalar channels in this reciprocal factorization. The exact bilinear form on symmetric source moments is $2X:Y-{\rm tr}_\eta(X){\rm tr}_\eta(Y)$. Six directions are positive and four negative. The three time-space components are negative already in the doubled contraction, and trace reversal changes the sign along the metric itself. These are signs of an *exchange pairing*. The dynamical field energy and constraints of a proposed mediator need their own derivation. [Executable two-velocity counterexample](../../../../simulator/test_contact_recoil.py)

For a bounded measurement let $|\mathbf b_i|\le1/10$ for every source and $|\mathbf p|\le1/5$ for every permitted query. Put
$$
 K=\sum h_i\gamma_i^2 b_i^2,\quad
 \mathbf J=\sum h_i\gamma_i^2\mathbf b_i,\quad
 Q=\sum h_i\gamma_i^2\mathbf b_i\mathbf b_i^\mathsf T.
$$
Expanding the square in the relative weight gives
$$
 R=2\gamma_p^2[1+K-2\mathbf p\cdot\mathbf J+\mathbf p^\mathsf T Q\mathbf p]-1.
$$
Here $0\le K\le1/99$, $|\mathbf J|\le10/99$, $Q$ is positive semidefinite and $\operatorname{tr}Q=K$. Thus the last quadratic lies in $[0,Kp^2]$. Use its midpoint $Kp^2/2$. This gives a worst absolute angular error of $1/2376$. At the limiting speeds, equal counterstreams on the $x$ axis and on the $y$ axis have exactly the same $K,\mathbf J$. A probe along $x$ gives exact responses differing by $1/1188$. Any decoder using just those moments must miss one by at least $1/2376$ somewhere.

Store $K$ in seven bits over $[0,1/99]$ and the three $J$ components in eight, eight and nine bits over $[-10/99,10/99]$. Split each range into equal bins and decode their midpoints. The length of the vector of worst current errors is $(3/2)(10/99)/256$. The three absolute errors sum to
$$
 \frac1{2376}+\frac{17}{202752}+\frac{25}{50688}
 =\frac{607}{608256}<0.001.
$$
The second term propagates half a bin of $K$ through $2\gamma_p^2(1+p^2/2)$ and the third bounds $4\gamma_p^2|\mathbf p\cdot\delta\mathbf J|$. All endpoints and comparisons are rational. This is a uniform bound for all allowed source mixtures and probes, without assuming isotropy. Four bytes is a sufficient size. Global optimality among all codes is open.

As a worked input, take strengths 2, 1 and 5 with velocities $(1/10,0,0)$, $(0,-1/15,1/24)$ and $(0,0,1/10)$. Store the total 8 separately. In hexadecimal the rest of the record is **f3 40 eb ad**. For a probe at $(1/5,0,0)$ it gives $658337/608256$ against the exact $6692599/6182352$. [Reproduced example](results/work.json)

## A record for a whole flight

A complete event record need not predict the next event. Place equal resting masses at $x=\pm a$ or at $y=\pm a$. Both have identical initial source strength, zero gradient and the same velocity moments at the midpoint. At a second station $x=3a/4$ the two strengths, in units of their initial value, are **16/7** and **4/5**. For a constant-speed straight passage the line integrals of the strengths divided by the common initial value are $(a/2)\log7$ and $a\log2$. A record of where the incoming influences originate can matter even when the source has never accelerated.

Prepare freely coasting massive sources with fixed rest masses and velocities, a probe of constant velocity $\mathbf p$ on a prescribed segment, and no free incoming field. Set $c=1$ below. Require simultaneous source–probe distances at least $d>0$ throughout a duration $T$. Check that requirement exactly by minimizing the squared separation, a quadratic in time, against both endpoints and its stationary point. The largest simultaneous separation $D$ during the flight is finite for a finite set of sources. Specifying source histories back to time $-D/(1-1/10)$ supplies every retarded root, since the null flight time is at most $|\mathbf r|/(1-|\mathbf b|)$. The containing region must enclose those signal paths or supply their fields on its boundary.

For simultaneous separation $\mathbf r=\mathbf x(t)-\mathbf z_i(t)$ the positive proper retarded distance is
$$
 \rho_i=\sqrt{r^2+\gamma_i^2(\mathbf r\cdot\mathbf b_i)^2}.
$$
It follows either by solving the quadratic null equation and including its Jacobian, or by evaluating the spatial separation in the source rest chart. With $M=\sum m_i$, score the dimensionless mean
$$
 \overline W=\frac{d}{MT}\int_0^T
   \sum_i \frac{m_i}{\rho_i(t)} F(U_i\cdot U_p)\,dt .
$$
To recover the leading action in ordinary units multiply by $Gm_{\rm probe}MT/(\gamma_p d)$ with $T$ in seconds. The path and velocity limits apply throughout. Measurement of a differential phase would also need its other arm and controls.

Use $N$ equal intervals. At each midpoint round $d/\rho_i$ down to a multiple of $2^{-20}$ using an integer square root of the squared rational argument. The resulting unnormalized weights are $m_i\lfloor 2^{20}d/\rho_i\rfloor/2^{20}$. Reuse the four-byte direction code. Include **one more byte** for their sum divided by $M$, in midpoint bins on $[0,1]$. If every weight rounds to zero any admitted source direction can be used in that bin. Decode each five-byte sample and average. Storage is independent of the number of sources. The encoder still processes the incoming sources and requires their prepared histories. [Flight encoder and reader](flight.py)

For source and probe speed limits $s=1/10$, $p=1/5$, the maximum weight is $F_* =2(1+sp)^2/[(1-s^2)(1-p^2)]-1$. Along the path, $|\dot\rho_i|\le\gamma_i|\mathbf p-\mathbf b_i|$. This follows by viewing $\rho_i$ as a norm whose maximum stretch is $\gamma_i$. Also $\rho_i\ge d$. The time derivative of the dimensionless integrand is therefore bounded by $F_*(s+p)/[(1-s^2)d]$. The mean absolute distance in time to the midpoint of a cell of width $h$ is $h/4$. Writing $\epsilon=607/608256$, the uniform absolute error from reading the whole flight is bounded by
$$
 \epsilon+\frac{F_*+\epsilon}{512}+\frac{F_*}{2^{20}}
       +\frac{F_*(s+p)}{4(1-s^2)}\frac{cT}{dN}.
$$
The terms account for discarded direction and quantization, the strength byte, the retarded distance evaluation and the variation during each time interval. No unbounded series or empirical time-step extrapolation enters the result. Take $cT=d$ and $N=64$. The 320 bytes give an error below **0.004732** in the stated normalized mean. Duration, clearance, path and total mass are the separately known protocol. For weaker clearance or longer flight the formula gives the required number of samples for time resolution.

As a check, let one source be at rest a distance $d$ behind a probe receding at $c/5$, with $cT=d$. Its exact normalized mean is $(65/12)\log(6/5)$, enclosed between 0.987575099300 and 0.987575099301. The readout is 0.987432311581. A separate co-moving example exercises the proper-time null Jacobian. With speed $21c/221$, a longitudinal separation has $\rho/r=221/220$ and a transverse one has $\rho/r=1$. The encoder distinguishes them. For accelerating or self-reacting sources a bound on changing work, boundary flux and light travel will require a physical evolution law. The earlier finite wave study supplies such an estimate under a different linear model. [Numerical record](results/work.json) · [Wave evolution with matter](../../../../gravity/spatial_cell_test/refinement/README.md)

## Seven bits for one final reading

If the only question is the mean over the specified flight, it is cheaper to do the averaging before storing the answer. Use the same positive, rounded distance weights and evaluate the relative work of each stream against the known probe velocity exactly. Average the unquantized midpoint sums and encode that single number in 128 uniform bins between zero and $F_*=157/132$. The reader returns the bin centre. With $cT=d$ and 256 evaluation times the distance, time and final half-bin errors together are at most
$$
 \frac{F_*}{2^{20}}+\frac{F_*(s+p)}{4(1-s^2)256}+\frac{F_*}{256}
 =\frac{22834237}{4567597056}<0.005 .
$$
The 256 quadrature evaluations are work for the encoder. Only the seven-bit result travels to the reader. For the receding example its value is 106, which decodes to 0.98961293. The 320-byte trace supports extra queries, such as the work over any contiguous subset of its time bins. The final index supplies one specified scalar.

Six bits cannot meet the same absolute tolerance uniformly. Fix $M,d,T$, reference chart and the probe flight with velocity $c/20$ along $x$. Give a single source that same velocity and put it a transverse distance $80d/j$ away, for $j=1,\ldots,65$. All 65 preparations fit inside a finite region, respect the speed and clearance restrictions and give retarded rest-frame weight one. Their normalized mean readings are exactly $j/80$. Adjacent readings differ by 0.0125, more than twice 0.005. With a fixed-width binary record, two must share one of 64 codewords, and a common decoded value would miss the tolerance on at least one preparation. Thus **seven bits are necessary and sufficient for this output** given the declared side information. This counts the communicated final result. Computing it still needs a source model, initial conditions and incoming influences. [Exact decoder, error bound and 65-case witness](../../../../simulator/test_contact_recoil.py)
