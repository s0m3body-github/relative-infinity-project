# Why did the outgoing work miss?

The [first trial](plane-first.json) used a forward difference in the two far detectors. At 32 cells per unit a mixed pulse gave work 6.24814036 and flux 6.25988642. The signed field energy matched work. The discrete characteristic wave matched the detector. Both indicate a reduction error. Keep this failure against the original $10^{-8}$ tolerance and repeat the same calculation with the following prediction.

At step equal to pitch $h$, a freely outgoing planar wave advances by one cell each step. Let $v_j=(H^{j+1}-H^j)/h$ be its forward slope at one exterior station and $K$ the signed contraction. In the discrete energy the kinetic part uses the square of a slope, while the link part multiplies adjacent slopes. After the whole compact pulse has crossed the station the integrated energy is

$$
 \frac h2\sum_j \big[K(v_j,v_j)+K(v_j,v_{j-1})\big]
 =h\sum_j K\left(\frac{v_j+v_{j-1}}2,\frac{v_j+v_{j-1}}2\right).
$$

Thus the correct integrated detector uses the centred time slope. The excess in the old expression has to equal $h\sum_j K(v_j-v_{j-1},v_j-v_{j-1})/4$. Test this independently on every branch and spacing. Require both the old flux and each stored field sample to match the first archive within $10^{-10}$. Keep the broken-current failure and the conservation, pressure and rotation controls. Check the original continuum criterion also with an analytic discretization bound on the scalar amplitude. No change to the source, propagation, indices, exterior geometry or comparison times.
