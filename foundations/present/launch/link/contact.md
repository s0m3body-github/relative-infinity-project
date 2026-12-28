# Let the clock matter carry the message

[Registered comparison](contact-plan.md) · [Local counter](contact.cpp) · [Data and decisions](contact.json) · [An actual extra turn](age.md)

The [common wave](wave.md) let two distinguishable clocks exchange phase. It added a new force. Is that force necessary to make the transmitting phase observable? In the original one-dimensional model **a disturbance of the material itself can do the job**. There is a price. The clocks now have to share a matter field and a portion of that field travels between them.

## The source

Set $A=0$, $\kappa=0$ and use a single complex matter field with two compact cores of frequency $\omega$. Use the positive sense for both. With $a=\sqrt{1-\omega^2}$ their initial profile before tapering is

$$
f(x)=\sqrt{\frac{2a^2}{1+\sqrt{1-4a^2}\cosh(2ax)}}.
$$

At the left core put $\psi=e^{i\alpha}f$ with the same taper as [before](protocol.md). At the right put $\psi=f(x-L)$. Set $\dot\psi=i\omega\psi$ with one extra radial velocity on the left,

$$
\delta\dot\psi=\epsilon\cos(1.25x)\psi .
$$

On this release slice the two supports are disjoint. The increment is orthogonal to the rotational velocity in the real kinetic metric. It has zero charge and adds zero net momentum by reflection. Its energy cost is $\epsilon^2\int\cos^2(1.25x)|\psi|^2\,dx/2$, independent of $\alpha$. At $\omega=0.90$, pitch 1/32 and $\epsilon=0.08$ the measured cost is 0.00214392. Halving the velocity costs 0.00053598.

Once the two disturbances overlap, rotating just the left preparation is no longer a symmetry of the complete solution. The two-core initial condition has only one common phase freedom. Even a linear superposition in a region of weak fields has an intensity cross term. The full evolution uses the nonlinear equation throughout. No radiation field, directed communication rule, imposed motion or externally timed change of law is needed in this comparison. We still pay for preparing the fields and their velocities.

## The local record

The receiver station stays at $x=L$. Store its initial phase ray. Compare the complex material value at that site with the ray on each update. A crossing has positive real part with the imaginary part going from negative to nonnegative in this reference. Use four adjacent samples, including the first one after the crossing interval, and cubic interpolation to estimate intensity. The comparison can therefore be completed one step after the interval. Require positive phase increments below one radian and intensity above $10^{-6}$ through the readout.

Store the intensities on crossings 12 to 16. Use five integers rounded to units of $10^{-5}$. Neither the emitter's phase, its charge, a sender turn count, lookup of a body position nor elapsed simulation time enters these measurements. The [counter](contact.cpp) is an ideal local measuring device. Its reference, counter, four-sample buffer, stored readings and lack of loading are assumptions. The comparison against a library runs outside the simulation. The same receiver can follow the distinct-channel mechanism by reading just its own material channel.

## Results for two of the prepared phases

At $L=56$, $\omega=0.90$ the phase difference between preparations 0 and 1 is $-\pi/8$. The entries are the largest absolute differences over the five intensities. Both reference cases give zero, the unchanged primary hand after a full turn and the independent channels with density coupling alone.

| Preparation | Pitch 1/16 | Pitch 1/32 |
|---|---:|---:|
| Common wave, reciprocal | 0.00220657 | 0.00211615 |
| Single matter field, radial start | 0.00050206 | 0.00050391 |
| Single field, half radial start | 0.00024759 | 0.00024975 |
| Single field, no radial start | 0.00001883 | 0.00001647 |
| Single field, extended taper and original start | 0.00049024 | 0.00049210 |

For the original radial start, at 1/64 the contrast is 0.00050436 with the layer update and 0.00050465 with explicit leapfrog. Reversing the spatial arrangement or rotating the whole apparatus preserved the five readings within $10^{-9}$. The small signal without a start is important. A compact, sampled initial profile already differs from an exact isolated stationary solution. Attributing the entire contrast to the extra velocity would be incorrect.

## The cost of incomplete calibration

Use nearest templates under maximum absolute discrepancy among retained readings. The templates use the coarser 1/16 solutions at spacing 56 with sixteen different phases. For the 1/32 test at that spacing the first intensity alone identified **9 of 16** for the material wave and **12 of 16** for the common-wave device. The five readings identified **16 of 16** on each. Reusing the templates at spacings 52 and 60 misidentified **all four** zero and one trials on each mechanism. With the half start the original material templates also missed both trials at 56.

This distinguishes physical sensitivity from calibrated recognition. A deterministic detector can be sensitive to the transmitted phase but mistake a change of distance for a change of phase. The clocks so far were given an offset. [Letting one actually run first](age.md) removes that shortcut.
