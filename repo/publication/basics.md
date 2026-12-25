# Space, change, and the speed limit

## Hajduch’s five proposed dimensions

This diagram describes the [original proposal](https://github.com/s0m3body-github/relative-infinity-project/blob/a14245214ea902ef0c1e330ac873db9f09930732/foundations/five_dimensional_model/five_dimensional_process_model.md#the-idea-in-the-authors-voice). The [current formulation](../../foundations/five_dimensional_model/five_dimensional_process_model.md#current-research-statement) asks which quantities can be varied independently and which measured comparisons could establish their physical role.

![Three spatial directions locate an event. Computational capacity limits local change. Gravitational potential is measured from a reference.](figures/dimensions.svg)

Imagine a small region containing a clock. **Three spatial coordinates** locate it and its neighbours. The **computational** dimension describes the proposed capacity for physical change in that region. The fifth is **gravitational potential**, measured relative to a chosen reference in the stationary examples. The curve shows how a value varies with position. Its vertical axis measures potential, so there is no need to imagine a sheet pulled down by another gravitational field.

To turn the proposal into a prediction we must specify the initial state, what crosses each boundary, how the clock advances and how a signal reaches the receiver. The last two quantities in the diagram are hypotheses about local physics. A clock comparison alone cannot establish that they are independent dimensions. [See how one orbit supplies two measurements](../../gravity/orbits/s2_redshift/README.md)

## Space gives events a place

Lay a short ruler beside two marks at rest on a lab bench. Its graduations give their separation in the bench’s rest frame. For two distant mirrors, a spatial length requires a choice of simultaneous events on the mirrors’ paths and a spatial path joining those events.

One mirror can also carry a clock. Send a flash from that mirror, reflect it at the far mirror and read the same clock when the flash returns. Half the elapsed proper time multiplied by the vacuum speed of light, $c\,\Delta\tau/2$, defines the clock’s **radar distance** to the reflection event. For mirrors at rest in a flat, inertial lab this agrees with the straight ruler length. With relative motion, acceleration or a changing gravitational field the two procedures can give different answers. [Perlick’s radar construction](https://arxiv.org/abs/0708.0170)

LIGO compares light returning along two arms. The photodetector records interference determined by the phase difference where the beams recombine. For a weak plane gravitational wave, initially stationary, freely falling mirrors can keep fixed positions in transverse-traceless coordinates. In a local frame attached to the detector, nearby free mirrors have tidal relative acceleration. Both descriptions predict the same phase difference. [LIGO’s description of the measurement](https://ligo.org/gravitational-wave-science/) · [Rakhmanov’s calculation in both frames](https://arxiv.org/abs/gr-qc/0406009)

## A clock counts one change so we can measure another

Start a process and a reference clock at the same event. When the process ends, read the clock. If it counted 100 cycles, the process took 100 reference cycles. Calibrate that reference in seconds and you can report a duration or a rate. Two clocks that travel different paths can meet again and show different totals. Each total is a physical record carried by its clock.

General relativity predicts an ideal clock’s reading from the proper time along its path. Hajduch’s [original proposal](https://github.com/s0m3body-github/relative-infinity-project/blob/a14245214ea902ef0c1e330ac873db9f09930732/foundations/five_dimensional_model/five_dimensional_process_model.md#the-idea-in-the-authors-voice) goes further and asks whether physical laws can dispense with an independent time dimension. Counting cycles alone leaves that question open.

Now imagine changing the experiment. Two clocks agree at rest, and we send a pulse to one of them. The pulse may reveal a difference, but it can also change the clock’s subsequent motion. What would let us predict how the clock would have moved without the pulse? The answer depends on the preparation, the receiver and how accurately we need to predict the motion. [Current research statement](../../foundations/five_dimensional_model/five_dimensional_process_model.md#current-research-statement) · [Earlier introduction (PDF)](../../foundations/five_dimensional_model/Hajduch_in_Plain_Words.pdf)

## A reading in seconds can have a sign

Consider a light pulse crossing cold atoms. The atoms can store an excitation and emit light into the same beam as the incident wave. A second beam probes the cloud. The detector records a phase, and the experimenters sort those records according to whether the pulse got through. Interference can give the selected response a negative sign. A clock counting completed cycles continues to advance.

In the [worked example](../../quantum/energy_exchange/excitation_time/README.md), the same simulated 36 ns pulse gives +20.18 ns across all exits and −16.92 ns for transmission. These are weak-meter estimates. The measured observable is a ratio. [Follow the calculation from the local state to both readings](../../quantum/energy_exchange/excitation_time/methods.md)

## The same speed limit applies to light

In the relativistic description the project aims to recover, a local inertial observer uses calibrated rulers and clocks to determine how far an influence can travel during a given interval. The local light cone is the boundary of that reach. It tells us which events can influence each other. Light in vacuum travels on the boundary at speed $c$, which is 299,792,458 metres per second. The same causal limit applies to matter, light, and every other signal.

There is a simple way to see how this connects motion with a clock count. In flat spacetime, let an inertial lab assign an elapsed time $\Delta t$ and a constant speed $v$ to a moving clock. The elapsed time $\Delta\tau$ recorded by that clock obeys

$$
\left(\frac{v}{c}\right)^2 + \left(\frac{\Delta\tau}{\Delta t}\right)^2 = 1.
$$

At $4c/5$, the traveling clock accumulates $3/5$ as much elapsed time as the lab assigns to its journey. Light reaches the null boundary of the same geometry. The clocks at emission and detection supply the recorded counts. The equation comes from special relativity. Hajduch asks whether a shared capacity for physical change can account for it, and whether a single finite local law can enforce the same limit for every physical signal. [How we test a rule](how-we-test.md)

## What finite means

How much detail does a calculation need? Specify the observable, the measurement protocol and the allowed error. Then prove that the chosen finite representation meets that tolerance for every allowed reading. A more sensitive instrument may require a larger representation. [Finite approximations and error bounds](../../foundations/finite_math/relative_infinity_research_notes.md#12-how-much-detail-is-enough)

The physically necessary information can change with the measurement. Once an emitted dipole photon's polarization is known in a selected scattering bin, three bytes suffice to preserve each ideal binary analyzer probability to within 0.00340. Predicting that polarization from the incoming particles requires a collision calculation.

Finite elements already let us approximate continuum equations on a mesh. A bound on one clock reading tells us how coarse a calculation can be for that instrument. A physical size for an elementary cell or a common law for matter and gravity would require independent evidence. [The geometry and assumptions of the clock calculation](how-we-test.md#what-the-regge-clock-assumes)
