#set document(title:"A clock forecast from a measured drive material",author:"Relative Infinity Project",date:datetime(year:2026,month:12,day:3))
#set page(paper:"a4",margin:(x:19mm,top:17mm,bottom:18mm),footer:context text(size:8.5pt,fill:rgb("#4d5b66"))[Relative Infinity Project #h(1fr) 3 December 2026])
#set text(font:"Libertinus Serif",size:11pt)
#set par(leading:.5em)
#show heading.where(level:1):it=>block(below:7pt,text(font:"Noto Sans",size:22pt,weight:"bold",it.body))
#show heading.where(level:2):it=>block(above:6pt,below:3pt,text(font:"Noto Sans",size:12.5pt,weight:"bold",fill:rgb("#345b85"),it.body))
= A clock forecast from a measured drive material
A flash leaves a freely falling clock and returns from a mirror. During the flight two light pulses give opposite kicks to two masses. Between the source and each mass sits a graphene sheet. Its measured transparency fixes how much energy passes, how much stays in the drive, and how much returns to the centre under a specified optical law.

== How much stays in each sheet?
Nair and colleagues measured 97.7% transmission averaged over a visible band, with an accuracy of 0.1 percentage point. Their reported reflectance is below 0.1%. At normal incidence a passive resistive sheet gives a nominal 2.2866% of incident energy absorbed and 0.01338% reflected. If $E$ reaches each outer mass, each sheet retains $0.0234045 E$. The same calibration gives a sheet conductance of 62.13 μS. Mak and colleagues obtained 61 ± 6 μS on different samples in the near infrared.

== One frozen prediction for a new pulse
Keep the same empty arm, 633 nm carrier, total energy and start and stop times. The original pulse has a symmetric power envelope. The second pulse peaks later. The returning clock reads the linear retarded gravity of the source, both sheets, both end masses and all the light in flight.

#table(columns:(2.2fr,1.05fr,1.7fr),inset:4pt,stroke:.4pt+rgb("#aebdc9"),
[*Proper return time*],[*Coefficient*],[*Allowed range*],
[Original pulse minus drive off],[−0.20090722],[−0.201172 to −0.200698],
[Later-peaking pulse minus drive off],[*−0.17337379*],[*−0.173601 to −0.173191*],
[Later-peaking minus original],[+0.02753343],[+0.0275067 to +0.0275706],)
Multiply each coefficient by $G E / c^5$ for seconds. A negative sign means an earlier return. With transparent sheets the pulse change alone gives +0.02697333 in the same units. The sheets and their extra incident light add +0.00056010 to this difference. The ranges use the same transmission and reflectance in both runs. At $E/(m c^2) <= 10^(-12)$ finite recoil contributes less than $3.283 times 10^(-10)$ to either coefficient.

#image("results/drive.png",width:100%)

At the second pulse’s midpoint the previously proposed transfer proportional to launch power would need $0.05970 E$ in each sheet. At most $0.003281 E$ per side could have stayed at the sheet, even counting all reflected light as available. That response would require another supply of energy.

Halfway through local illumination the sheet and frame should hold *13.34% of the independently measured full optical deposit* for the later pulse and *50%* for the symmetric pulse. An absolute heat measurement tests these fractions. For a 3 cm empty arm, heat need stay in the compact sheet and its frame for at most 65.3 ps to affect this return. The forecast assumes prompt weak optical scattering, confinement of the absorbed energy, and freely moving compact bodies in linear gravity. Optical measurements fix the drive input. The gravitational readout awaits measurement and is shared with linearized GR for this material source.

#text(size:9pt)[#link("https://doi.org/10.1126/science.1156965")[Nair et al., Science 320 (2008)] · #link("https://doi.org/10.1103/PhysRevLett.101.196405")[Mak et al., Physical Review Letters 101 (2008)]. The frozen protocol, derivation and code accompany this note in #raw("driven/absorbing_drive/").]
