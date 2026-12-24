#set document(title:"What does a clock excitation weigh?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:20mm,top:18mm,bottom:18mm),numbering:"1")
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#243642"))
#set par(leading:.60em,spacing:.72em)
#let teal=rgb("#145b6c")
#let title(body)=block(above:6pt,below:13pt,text(size:26pt,weight:"bold",body))
#let sub(body)=block(above:11pt,below:9pt,text(size:16pt,weight:"bold",body))
#let label(body)=text(font:"DejaVu Sans",size:9pt,fill:teal,weight:"bold",body)
#let note(body)=block(inset:10pt,fill:rgb("#edf4f5"),body)
#let src(url,body)=link(url,text(fill:teal,body))
#let zhang=src("https://doi.org/10.1088/0256-307X/37/4/043701")[Zhang et al., Eq. 1 and Table 1.]
#let gps=src("https://doi.org/10.1016/j.heliyon.2023.e13178")[Fathollahi et al., Eqs. 2–4 and Tables 1–2.]
#label[RELATIVE INFINITY PROJECT · NOVEMBER 2026]
#title[What does a clock excitation weigh?]
A rubidium-87 atom can serve as a clock because its two ground-state hyperfine levels have a reproducible energy difference. The same atom can fall while prepared in either level. How much could a change in the local clock rate affect that fall? A finite energy balance lets us put two published measurements on the same scale. It uses no adjustable coupling from the retired solar electromagnetic model.

#sub[Four events in a stationary field]
Let $D = E_e-E_g = h nu$ be the local energy of the excitation. At each site, a stationary redshift factor $f$ converts a local energy $E$ to the energy $f E$ relative to a common stationary reference. Raise the atom slowly between low and high sites, preserving its state. Compare the work with the energies exchanged when the atom changes state at either site.

#let state(body)=box(inset:7pt,stroke:.65pt+teal,radius:3pt,body)
#align(center)[#grid(columns:(1fr,auto,1fr),gutter:5pt,align:center,
state([Upper state · low site]),[→ lift in upper state →],state([Upper state · high site]),
[↑ excite locally],[],[↓ release energy locally],
state([Lower state · low site]),[← return in lower state ←],state([Lower state · high site]))]
#align(center)[$ W_e - W_g = f_H D_H - f_L D_L $.]
Here $W$ is the work supplied for lifting in the indicated state. The four endpoint energies give the identity exactly. Dividing the work by the corresponding inertia matters. Even an ordinary clock with a fixed local gap takes more work to lift in its upper state. Both states then fall with the same acceleration. The link between redshift and free fall under energy conservation is well established. #src("https://doi.org/10.1103/PhysRevD.11.245")[Nordtvedt (1975).]

#sub[What an equal fall would imply]
Write $R_s = V_s(H)/V_s(L)$ for a state's ratio of reference energies, with $V_s = f E_s$. Define the corresponding ratio $R_D$ for the gap. Then
$ R_e - R_g = frac(D_L,E_e(L)) (R_D - R_g). $
If every state has the same normalized work along an edge, every local state energy scales by the same factor. Every ratio of gaps is preserved. A changed ratio of gaps therefore requires some state dependence of normalized work within this model. The small factor $D_L/E_e(L)$ controls how precisely a free-fall comparison can detect it.

#sub[The remaining freedom in a two-state atom]
For rubidium, the local spin interaction has strength $A$ and the scalar part of the rest energy is $C$. In the two clock states the energies are $C - 5A/4$ and $C + 3A/4$. Spectroscopy measures the gap $2A$. The ground-state weight depends also on how $C$ changes. A proposal in which only the upper state responds to gravity must explain physically why $C - 5A/4$ stays fixed.

#pagebreak()
#label[TERRESTRIAL EVIDENCE]
#title[Two measurements of the same transition]
Zhang and colleagues alternated rubidium-87 atoms between $F=1$ and $F=2$, both with $m_F=0$, and used the same Bragg beams to measure their accelerations. Subtracting the measured quadratic Zeeman bias changes the signed result from −1.2 to +0.9 in units of $10^(-10)$. The four uncertainty contributions sum in quadrature to 2.655 in those units. #zhang

Fathollahi and colleagues used 6,640 clock-days from three GPS Block IIF rubidium clocks. They fitted clock correction changes against orbital radius and modeled orbital, magnetic and thermal systematics. Residual orbit errors limit the interpretation. This study uses the published summaries from both experiments. #gps

#align(center)[#table(columns:(2.12fr,1.27fr),inset:6pt,stroke:.4pt+rgb("#b7c6cb"),
[*Observable*],[*Published value*],
[Earth free fall, lower minus upper state divided by mean acceleration],[$(0.9 plus.minus 2.7) times 10^(-10)$],
[Orbital redshift deviation, three clocks combined],[$(0.23 plus.minus 1.34) times 10^(-3)$],
[Excitation fraction of the atomic rest energy, calculated from recoil and frequency],[$3.49 times 10^(-16)$])]
The fractional excitation energy $r$ follows from $(h/m)nu/c^2$. The frequency comes from the BIPM adjustment and the inertial calibration from a rubidium recoil measurement. #src("https://www.bipm.org/documents/20126/288515266/87Rb_6.835GHz_2025/011eeef3-7afe-166f-8962-5003978dd25e")[BIPM frequency record.] #src("https://doi.org/10.1038/s41586-020-2964-7")[Morel et al.]

#sub[How sensitive was the fall?]
Let $k$ and $b_g$ be the logarithmic slopes of the local gap and ground rest energy with respect to $f$. For conservative release and inertial mass $E/c^2$, define $B = (k-b_g)/(1+b_g)$. The lower-minus-upper acceleration ratio is $eta = frac(-2r B, 2 + r B)$. The laboratory result allows approximately $-1.77 times 10^6 < B < 1.26 times 10^6$ using 1.96 published standard errors. #src("https://doi.org/10.1088/2058-9565/ad9e2e")[Related weak-field relation, Roura, Appendix G.]

If the ground state follows the calibrated Earth field and the same gap response extends from the ground to orbit, the GPS result corresponds to an acceleration difference of order $10^(-18)$ of gravity or less. The authors' stationary normalization gives $1.0 times 10^(-18)$. Allowing for the equal leading potential and velocity contributions on an eccentric Kepler orbit gives $2.0 times 10^(-18)$ when only the potential response changes. These are conditional scales from the same orbital fit.

#note[For Hajduch, the open physical question is what sets the field dependence of the spin interaction and the whole atom's rest energy. Finite transport connects them. The present measurements are consistent with universal redshift and free fall.]
