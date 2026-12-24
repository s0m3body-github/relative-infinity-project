#set document(title:"Would a solar clock coupling change how matter falls?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:21mm,top:18mm,bottom:18mm),numbering:"1")
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#233642"))
#set par(leading:.58em,spacing:.80em)
#let teal=rgb("#196177")
#let title(body)=block(above:5pt,below:11pt,text(size:25pt,weight:"bold",body))
#let sub(body)=block(above:13pt,below:12pt,text(size:15pt,weight:"bold",body))
#let label(body)=text(font:"DejaVu Sans",size:9pt,fill:teal,weight:"bold",body)
#let note(body)=block(inset:10pt,fill:rgb("#edf4f5"),body)
#let source(url,body)=link(url,text(fill:teal,body))
#let ross=source("https://arxiv.org/pdf/2602.02815")[Ross et al., Eqs. 1–3 and Fig. 3 (2026).]
#let charge=source("https://arxiv.org/pdf/1007.2792")[Damour and Donoghue, Eqs. 65–69 and 76 (2010).]
#let archive=source("https://github.com/EotWash/EP-Analysis-Sun/tree/1e103b78b5c3f2d948a30da4f1e7301c6b6f83f5")[Eöt-Wash data and analysis.]
#label[RELATIVE INFINITY PROJECT · NOVEMBER 2026]
#title[Would a solar clock coupling change how matter falls?]
The Hajduch ytterbium study tested a proposed change in electromagnetic strength as Earth moves through the Sun’s gravitational field. If the same change reaches ordinary neutral matter, it changes how much energy is bound in each material. Moving a body then changes its rest energy. Beryllium and aluminum have different binding energies, so a balance can test this possibility without comparing atomic clock frequencies.

#note[The proposed bulk coupling gives *29.85 fm/s²* of differential acceleration at Earth’s mean solar distance. The Seattle torsion balance measured *0.66 ± 0.61 fm/s²*. An independent fit to the released turntable torques gives *0.62 ± 1.01 fm/s²* for the predicted distance dependence. A femtometre is $10^(-15)$ metre.]

#sub[A different apparatus and observable]
Ross and colleagues suspended four beryllium and four aluminum bodies on a rotating torsion pendulum. The twist, recorded against turntable phase, measures a differential force along the horizontal projection of the solar direction. The perpendicular component provides a control. The campaign ran from July 2024 to July 2025 and included physical reversals of the pendulum. General relativity gives equal solar accelerations for ideal test bodies. #ross

#image("solar_test.svg",width:100%)
#text(size:9.5pt)[The left panel shows 90 two-day measurements recovered from the authors’ vector figure. The right panel compares the signed Be-minus-Al prediction (inward positive) with the experimental in-phase convention. The conclusion uses magnitudes and is insensitive to an overall polarity reversal. The published fit uses a constant amplitude. The independent fit and model use 1 au as reference. Error bars are nominal 95% intervals.]

#sub[What the result rules out]
The discrepancy applies when the proposed solar law changes the fine-structure constant throughout unscreened matter, other couplings stay fixed, and a gradient in rest energy produces a force. A universal change in the local count of processes can give both a constant clock ratio and composition-independent acceleration.

#pagebreak()
#label[THE DERIVATION]
#title[From a finite charge cell to mechanical work]
Fix the local cell size and the elementary charge. In the ytterbium construction the electric and magnetic energy coefficients receive relative weights $h$ and $1/h$. Opposite charges on the two diagonally opposed sites of a square have zero net charge. Splitting the unit flux equally between the paths gives a minimum electric energy $h/2$ in normalized units. Transporting that square between two settings changes its electric contribution by $(h_1-h_0)/2$.

For a finite material Hamiltonian with ground energies $E_0$ and $E_1$, the variational principle at its two endpoints gives
$ ⟨ Delta H ⟩_1 <= E_1 - E_0 <= ⟨ Delta H ⟩_0. $
For a smooth nondegenerate state and field terms $h H_E + H_B/h$, differentiation with respect to $ln h$ gives the expectation of $h H_E - H_B/h$. To apply this to real matter one needs the response of its entire rest energy. We use the external atomic-mass estimate on page 3.

#sub[A stationary redshift defines the solar field]
In the isolated spherical exterior take $u=frac(G M_(sun),r c^2)$ in isotropic radius and $f=(1-u/2)/(1+u/2)$. The proposed $h=f S=1-u^2/4$ can be written
$ h = (4f)/(1+f)^2, quad (dif ln h)/(dif ln f) = (1-f)/(1+f) = u/2. $
The stationary redshift $f$ is normalized at infinity. This expression gives the same value when the radial coordinate is relabeled. Extending the prescription to nonstationary fields or several sources is a separate physical task.

#sub[Two endpoint energies fix the work]
At each endpoint assign the body an energy $f m_A c^2$ relative to infinity, where $m_A$ is its local inertial mass. Assume conservative transport and release at low speed. Using endpoint arithmetic means, the work released on an inward edge is exactly
$ W_A = - c^2 (overline(m_A) Delta f + overline(f) Delta m_A). $
The first term is the common gravitational work. The second is the material response. Define $Q_A = frac(dif ln m_A, dif ln alpha)$, with $alpha/alpha_(infinity)=h$. For a locally affine mass response about the edge midpoint the work ratio is
$ frac(W_A,W_("common",A))=1+Q_A G, quad G = frac(overline(f),overline(h)) frac(Delta h,Delta f). $
The secant is rational for every pair of exterior nodes. Its local gain is $G=u/2$.

Dividing the Be-minus-Al acceleration by their mean at release gives
$ eta = frac((Q_"Be"-Q_"Al")G, 1+(Q_"Be"+Q_"Al")G/2). $
The acceleration difference is the ordinary solar acceleration times $(Q_"Be"-Q_"Al")G$. It scales as $r^(-3)$ to leading order.

#pagebreak()
#label[MEASURED COMPARISON]
#title[How large a signal did the balance allow?]
We use the published semiempirical electromagnetic response of nucleon masses and nuclear Coulomb binding. With the atomic mass prefactor set to unity, it gives $Q_"Be"=0.0007180$ for beryllium-9 and $Q_"Al"=0.0017378$ for aluminum-27. Combined with the solar gain at 1 au, this yields $eta=-5.03 times 10^(-12)$. Atomic composition and binding response are external inputs. The finite arithmetic encloses this calculation at those inputs. #charge

#align(center)[#table(columns:(2.1fr,1.1fr),inset:5pt,stroke:.4pt+rgb("#becbcf"),
[*Observable or prediction*],[*Value*],
[Published solar acceleration difference],[+0.66 ± 0.61 fm/s²],
[Recovered solar component, 90 points],[+0.665 ± 0.614 fm/s²],
[Recovered perpendicular component],[+0.119 ± 0.593 fm/s²],
[Independent torque fit, $r^(-3)$ shape],[+0.62 ± 1.01 fm/s²],
[Bulk coupling, Be minus Al at 1 au],[−29.85 fm/s²])]

The magnitude is 24 times the authors’ quoted 95% limit of $2.1 times 10^(-13)$ on $eta$. A conservative calculation takes the larger absolute endpoint of the signed measurement plus or minus 1.96 standard errors. Its 1.86 fm/s² allowance is exceeded by a factor of 16. These factors compare amplitudes with bounds.

The independent fit starts from 3,060 released torque fits in 25 runs. We retain 2,240 after the misfit cut. We fit the two solar projections with run-specific offsets and drifts and uncertainty clustered by run. The approximate 95% interval at 1 au is $[−1.47,+2.71]$ fm/s². Applying additional percentile cuts gives $+0.49 ± 0.89$ fm/s². These analyses reuse the same Seattle observations. The publicly archived inputs start after the optical readout has been fit and calibrated. #archive

#sub[What the clock calculation leaves free]
A clock measures a difference of levels. Adding the same field-dependent energy to every level of a body preserves that difference and changes the transport work. Conversely, a finite spectrum can have fixed ground-state rest energy and field-dependent excited gaps. Such a model needs its own rule for how the field selects those energies. The Seattle measurement strongly disfavors the universal electromagnetic binding interpretation of the proposed clock law. It supplies no unique dynamics for a readout-only alternative.

#note[If both experiments respond solely to the same slowly varying solar $alpha$ in bulk matter, the reported free-fall limit allows roughly $2.4 times 10^(-19)$ in annual fractional E3/E2 semiamplitude. The conservative endpoint gives $3.5 times 10^(-19)$. The clock law proposed $5.66 times 10^(-18)$.]
