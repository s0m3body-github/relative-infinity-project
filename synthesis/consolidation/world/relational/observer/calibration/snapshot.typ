#import "manuscript.typ": ink, teal, grey, lab, hairline, claim, note, sub, tab, code
#set document(title:"When Waiting Hides a Distinction", author:"Relative Infinity research programme")
#set page(paper:"a4",margin:(x:23mm,top:21mm,bottom:22mm),
  header:context [#lab("RELATIVE INFINITY™") #h(1fr) #text(size:9pt,fill:grey)[Physical resources of prediction  /  Review supplement]],
  footer:context [#hairline()#v(2pt)#text(8.7pt,fill:grey)[25 December 2026    /    Technical supplement for independent review]#h(1fr)#counter(page).display("1 / 1",both:true)])
#set text(font:"Libertinus Serif",size:11.2pt,fill:ink,lang:"en")
#set par(justify:true,leading:.6em,spacing:.80em)
#let head(s) = block(above:4pt,below:10pt)[#text(20pt,weight:"bold",s)]
#text(size:26pt,weight:"bold")[When Waiting Hides a Distinction]
#v(2pt)
#text(size:15pt,fill:teal)[Velocity snapshots, retained histories and device calibration]
#note[Companion to #emph[How Much Calibration Information Can Waiting Replace?] · Main text unchanged. We use its section numbers and continue to assume passive access to the stated record.]
#hairline()
Consider one manufactured bank. At time ten after contact entry its 352 velocities distinguish all 353 possible gains despite bounded readout error. Four time units later three preparations have identical velocities at every station. Their future answers differ. This is a loss of accessibility through one channel. Positions, memory or a retained earlier reading can still carry information.

#sub("1   A counterexample on one fixed instrument")
Use the catalogue and reader of Sections 1–3 at $Q=1024$. The common sample has error at most $delta=9/1999838$ and every velocity has independent error at most 0.1. Station $j$ separates ranks $j-1$ and $j$, numbering gains from zero. Move midpoint 173 down and 174 up by five parts per million of unit gain. Keep the others nominal. The table gives noiseless velocities at ten and the ordered answers for STOP at 1,262 and 1,280 writes.
#tab((.65fr,1.3fr,1.2fr,1.3fr,1.3fr,1.1fr),
[Rank],[True gain],[Sample],[173],[174],[Answers],
[172],[972/973],[$w+delta$],[0.413531],[0],[1, 1],
[173],[990/991],[$w$],[0.767018],[0.052749],[0, 1],
[174],[1008/1009],[$w-delta$],[0.815739],[0.390894],[0, 0])
The inward endpoint gap at every cut exceeds 0.26227 at ten. By fourteen all three samples have exited on the same side of each of the 352 settings. Passage gives zero and reflection gives the actual driver speed. Thus equality from fourteen onward is exact. The two displayed coordinates have become approximately 0.815739 and zero for all three cases.

#claim("THE NUMBER OF EXTRA GAIN SYMBOLS")[
#tab((3.7fr,.8fr,.8fr,.8fr,.8fr),[Decoder contract],[$T=10$],[12],[14],[20],
[Fixed example, settings known],[1],[1],[3],[3],
[Worst installed bank, settings known],[1],[1],[3],[3],
[One decoder, settings unknown],[2],[2],[3],[3])
One symbol costs zero bits. Three symbols cost two fixed-length bits. The table uses a fresh snapshot at each deadline. The helper sees the gain alone. The unknown settings lie independently within 5 ppm and are fixed throughout a trial.]
The identical late triple requires at least three distinguishable stored alternatives if only memory and late velocities remain. On this known bank, decode the rank at ten and keep its residue modulo three. Section 2 below shows why that suffices across the entire catalogue at fourteen. Physical implementation and disturbance are separate questions.
#pagebreak()
#head("2   Certifying the minima and the five bits")
#sub("How to bound a continuous interval of settings")
Write $V(s,h,T)=v(h) F(lambda(h)T,A(s)/A(h))$ with the free continuation after exit. Here $h$ is the actual setting and $s$ the sample. Section 6 proves order in the second argument of $F$. Its time derivative in scaled units has magnitude at most $m/4<1/2$. In the operating range $v<1$, $|v'|<1$ and $|lambda'|<2$. Thus at fixed time, for low and high samples $a<b$ and settings independently in $[l,r]$, the high minus low velocity is bounded below by
$ V(b,r,T)-V(a,l,T)-2(1+T)(r-l). $
This allows the prefactor and scaled time to move adversely, using order only for the ratio. At ten and twelve, splitting each 10 ppm interval into 16 cells yields adjacent gaps above 0.24847 and 0.20245 for a known device. The true common setting lies in one such cell. With the full intervals, the best intervening cut for every pair two ranks apart gives gaps above 0.3847 and 0.3348. At fourteen and twenty the corresponding test three ranks apart gives more than 0.8. Order handles wider pairs. Rank parity or rank modulo three therefore gives the required upper bounds. The triple and the two-world construction on the next page give the lower bounds.

#sub("A permanent device label at twelve")
Forbid the gain message. Before seeing any sample a manufacturer sends a label depending only on the installed settings. Survey each of the following five offsets and keep the sign. Magnitudes in the last row will serve as a separate lower-bound construction.
#tab((2.3fr,1fr,1fr,1fr,1fr,1fr),[Station],[172],[173],[174],[177],[178],
[Adverse magnitude, ppm],[5],[4.8],[4.5],[4.5],[4.9])
A survey accurate to 2.5 ppm leaves intervals $[-5,2.5]$ or $[-2.5,5]$ ppm according to the reported sign. Either sign handles zero. Use the full range elsewhere. All adjacent gaps exceed 0.20125 by the interval test. Since $|dot(V)|<=pi A(s)/2<0.28$, independent read-time errors of 0.002 can shrink the gap by at most 0.00112. The guaranteed gap still exceeds 0.20013.

Choose every sign pattern at the displayed magnitudes with all other settings nominal. For each of the 496 pairs orient a differing station $j$ negative then positive. Use rank $j-1$ at its upper sample and rank $j$ at its lower sample. The sup distance between full velocity vectors is below 0.16172 in every pair. A common measured record exists, so all 32 labels are necessary even with exact surveying. Five bits suffice and are necessary.

#note[At 4 ppm survey error even the full survey can agree. Actual offsets −5 and +3 at 174 can both report −1. Other offsets are zero. The inward samples of ranks 173 and 174 give vector distance below 0.19374. All five-bit claims here apply to the stated task at twelve.]

#pagebreak()
#head("3   What changes when the observer can remember?")
Let $S_"snap"(T)$ allow one noisy velocity vector at $T$ and $S_"hist"(T)$ allow the whole noisy path through $T$. Errors fill the closed interval $[-0.1,0.1]$ in each coordinate at each time. Threshold settings and the sample are fixed along each path. Earlier access is passive and retention free in the latter definition. Ignoring future readings proves $S_"hist"$ cannot increase with the deadline. No such restriction applies to $S_"snap"$.

#claim("THE FINITE INSTRUMENT")[
For the 5 ppm family, one decoder over unknown banks needs exactly two extra gain symbols for every history deadline $T>=10$. A decoder informed of the installed settings needs one symbol. The history includes the time-ten snapshot. A known apparatus can always retain its result, while rank parity suffices on an unknown one. The lower bound below applies even to a history of unlimited duration.]

#sub("A construction with one critical station")
Take $g_*$ to be midpoint 174. Choose the closest inward samples $s_-=g_*-delta$ and $s_+=g_*+delta$ from ranks 173 and 174. In the two worlds respectively multiply every nominal speed by $c_±=v(s_±)/v(g_*)$. Prepare positions to retain the common entry time. A setting $h$ with $v(h)=c_± v(g)$ exists inside every 5 ppm tolerance interval. Indeed $0.8<v<0.84$ and $0.73<v'<0.75$ on $[0.98,1.02]$. Thus $|c_±-1|<4.23 times 10^(-6)=epsilon$, and the required shift is below $0.84 epsilon / 0.73$.

The ratio $m$ in both worlds is $A(g_*)/A(g)$ at each station. With $V_0$ the nominal curve for sample $g_*$,
$ V_±(t)=c_± V_0(c_± t). $
The identity includes the free branch. Up to time 21, use $|V_0|<1$ and $|dot(V)_0|<1$ to bound the absolute difference by $2 epsilon(1+21(1+epsilon))<0.00019$. The integer exit checks put all 351 noncritical base curves on free branches by scaled time 20. Thus after 21 only their prefactors differ.

At the remaining station $V_0(t)=v(g_*)[1-"sech"(u)]/2$, $u=lambda(g_*)t$. The bound $u "sech"(u)<=1$ gives $|t V_0'(t)|<=1/2$. Consequently $|partial_c(c V_0(c t))|<=2$ at every time. The same 0.00019 ceiling therefore holds forever on the entire record. Its pointwise midpoint is compatible with both inputs.

#note[This obstruction uses two different allowed instruments. No contradiction with the fixed-device result follows. A survey, exact positions, a constrained noise trajectory or the ability to drive the instrument can change the channel.]

#pagebreak()
#head("4   Two extensions to challenge")
#sub("A full-history version of Theorem 2")
For the uniform decoder and also in the worst case over characterized banks, the proposed result under the same radii, independent setting ranges and fixed positive velocity noise is
$ S_"hist"(Q,T,delta,rho)=Theta(1+Q^2 (delta+rho+exp(-lambda_0 T))). $
Use just the last snapshot for the upper bound. Common samples in Section 4 produce identical paths on a single bank. The sensitivity bound for the slow cluster in Section 5 is increasing with time, so one coordinatewise midrange path works through $T$. The remaining issue is the manufacturing obstruction because those earlier calculations relied on completed exits.

For $rho>0$ partition the gain interval into pieces of length at most $a rho$ with fixed $0<a<=1/2$. Some piece contains $Omega(a Q^2 rho)$ catalogue gains. Use exact samples. At each station install the farther of $g$ and $g+rho$ from the midpoint of the piece. Its nearest distance $d$ to the piece is at least $rho/4$, its farthest at most $d+a rho<=3d$. In particular every sample lies on the same side of this setting $h$.

Every exit here occurs by $lambda(h)^(-1) ln(1/d)+C$. The sensitivity exponent on the piece is at most $lambda(h)+C' d$ by smoothness and the upper distance bound. Until the last exit Section 4 bounds this coordinate's diameter by
$ C_1 a rho exp(Lambda t) <= C_2 a rho / d exp(C_3 d ln(1/d)) <= C_4 a . $
All constants are uniform in the indicated ranges. After the last exit the diameter is zero. Choose $a$ small enough to leave the full diameter below 0.2. A common measured history then exists for the entire cluster on that one manufactured instrument. This proves the missing order. As with the snapshot result, the proof depends on the sup norm over probes.

#sub("Exact snapshot alphabets for unknown settings")
At a fixed sample the possible record is a box. Continuity fills each station's interval, independent settings allow all combinations and observation errors enlarge the box. Its lower and upper endpoints are nondecreasing in the sample by Section 6. Write $L_j$ for noiseless component minima at the smallest sample of rank $j$ and $U_i$ for maxima at the largest sample of rank $i$. For disjoint bands $i<j$, a common record exists exactly when $max_k (L_(j,k)-U_(i,k))<=0.2$. The two inward boxes intersect, and a point in the intersection works at every intermediate sample by order. Overlapping sample bands permit a common sample. Thus the largest common consecutive block again gives the exact alphabet by the residue code. This box argument applies at a single time. Settings cannot be retuned pointwise to manufacture a common path.

#note[The reviewer-supplied analysis credits OpenAI ChatGPT. OpenAI Codex assisted with the project checks, derivations and drafting. This supplement awaits independent human review. See the accompanying checklist for verification and scope.]
