# Decide what to calibrate before choosing a score

[Overview](README.md) · [Device timing](../protocol.md#an-intervention-to-reserve-before-measurement) · [Bound](bound.md) · [Scan](survey.json) · [Enclosures and budgets](certificate.json)

## The order matters

1. **Check the physical boundary first.** Confirm a single admitted qubit and one pass per gate. Search for other modes, multiple traversals, trailed timing marks, correlated bright events, and retained references. Exercise the unused ports and record return power conditional on all settings, drive histories and admitted inputs. A failure to decode a label with one receiver gives no universal upper bound. An energy argument needs a justified input space, a common reduced channel and a uniform bound. Test both optical ports jointly, with and without a reference and with the phase shared or independently randomized.
2. **Choose the comparison before observing the experimental scores.** If the only setting dependence is exchange and the effective half-difference is bounded by 0.22, start with the three-term score. If the sign details can also escape, use the [more conservative calculation](energy.md). Where the source of noise and the whole returning field are characterized independently, compare the cost of fresh gates. Include uncertainty in calibration through worst-case bounds or separate error allocations. No allowances for unmeasured effects are built into the table.
3. **Keep the [three original arms](../../protocol.md#one-launch).** Commit the first result before the random arm and gates. Each of keep, overwrite and write has probability one third. In overwrite, replace the local mark by a fresh fair bit. In write, make the complementary measurement before the challenge and retain the two classical signs only. Give a blank to the switch in this arm. The lawful writer uses its stored signs, with no access to the private operation. A reader using an optical return in the write arm can change the forecast contrast. Record that contrast even if it fails.
4. Send the useful system through $n$ independently selected signed permutations with no intervening access. Keep the masked request and protected scoring copy. The analyst translates the **net** operation after answers are committed. Retain all heralds and a physical default on each missing answer. Protect the random draws and isolate both sites until commitment. The device never consults the preparation label, scoring record or event list.

## Forecast inputs

Use the previous Bell preparation with strength $\eta$, remote axes $(Z\pm X)/\sqrt2$ and a sharp late measurement. Keep the [32-address training](../../protocol.md), four hidden reversals, 360 probes per preparation with error probability $1/8$, and a fresh five-address vote on each action. Both votes use the same corrected addresses. For conditional vote reliability $r$ the earlier calibration gives $g=E[r]\simeq0.99986684$, $l=E[r^2]\simeq0.99973482$. Assume this preparation law conditional on the past, or use independently certified conditional bounds if a calibration is reused.

Each extra stage delivers with probability $\tau$ independently. A failed stage causes a fresh fair late answer, with the early answer still counted. Write $T=\tau^{n-1}$, $f=\sqrt{1-\eta^2}$ and use $v=0.99$ for visibility before extra losses. The models agree on

$$
(a,m,o)=gv(\eta,T,fT),\qquad S_{\rm late}=\sqrt2\,gvT(1+f).
$$

For distant sign noise, uniform background and two independently noisy local reports, respectively, use $h=l\eta T$ times $1,v,v^2$. The loss model applies to all arms. Overwrite halves the keep late mean and the prescribed classical writer gives zero translated mean. These are assumptions for the attainable budgets. The null proof permits arbitrary late processing within its own physical boundary.

## Scores, resolution and counted launches

Use $J=(1-d)a+bm+co+dh$. Retain the [earlier centered single-launch rule](../protocol.md#scoring-and-cost) with each chosen $b,c,d$ and the three [test products](../../protocol.md#a-decision-rule-valid-with-earlier-device-memory). For the first test map the null ceiling and forecast score linearly into the unit range of the centered score. For the other two use null $1/2$ and goals $1/2+S_{\rm late}/32$ and $1/2+S_{\rm late}/16$. Activation probabilities are $1/3,2/3,2/3$. For unit null $p$, forecast $q>p$ and activation probability $s$, the sufficient count is

$$
\left\lceil-\frac{\log(30\sqrt{300})}
{\log\left[1-s+s(\sqrt{pq}+\sqrt{(1-p)(1-q)})\right]}\right\rceil .
$$

Take the largest of the three. Keep threshold 300 and the 1% family false-alarm and 10% combined miss limits under the stated conditional hypotheses. Preselect one test design and its horizon. Post hoc selection across these examples would need a separate analysis.

The [planning survey](survey.py) uses 512 intervals and compares the two previous designs with 101 choices of $d/c$ on the plain coefficients, including the plain design. The compromise screening rule minimizes the distant-noise count among entries with the noisy-report count at most 100 million. Four illustrative settings were carried forward for [rational enclosure](certificate.py) and an [independent probability replay](review.py). All four use $\eta=0.8212,b=0.206,c=0.694776480$. The original matched design with different coefficients remains a control.

For these rows the return is an independent opposite-phase coherent state at every stage, with an ideal phase reference. The field only reports exchange. For the indicated values of $\mu$, bound $p=(1-e^{-2\mu})/2$ by its order 16 and 17 alternating sums. In each complementary sector bound $p^j(1-p)^{n-j}$ upward by using the upper endpoint for $p$ and the lower endpoint in $1-p$. Both $2\sqrt{ab}$ and $4ab/(a+b)$ are monotone in the two masses. The rational bounds apply to the ceilings. Counts use floating-point evaluation with an independent 60-digit decimal check of their final logarithms.

| $\mu$ | Stages | Added transmission $\tau$ | $d/c$ | Safe ceiling | Distant noise | Background | Noisy reports |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 1 | — | 0 | 1.40438796 | 33,401,906 | 33,401,906 | 33,401,906 |
| 0.01 | 3 | 0.999 | 1 | 1.40495619 | 8,347,168 | 134,459,762 | No gap |
| 0.01 | 5 | 0.9999 | 0.35 | 1.40439446 | 14,699,790 | 30,624,256 | 97,198,322 |
| 0.001 | 1 | — | 0.30 | 1.40497613 | 18,146,105 | 35,742,938 | 99,036,777 |

For the three-stage matched example with distant noise, the forecast score is 1.41254029. The two control requirements are 3,963 and 971 launches. The main comparison dominates. With $\tau=0.995$ that same design has no certified gap. Keeping $\tau=0.999$ and replacing each coherent pulse by a classical tag of equal distance changes the best count for $d=c$ on this grid to 12,362,886 at four stages. The location of the loss and the state returning to the reader matter.

These are prospective experimental costs. No measured trigger rate, switch fidelity, phase isolation or efficiency for this proposed apparatus is available. The [observed phase data](optics.md) are a different experiment.
