# What a receiver measured

[Overview](README.md) · [Data](bina.csv) · [Protocol and source digest](receiver-plan.md) · [Code](receiver.py) · [Results](receiver.json)

## A concrete reference measurement

Bina, Allevi, Bondani and Olivares [measured optical phase with a binary coherent-state receiver](https://arxiv.org/pdf/1408.0228v1#page=4). A 523 nm pulsed interferometer and hybrid detector provided photon numbers. Figures 5 and 6 give phase estimates and posterior standard deviations from 4,000 observations for threshold and photon-count reductions. The experiment selected records to impose angular noise. Treat reductions from a panel as dependent. Keep their nominal amplitudes $a=1.12,b=0.79$ at detection and the approximate set points. The phase reference is an actual physical input to the receiver.

We use the authors' equation (2) and their uniform phase spread, with all angles in radians. For each sign, mix a Poisson count with mean

$$
\lambda_\pm=a^2+b^2\pm 2ab\cos(\phi+\theta)
$$

over uniform $\theta$ in $[-\gamma/2,\gamma/2]$. Average the two sign distributions equally to obtain $p_k(\phi)$. For the threshold reader retain just zero versus positive counts. The local large-sample width is $[4000\sum_k (p_k')^2/p_k]^{-1/2}$ at the nominal phase. No parameter was adjusted to the widths. The signed differences below are reported minus nominal for phase and reported minus local theory for width. Approximate set points and posterior widths do not give independent experimental error bars on these differences.

| Fig. | Nominal $\phi$ | Spread $\gamma$ | Readout | Reported phase ± width | Phase difference | Local width | Width difference |
|---|---:|---:|---|---:|---:|---:|---:|
| 5 top | 0.25 | 0 | Threshold | 0.230 ± 0.054 | −0.0200 | 0.04364 | +0.01036 |
| 5 top | 0.25 | 0 | Count | 0.251 ± 0.027 | +0.0010 | 0.02646 | +0.00054 |
| 5 bottom | 0.25 | $\pi/4$ | Threshold | 0.174 ± 0.072 | −0.0760 | 0.05107 | +0.02093 |
| 5 bottom | 0.25 | $\pi/4$ | Count | 0.223 ± 0.040 | −0.0270 | 0.03295 | +0.00705 |
| 6 top | $\pi/4$ | 0 | Threshold | 0.746 ± 0.023 | −0.0394 | 0.02336 | −0.00036 |
| 6 top | $\pi/4$ | 0 | Count | 0.785 ± 0.017 | −0.0004 | 0.01705 | −0.00005 |
| 6 bottom | $\pi/4$ | $\pi/2$ | Threshold | 0.766 ± 0.037 | −0.0194 | 0.03681 | +0.00019 |
| 6 bottom | $\pi/4$ | $\pi/2$ | Count | 0.789 ± 0.027 | +0.0036 | 0.02695 | +0.00005 |

The largest discrepancy in the local width is the noisy low-phase threshold case. It is also a case where posterior shape and the finite sample matter.

## Can one integer account for both numbers?

Suppose the threshold reader saw $k$ zeros. Under a flat prior on the identifiable branch $0\le\phi\le\pi/2$, its posterior density is proportional to $p_0(\phi)^k(1-p_0(\phi))^{4000-k}$. For the stated angular windows $p_0$ decreases on this branch. Before averaging it is a constant times $\cosh(2ab\cos\phi)$. The difference of the two ends of the averaging window has the same sign as the difference of the squared cosines, $-\sin(2\phi)\sin(\gamma)$. The posterior mean therefore decreases with $k$ by the likelihood ratio ordering. Search integer counts matching the rounded phase mean, then check the width separately to 0.0005.

| Fig. | Inferred zeros | Recomputed mean | Recomputed width | Amplitude settings matching both, out of 9 |
|---|---:|---:|---:|---:|
| 5 top | 1,756 | 0.230041 | 0.053770 | 4 |
| 5 bottom | 1,717 | 0.173854 | 0.072304 | 3 |
| 6 top | 1,204 | 0.746231 | 0.023322 | 7 |
| 6 bottom | 1,207 | 0.765692 | 0.037172 | 7 |

Each printed mean selects one integer at the printed amplitudes. All four corresponding posterior widths round to the published values. The last column changes either amplitude independently by $-0.005,0,+0.005$ and repeats the inversion. Only the central pair was supplied as input. The counts are inferred under these conventions. No raw count logs were released with this calculation. A posterior inversion using the same data supplies no independent confirmation of the model.

The [replay](review.json) preserves the two midpoint failures. With Gaussian panels the largest change from 128 to 256 angular nodes against the numerical comparison was below $2.2\times10^{-15}$. The count distributions for the local information check extend through 56 with a normalization check. The threshold inversion uses the exact zero probability, with no count truncation.

## What this tells us about a returning field

At the four nominal settings the model's total variation distances between the two signs are respectively 0.8213, 0.7880, 0.4904 and 0.4801 for threshold detection and 0.8616, 0.8467, 0.6885 and 0.5962 for the full count. Full randomization of the **relative** phase makes the sign laws equal. A hidden common phase leaves the relative phase available.

These are modeled discrimination values. The experiment measured posterior phase information in a different apparatus. It gives neither a bound on a private switch's return nor an independent test of Hajduch's physical proposal. It shows why the set of fields the receiver can combine belongs in the specification of an observer.
