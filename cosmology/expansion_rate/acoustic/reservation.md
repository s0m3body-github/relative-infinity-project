# Two reserved expansion cases

**Acoustic transfer v1 · Awaiting an eligible independent release.** This is a forecast rule for a future test. No hidden observations, independent custodian or new experimental result are claimed. Both cases remain unavailable for model selection.

## Eligibility fixed before observation

Reserve the first public, peer-reviewed spectroscopic galaxy BAO release **after publication of this protocol and its executable freeze** meeting the following conditions, ordered by first public availability, then DOI. No target, preliminary value or equivalent reduction may have been available beforehand. Use a new survey with an independent tracer catalogue, disjoint survey volume and a documented independent calibration with respect to the development and calibration data. Exclude reused DESI releases, combinations with old measurements, replacements of old plotted values and fits using a CMB or distance-ladder prior. Unknown dependence blocks confirmation. Log exclusions and reasons from metadata before viewing values. Stop if eligibility is disputed.

Take the first two distinct effective redshifts in increasing order between 0.4 and 1.8 inclusive that have the survey's primary post-reconstruction galaxy-only anisotropic Gaussian distance pair and a full joint covariance. Require unambiguous single entries and non-overlapping bins. If the first two overlap, skip the release. Use the survey's reported comoving quantities in units of its drag ruler, in order $D_M/r_d,D_H/r_d$ per bin. Use only a release providing these quantities, covariance in the same units and negligible redshift uncertainty. Do not select points by error size, sign, agreement or tension.

## Two predictions and one comparison

Keep the [original flat model](protocol.md) and its two absolute calibrations unchanged. For the trial use the local rate 73.50 ± 0.81 km/s/Mpc and the microwave matter fraction and drag ruler with their covariance. The reference uses the full microwave-only triplet. Use the pinned posterior moments, no radiation term and 1,024 midpoint cells. Neither fit can see either reserved value. Propagate the calibration uncertainty once via the full four-row Jacobian. Compare each signed vector (prediction minus data) with $C_{\rm survey}+JC_{\rm cal}J^\top$ using a single four-dimensional quadratic cost. The predeclared compatibility cut for each is 9.48773 under the linear Gaussian approximation. Report both costs and all residuals. The two cases are correlated and give one joint test. A nominal 95% cut per predictor gives no joint discovery significance.

All previously examined observations, including the 261 historical cases, DESI DR2's 13 entries and ten previously reserved transfer bins, are development or regression evidence for this search. Preserve their historical labels. Neither a revised model nor an alternative reduction can reclaim an inspected assessment group.

## Release procedure

1. Have an independent custodian document the release order and exclusions, source identity, independence, group membership and covariance convention without supplying outcomes. Deposit the two redshifts and predicted vectors and covariances publicly before opening. Preserve the exact revision and a digest of the deposit.
2. On the first opening log the entire source group as consumed, even on a failed or incomplete score. Record the data digest, the custodian's attestation and signed comparisons. Never modify the submitted predictions after opening. New variants must use fresh groups. If the outcome was seen early, label the test retrospective.
3. The code checks input identities, dimensions and separation of forecast from scoring. Software cannot establish that a group was genuinely unseen or that its selection was independent. Without a documented independent opening leave this entry pending. The example redshifts used to test the software do not reserve existing data.
