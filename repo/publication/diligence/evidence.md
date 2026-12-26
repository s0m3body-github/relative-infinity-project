# Technical checks behind the review

[Assessment](README.md) · [Reader draft](for-reviewers.md) · [Audit implementation](check.py) · [Edition handoff](../../continuity/github-20261220.md)

The public input was [v2026.12.20](https://github.com/s0m3body-github/relative-infinity-project/tree/v2026.12.20), commit `8d78b63c95e8f853903578ca34883d7571e82034`. The archive bundled in [editions](../editions/2026-12-20.tar.gz) has SHA-256 `8cfb2d4cd4b84d3969b45728147f359c59a82eaf5ec1e154f4d4b7fb46217458`. The internal audit reads this archive and checks its digest. It does not import the archived Python modules. Existing code, scores and methods were available to the auditor. These are internal cross-checks, with no claim of external independence or blind analysis.

## What ran

The [scheduled study](https://scheduler.invalid/?study=1056c7991f154fff9022bd4707f6080a#studies) used project revision `91e5a9f6ad2a94dc952183db90d35878e254ab42`. The first register reader failed on a literal upper bound such as `<0.000001%`. Its run was `397f31184edc48ddac26401751031ee5` on D1. A separate corrected job checked the six printed bounds against the unrounded CSV. The original failure stays in the study history. All five completed analyses are diagnostics.

| Evidence | Node and job | Scope |
| --- | --- | --- |
| [S2](s2.json) | D1 · `dffd6e05777e4e65bcc8100c3c0933bb` | Read ten archived predictions and error ensembles. Check block identities and residuals. Use QR whitening of mean-centred training errors, with add-one correction on the scoring half. Compare each fitted vector with GR in the GR training covariance for the same panel. |
| [Ion fits](ions.json) | D1 · `e52c16858a3743f4b914e27c6a4e74a4` | Use the released 33 plotted values, Cholesky whitening, explicit least squares per visibility at each q, and all six original grid minima. Drop one point in turn only as an influence check under independent errors. |
| [Paired records](signs.json) | Brain · `9a3f14a0253a42a5bb9a39e51ac4103b` | Philox seed 4348091, 32 independent batches of 131,072 pairs from normalized Cartesian Gaussian directions. Compare the same hidden directions at 45°. Estimate uncertainty from batch means. |
| [Register](register.json) | D1 · `cf6d4b2f8eb5435fbe6d8a9d114219aa` | Corrected version `4d959df06fbd645d312eac59004299751ffb3b0f`. Compare verdicts and model-difference bins from Markdown and CSV. Treat the two preparations separately. |
| [Follow-up map](followups.json) | D2 · `39af25c717c84f8b84d81b659e39e816` | Revision `266bcbf1de27bf17df2bce914f6d974453239279`. Match all reference-passing original IDs and their candidate verdicts with the internal priority records. Check each named successor against the public verdicts. |

The two [ideal](ideal.json) and [stage-survival](stage-survival.json) extracts use the [archived priority run](../../../build/causal-return/README.md). Each file names its source and SHA-256. It retains all whole cases and entries whose status differs from a direct pass, with the original scope, label, decision and successor. The [merger decision](../../../quantum/electron_current/collision_light/response/prompt_light/adjudication.md) preserves the two input intervals separately.

The downloadable packets have been checked through the scheduler’s fetch command. The smaller files here contain the audit data portion. To retrieve receipts without rerunning anything, use the following commands at project root.

```sh
python3 -S -m rip_queue.client studies 1056c7991f154fff9022bd4707f6080a --fetch --json
python3 -S -m rip_queue.client fetch cf6d4b2f8eb5435fbe6d8a9d114219aa
python3 -S -m rip_queue.client fetch 39af25c717c84f8b84d81b659e39e816
```

For a new run at the complete audit revision use the shared scheduler. The four public checks are in the study and the internal successor map is a separate job.

```sh
rev=266bcbf1de27bf17df2bce914f6d974453239279
python3 -S -m rip_queue.client start edition-audit --revision "$rev"
python3 -S -m rip_queue.client submit edition-audit --revision "$rev" --param panel=followups
```

## Interpretation limits

- The register check validates an export. It does not re-extract every observation or establish independence. Exact matches are equality in the recorded predictions. Identical source strings can contain distinct measurements, and different strings can refer to the same data.
- The S2 check reuses the fitted predictions and error ensembles. It does not redo the raw telescope reduction, integrate the orbit or regenerate all simulated fits. The earlier public release checks separately ran refits with archived simulation errors.
- The ion check starts at the figure transcription. It cannot certify calibration, pointwise covariance or coverage of the descriptive cost interval. The paired simulation changes the numerical sampling, while the physical protocol is the same.
- The review checked the five founder questions against the release, selected wider studies, project provenance and the scientific papers linked in the assessment. Searches for the project and its founder’s proposal in public web and literature results did not identify an independent scientific replication. Index coverage is incomplete. A search result is no proof of absence.
- External validation needs a person outside the research workflow, clear authorship and a record of what they independently checked. No funding assessment, author credentials or external endorsements were verified.
