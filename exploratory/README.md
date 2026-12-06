# ESM-2 challenger after the registered analysis

We tested whether a frozen protein sequence encoder could help choose two assay readings and rank six inhibitors at each of 11 kinase sites. **ESM-2 gained three pair credits when it used the registered model's purchases. All three came from pairs containing a purchased target. When ESM-2 selected its own purchases, it scored one credit below the registered model.** The results give little reason to prefer the encoder for this decision. We built it after the registered results were available. The original step 40 records the decision made at registration. [Exploratory design](design.md) · [Registered study](../README.md)

## Results

Each site contributes 15 pairwise comparisons. Correct orders earn one credit and a tie in either order earns half. Panel A is Mills and panel B is Harvard. The fixed-B column uses exactly the two readings the registered full model bought at each site. In the own-purchase columns each model chooses its readings using only information available before purchase. A hidden pair has neither Harvard target purchased. Lower Brier scores mean more accurate ordering probabilities.

| Model | Fixed B credit / 15 | Fixed B hidden Brier | Own B credit / 15 | Own B hidden Brier | Own A credit / 15 |
| --- | ---: | ---: | ---: | ---: | ---: |
| WT reference | 12.50 | 0.09794 | 12.23 | 0.10243 | 11.64 |
| Chemistry only | 10.77 | 0.09122 | 10.32 | 0.08858 | 11.50 |
| Contact only | 10.59 | 0.09051 | 12.14 | 0.08774 | 12.18 |
| Chemistry and WT rank | 11.23 | 0.09255 | 10.50 | 0.09110 | 12.05 |
| Registered full model | 10.95 | 0.09117 | 10.95 | 0.09117 | 12.23 |
| Full model plus ESM-2 | **11.23** | **0.09179** | **10.86** | **0.08874** | **12.05** |

The WT reference uses the WT mean and a rank-based updater. On fixed B purchases the full model earned 120.5/165 and the challenger earned 123.5/165. Both earned 53.5/66 credits on the identical hidden pairs. The challenger earned 59.5/88 on pairs with one purchased target, compared with 56.5/88 for the full model. Its fixed-purchase ranking gain was concentrated in FLT3 (+3 credits across its three sites). The net difference for KIT and for PIK3CA was zero.

With its own purchases, the challenger selected a different B pair at five sites, earned 119.5/165 overall, and earned 52/66 credits on its hidden pairs. Choosing new probes changes which pairs stay hidden, so the fixed-purchase column gives the cleaner probability comparison. The A-or-B gate chose B at all 11 sites. Forcing two A readings instead yielded 132.5/165 for ESM-2 and 134.5/165 for the registered full model. Seven of the 11 sites share one six-compound menu and WT profile. All 11 come from three genes. These are descriptive replays on previously examined targets. [Purchases, site scores, reference models and calibration bins](results.json)

## What the controls show

| Challenger condition | Fixed B credit / 15 | Fixed B hidden Brier | Own B credit / 15 | Own B hidden Brier |
| --- | ---: | ---: | ---: | ---: |
| Original embeddings and contacts | 11.23 | 0.09179 | 10.86 | 0.08874 |
| Mutation embeddings permuted within kinase | 11.23 | 0.09189 | 10.68 | 0.08891 |
| Contacts shuffled within kinase, screen and WT-rank quartile | 11.23 | 0.09179 | 10.86 | 0.08874 |
| Target scaffolds excluded from fitting | 11.32 | 0.09304 | 10.86 | 0.09377 |

The mutation control rotated ten embeddings within FLT3 and PIK3CA. KIT contributed one test site and retained its embedding. Permuting the embeddings preserved the fixed-purchase credit. Its own-B deficit against the unpermuted challenger came entirely from PIK3CA Q546K. This single permutation is a sensitivity check.

Only four eligible test-menu rows received a different contact profile under the shuffle. All 66 shortlisted site–compound entries lacked a matched contact profile. Every hidden target pair therefore falls in the missing-contact stratum. A matched profile means that the study has structural coverage for that ligand and kinase. Missing coverage cannot establish absence of physical contact.

In the scaffold sensitivity, all represented target scaffolds were excluded from the catalytic projection, paired-screen mean models and their kinase-deletion refits. The main covariance settings were retained. The registered scaffold-excluded comparator earned 10.95/15 with its own B purchases (hidden Brier 0.09233).

For the challenger's own B purchases, the five hidden-pair probability bins contained 22, 5, 17, 7 and 15 pairs. In the 0.6–0.8 bin, the mean predicted probability was 0.764 and the observed fraction was 0.500, counting a tie as one half. Each bin estimate is descriptive. [Full calibration and missing-contact strata](results.json)

## Encoder, training and overlap

We used the public six-layer, 320-dimensional ESM-2 checkpoint trained on UniRef50/D, April 2021. The pinned weights contain 7,841,868 serialized tensor elements. The loaded encoder object contains 7,737,401 frozen parameters. We computed mutant-minus-WT changes at the substituted residue for 23 development sites and 11 test sites. Identical canonical windows of up to 511 residues were used for the WT and mutant. ESM-2 learned from sequences, and its pretraining corpus may contain these human kinase sequences or close homologs. Exact sequence membership was unverified. [ESM model and training dataset](https://github.com/Biohub/esm-archive#available-models-and-datasets) · [Pinned checkpoint](https://huggingface.co/biohub/esm2_t6_8M_UR50D/tree/c731040fcd8d73dceaa04b0a8e6329b345b0f5df)

We trained 576 projection coefficients using 861 KIRHub catalytic measurements across 21 development sites, eight genes and 41 compounds. Of 1,869 eligible development evidence rows, 1,008 lacked an unambiguous name-to-structure match. Only 37 of the 861 retained measurements had a matched contact profile. KIT was the only gene shared between catalytic training and testing. The training and test sets shared zero substituted residues. Three of the 15 distinct target ligands and three of the 15 target scaffolds appeared in the main catalytic fit. [Catalytic source](https://doi.org/10.1038/s41587-026-03090-8) · [Fit and overlap audit](fit-audit.json)

We froze the projection before selecting the covariance settings. The paired-screen development stage used ten kinase-held-out folds. It selected cross-screen correlation 0.75 and noise fraction 0.10 (mean held-out Brier 0.17683). We then fixed each test policy's purchases, froze predictions after revealing just those purchases to each policy, and independently checked all 66 target measurements against the native Harvard workbooks at grading. A replay of the registered model reproduced its total credit and hidden-pair Brier. [Fitted projections](projections.json.gz) · [Prediction checksums](prediction-freeze.json)

## Reproduce the replay

Run the commands below from the repository root in a Python 3.11 environment. Install the study requirements and the additional encoder packages. The study data directory is the prepared local workspace described in the main README. Extract `masked-inputs.json.gz` from the second OSF archive. Put the pinned `config.json`, `vocab.txt` and `model.safetensors` in a local checkpoint directory. The encoder and replay validate their inputs against the stored SHA-256 digests. [Data preparation](../README.md) · [Registered masked inputs](https://osf.io/mdbvp/overview)

```powershell
python -m pip install -r requirements.lock -r exploratory/requirements.txt
$env:OPENBLAS_NUM_THREADS = "1"
python -m exploratory.encode PATH_TO_STUDY_DATA PATH_TO_CHECKPOINT
python -m exploratory.plan PATH_TO_STUDY_DATA PATH_TO_MASKED_INPUTS PATH_TO_SCRATCH
python -m exploratory.evaluate predict PATH_TO_STUDY_DATA PATH_TO_MASKED_INPUTS PATH_TO_SCRATCH
python -m exploratory.evaluate grade PATH_TO_STUDY_DATA PATH_TO_MASKED_INPUTS PATH_TO_SCRATCH
python -m unittest exploratory.test_challenger
python -m unittest discover -s tests -q
```

The encoder used two CPU threads. The replay used one OpenBLAS thread. The stage resource files give elapsed compute time and peak process working set in MiB, measured separately for encoding, fitting and purchase selection, prediction, and grading. They exclude environment setup, checkpoint download and interpreter startup. The scratch directory holds the plans and the numeric prediction bundle. The published results contain purchases, scores and aggregated diagnostics. [Encoding](encoding-resources.json) · [Fit and selection](planning-resources.json) · [Prediction](prediction-resources.json) · [Grading](grading-resources.json)
