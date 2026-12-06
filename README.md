# two-assay-kinase-study
Public-data benchmark for two-reading transfer between kinase inhibitor screens.

## Co-authors

- Sachin Budania
- Kartik Patni

## Preregistration

We registered the study design before development and froze the fitted models and analysis plan before selecting any test readings. Access to the OSF records follows their embargoes. [Study design](https://osf.io/8egdx/overview) · [Frozen analysis plan](https://osf.io/mdbvp/overview)

## Reproduce the source inventory

Use Python 3.11.9. Run these commands from the checkout in a fresh virtual environment. The data directory in this example is a sibling of the checkout.

```sh
python -m pip install -r requirements.lock
python -m unittest discover -s tests -v
python -m kinase_study fetch ../kinase-data
python -m kinase_study mills ../kinase-data
python -m kinase_study harvard ../kinase-data
python -m kinase_study kirhub ../kinase-data
python -m kinase_study inventory ../kinase-data
```

The fetch command checks the byte count and SHA-256 of every input against the [source lock](kinase_study/sources.lock.json). Harvard's web server changes a script in its directory index on each request, so we include the exact index we used to select the 183 workbooks. Fetch retrieves the other 188 inputs from their pinned URLs.

Each parser writes a new local directory. Its `CURRENT` file identifies the completed run. Under `masked/`, the binding screens contain wild-type (WT) values, matched source cells and exclusions. Mutant binding values are stored separately under `scoring/`. The KIRHub export records which cells have numeric measurements. The companion comparison reads only WT columns for matched reagents.

The cohort, fit, acquisition, scoring and figure entry points can be exercised on the six-compound fixture. Run `python -m kinase_study STAGE --fixture` with `cohort`, `fit`, `acquire`, `score` or `figures`. The expected score is 14 of 15 pair credits before the two synthetic purchases and 15 afterward.

## Pinned sources

| Input | Release and use |
| --- | --- |
| Mills OKL | Version 2 of the Mills et al. preprint, April 30, 2026, supplement `media-1.xlsx`. S1 gives compound identity, S2 identifies kinases and S3 contains native readings. The authors released the work under CC BY 4.0. [Publication and license](https://pmc.ncbi.nlm.nih.gov/articles/PMC13015435/) |
| Harvard KINOMEscan | We used the June 24, 2020 archive, including its index, 183 native workbooks, the protein dictionary and the small-molecule SDF. The file inventory records the release and update dates from each workbook. We acknowledge the Harvard Medical School LINCS Center and NIH funding U54 HG006097 and U54 HL127365. [Archive](https://lincs.hms.harvard.edu/_static/db/prod-20200624/kinomescan.html) · [Terms of use](https://lincs.hms.harvard.edu/terms/) |
| KIRHub | Saifudeen et al., April 20, 2026, supplementary tables S1, S2, S4, S11 and S13. We acknowledge Reaction Biology Corporation, which owns the kinase inhibition data, and the KIRHub authors. [Publication](https://doi.org/10.1038/s41587-026-03090-8) · [Data-use notice](https://kirhub.fredhutch.org/) |
| KInhibition companion | We used the formatted HMS LINCS table at commit `3dcfc06473f798c87ec7a9452c5ce77301c37ece`, August 17, 2018. The pinned repository gives no separate license for this table. We credit the KInhibition authors and the Harvard source above. [Source revision](https://github.com/FredHutch/KInhibition-Public/tree/3dcfc06473f798c87ec7a9452c5ce77301c37ece) · [Portal and units](https://kinhibition.fredhutch.org/) |

## Inventory checks

Both binding parsers compute strength as `100 − percent control` with decimal subtraction and retain the original numeric reading. A valid zero or out-of-range number is preserved. Pairing requires one WT cell in the same source file, compound, batch and reagent state. For Harvard we exclude the three reagent names that explicitly identify another organism despite the human organism field in the dictionary. Every eligible mutant reading has a source coordinate. The counts refer to measurement pairs and can include many compounds for one variant.

For KIRHub we require a single substitution, matching reagent backbone, compatible reported accession and residue bounds, and at least five compounds with exact numeric cells for both reagents. The evidence file records both matrix coordinates for every counted compound.

For the companion check we join by the Harvard compound ID, the 1 µM dose and the WT reagent. We retain explicit phosphorylation, domain and complex labels. Gene-name updates come from Mills S2 and the NCBI record for MLTK. We report unresolved domain names separately. We use the native workbook values at their deposited precision for scoring. [MLTK identity](https://www.ncbi.nlm.nih.gov/gene/51776)

The [run summary](inventory/summary.json) records input totals, comparison counts, absolute differences, exclusions and parser hashes. The [Harvard file inventory](inventory/harvard-files.csv) lists the native endpoint and row count for each workbook. Row-level measurements and the scoring store stay in the local data directory.

## Match reagents and choose one per residue

After running the native parsers, use the same data directory for these three commands.

```sh
python -m kinase_study references ../kinase-data
python -m kinase_study reagents ../kinase-data
python -m kinase_study select ../kinase-data
```

**11. Match the reagents.** We use each Mills label and the native Harvard protein IDs for both members of each WT–variant pair. We look up the two constructs in the DiscoverX catalog, check their endpoints in the versioned human RefSeq sequences, and locate each complete WT-background segment uniquely in the canonical UniProt sequence. Both constructs must cover the altered residue. Across panels we match gene, canonical accession, WT residue, position, alternative residue, dose and recorded state. ABL1 requires phosphorylation on both sides. The local `reagents.csv` records the sequence accessions, bounds, dictionary rows and exclusions. The 23 reference files have pinned URLs and SHA-256 digests. [DiscoverX catalog revision](https://github.com/openkinome/kinoml/blob/8d5c4f8e7786aeca62a067fd19ddb874b96391da/kinoml/data/kinomescan/DiscoverX_489_Kinase_Assay_Construct_Information.csv) · [Sequence and catalog lock](kinase_study/references.lock.json)

Of 43 variant reagents per panel, 42 matched uniquely. For KIT V559D, the catalog places the variant construct at residues 545–952 and its named WT at 571–952. We excluded this comparison because the WT omits residue 559. The catalog describes the named reagents. The archived measurements do not establish which physical lots were shared between panels. [Reagent counts](inventory/reagent-counts.json)

The local `evidence.csv` links each pair to the original WT and variant cells. It records platform and release, plus the Harvard screen ID and deposited compound batch. Blank provenance fields mean that the native records did not identify a tracer, experimental run, stock, plate, well or protein batch for that measurement. The Harvard screen ID identifies a workbook.

**12. Select the source reagent.** At each resolved residue we rank Mills reagents by the number of distinct compounds with one usable WT–variant pair. For equal widths we prefer nonphosphorylated or unspecified state over phosphorylated state, then sort by substitution and stable source label. Only the winning reagent goes forward. It must have one Harvard match in the same state and at least two distinct shared HMS compound IDs. The local `candidates.csv` records the ranking, `selection.csv` records each decision, and `anchors.csv` links each shared ID to its cells in both panels.

All 34 selected residues across 11 genes passed this step with 5–9 shared IDs each. Six residues required a tie-break at the maximum width. [Selection summary](inventory/selection-summary.json)

## Freeze and verify the cohort

Run the following commands after reagent selection. Install the pinned chemistry dependencies if using an environment from an earlier step.

```sh
python -m pip install -r requirements.lock
python -m kinase_study chemistry ../kinase-data
python -m kinase_study shortlists ../kinase-data
python -m kinase_study verify ../kinase-data
```

**13. Resolve chemical overlap.** We used RDKit 2025.09.6 and InChI 1.07.3 to recompute Standard InChIKeys and the first 14 characters of each fragment-parent key. The measured Mills library contains every OKL compound with an unflagged numeric 1 µM reading anywhere in S3. That gives 172 compounds, including compounds with WT measurements only. The sensitivity analysis uses all 192 S1 entries. One measured compound, HMSL11246, has conflicting supplied and computed keys. We quarantined its purchases and blocked both identities during target selection. For five measured Harvard compounds the deposited drawing omits stereochemistry specified consistently by the SMILES, InChI and supplied key. We accepted these records after checking the drawing for chemical compatibility. [Chemistry summary](inventory/chemistry-summary.json) · [Row-level exclusions](inventory/chemical-exclusions.csv) · [RDKit fragment-parent documentation](https://www.rdkit.org/docs/source/rdkit.Chem.MolStandardize.rdMolStandardize.html)

A compound with a valid native WT–variant pair and identity can be purchased as a probe in its screen. Target selection additionally requires a B-only parent. Each menu keeps one representative per parent, ordered by native B WT percent control within the target panel, then full Standard InChIKey and HMS ID. A shared anchor can be an eligible probe and is excluded from the six targets.

**14. Freeze the six targets.** All 34 sites passed the chemical and purchase minimums. The KIRHub reference assigned 23 sites across 10 genes to development. The other 11 sites fall in FLT3, KIT and PIK3CA and form the test set. Each test policy has a budget of 22 readings. The 11 test sites use five distinct six-drug sets. Seven sites share one set and its WT profile. All test shortlists span at least 20 percentage points of WT percent control. At the sixth-place boundary there were two development ties and zero test ties. Expanding the exclusion list to the full Mills catalog changed 21 development sets and one test set. All 34 sites still qualified. [Ordered compound IDs](inventory/ordered-ids.csv) · [Site coverage and menu sizes](inventory/site-coverage.csv) · [Coverage, similarity and scaffold summary](inventory/coverage-summary.json)

For the chemistry sensitivity we use radius-2, 2,048-bit Morgan fingerprints on fragment parents, Tanimoto similarity, and exact nonempty Bemis–Murcko scaffolds. The summary reports nearest-neighbour similarity and scaffold matches against both the valid measured A library and each site's purchasable A menu. WT saturation counts refer to exact native values of 0 and 100. WT profiles group the same six parents with the same six WT values.

**15. Verify independently.** A masking pass extracts native cells, retaining WT values for the documented WT reagents and only presence flags for variant responses. A second parser starts from this projection, the fixed reagent identity crosswalk, the compound structures and the redacted KIRHub tables. It reconstructs native pairings, KIRHub membership, source selection, eligible probes, overlap decisions and both ordered shortlists. Any disagreement fails verification. The published hashes identify the complete local WT manifest and the public result tables. [Verification report](inventory/verification-summary.json)

## Annotate the structures and fit the model

**16. Map the altered sites and ligand contacts.** Run `python -m kinase_study features ../kinase-data` after cohort verification. Install the updated requirements first. The command checks the original KLIFS catalog responses, replays candidate selection and verifies each downloaded coordinate file by SHA-256. It examines both ligand-binding roles using the complete fragment-parent InChIKey, including stereochemistry. Six reference structures per gene also support pocket-location assignments. The reference selection prefers agreement with the KLIFS pocket sequence, then fewer missing residues and higher resolution. [KLIFS database](https://doi.org/10.1093/nar/gkaa895) · [Catalog responses](inventory/klifs-catalogs.zip) · [Structure and coordinate manifest](inventory/klifs-snapshot.json.gz)

We checked 1,686 catalog entries for the 11 study genes. The frozen inputs contain 214 chain or conformation entries from 134 PDB structures. For each site and ligand we require a reference-aligned WT construct, an observed altered position and a unique matching ligand in the selected chain. We choose the highest-resolution qualifying structure, breaking ties by PDB ID and chain. The features identify observed heavy-atom contacts within 4 Å and double the weight of contacted pocket positions within 6 Å of the altered site. Partial coordinates and unresolved positions have explicit flags. [Feature table](inventory/structural-features.csv.gz) · [Candidate decisions](inventory/structure-candidates.csv.gz)

We could assign a pocket region or confirm a position outside the pocket for 32 of 34 sites. Exact complexes covered 76 of 4,176 development observations and 9 of 1,984 test observations. The 85 observations share 80 distinct site–ligand profiles because a ligand can occur in both screens. Among the nine structurally covered test observations, none showed direct contact with the altered residue. Direct contact was unknown for the remaining 1,975 test observations. [Structural summary](inventory/features-summary.json)

**17. Fit a baseline for each screen.** Run `python -m kinase_study baseline ../kinase-data`. We compare predicting the WT strength with a ridge model that estimates the change due to the substitution. Each site's WT menu supplies its scale, the larger of its interquartile range and 10 percentage points. The ridge fit gives equal weight to each site. It standardizes continuous features within the training fold and uses a penalty of 0.1, with an unpenalized intercept. Tied WT strengths receive their average rank. We use nominal side-chain charge (D/E negative, K/R positive, histidine neutral), Grantham side-chain volume and Kyte–Doolittle hydropathy. [AAindex entries GRAR740103 and KYTJ820101](https://www.genome.jp/ftp/db/community/aaindex/aaindex1) · [Fitted coefficients](inventory/ridge-coefficients.json)

The development set supplied 3,609 screen A readings and 567 screen B readings across 23 sites. Each validation fold held out one of the ten development genes and refitted the model. The table gives site-weighted root mean squared error in strength percentage points. Lower values indicate smaller errors. The local prediction file covers all 6,160 eligible observations. The label reader decodes only approved development cells and checks for overlap with reagents at held-out test residues. [Development fit and validation summary](inventory/baseline-summary.json)

| Screen | WT-only error | Ridge error |
| --- | ---: | ---: |
| A (Mills) | 21.23 | 27.10 |
| B (Harvard) | 22.81 | 23.02 |

**18. Update predictions after two readings.** Run `python -m kinase_study covariance ../kinase-data`. The joint model combines compound similarity (radius-2, 2,048-bit Morgan fingerprints), similarity in fractional WT rank (Gaussian bandwidth 0.20) and similarity in pocket contacts. Each gets one third of the weight. An absent or all-zero contact vector has its own orthogonal direction. The sensitivity version gives equal weight to chemistry and WT rank. Screen-specific residual variation comes from the held-out development predictions. Each site's WT scale converts means and covariances to strength units before conditioning.

We used fixed example values of 0.50 for cross-screen correlation and 0.30 for the independent-reading variance fraction to verify the calculation. Both model versions produced valid covariance matrices at all 34 sites. At each of 23 development sites we tested two A readings together, then two B readings together, in separate runs. These 46 checks used 92 development readings chosen by compound ID. They recovered an observed B target exactly, retained uncertainty for an independent repeat, and confirmed that an A reading left B predictions unchanged when cross-screen correlation was set to zero. The local scoring directory holds the updated development rankings and uncertainties. Parameter selection belongs to the development calibration step. [Covariance checks](inventory/covariance-summary.json)

## Calibrate on development data

**19. Select the covariance settings.** Run `python -m kinase_study calibrate ../kinase-data`. We held out each of the ten development genes in turn. The remaining genes supplied both the fitted means and the residual scales. To estimate those scales, we held out one gene at a time within the training portion of each fold.

Each site used the eligible readings nearest the 25th and 75th WT rank percentiles. We broke equal-distance ties by compound ID and took the next closest eligible compound if the first was already selected. We tested A and B purchases separately. Each Brier score uses B target pairs with neither member purchased. Deposited ties retain native precision and receive a probability target of 0.5. We averaged pair losses within each held-out gene, then weighted genes equally and gave the A and B purchase arms equal weight. For scores within `1e-12` of the minimum, we preferred lower correlation, then higher independent-reading variance. [Validation actions](inventory/calibration-actions.csv.gz) · [Scores by fold](inventory/calibration-fold-losses.csv.gz)

The grid selected **0.75 cross-screen correlation** and **0.10 independent-reading variance fraction**. The mean Brier loss was 0.178074, compared with 0.178340 for the best setting with zero cross-screen correlation. We refit the model on all 23 development sites and saved it with the ten outer-fold fits. [Calibration summary](inventory/calibration-summary.json) · [Refitted model and outer-fold fits](inventory/calibrated-model.json.gz)

**20. Audit the development split.** Run `python -m kinase_study audit_development ../kinase-data`. We traced all 4,176 training cells to pinned workbooks. Across the 11 held-out residues, 26 reagent IDs and 2,366 native cells were excluded from training, including four reagent IDs beyond the selected test reagents. We found zero shared training and held-out native cell addresses and zero repeated eligible observations for the same screen, variant and compound identity.

The copy screen compared 125 development records with the same exact parent compound at the same site across panels. Eleven matched exactly on both WT and variant strength. No site with at least two shared records matched on every shared record, and no matched records came from identical source files. Experimental run IDs are missing for all audited training cells, so independence at the physical run level remains unresolved. [Development audit](inventory/development-audit-summary.json)

FLT3 and KIT appear in both partitions at different residues. Removing both genes from development left eight genes, 20 sites and 3,630 readings. Repeating the full calibration selected the same settings and gave a Brier loss of 0.171191 on that reduced development set. [Gene-disjoint fold scores](inventory/gene-disjoint-fold-losses.csv.gz) · [Validation actions](inventory/gene-disjoint-actions.csv.gz) · [Gene-disjoint fit](inventory/gene-disjoint-model.json.gz)

## Search for the two most informative probes

**21. Score every eligible pair.** Install the updated `requirements.lock`, then run `python -m kinase_study probe_search ../kinase-data`. For each development site we use the published means and residual scales fitted with that gene held out, together with the development-selected correlation and noise fraction. We enumerate all unordered pairs within each screen. B includes both the six targets and eligible off-shortlist probes. Each action earns the sum of its 15 expected correct-order credits. Among actions within 0.00000001 credit of the screen maximum, the lexically smallest sorted pair of compound IDs wins.

For each B target difference we compute its prior mean `m`, variance `v` and the fraction `r²` explained by the two proposed readings. We solve the standardized two-reading covariance in its sum and difference directions. In the protocol's bivariate normal expression the two thresholds satisfy `a = r × b`. This reduces the expected credit to `1 − 2 T(|m|/√v, √(1−r²)/r)` for `0 < r < 1`, using Owen's T function. We evaluate the zero-information, deterministic and fully resolved cases directly. [SciPy implementation of Owen's T](https://docs.scipy.org/doc/scipy-1.16.3/reference/generated/scipy.special.owens_t.html)

Across 23 development sites we scored 281,346 pairs in A and 7,182 in B. We checked the saved pair IDs against every eligible combination and independently recomputed the selected score for all 46 site–screen menus. The largest discrepancy was 3.6 × 10⁻¹⁵ credit. The test choices are scheduled for the action commitment after the second registration. [Search summary](inventory/probe-search-summary.json) · [All development action scores](inventory/development-pair-utilities.csv.gz) · [Development winners](inventory/development-search-winners.csv.gz)

**22. Verify the acquisition math.** Run `python -m kinase_study verify_acquisition ../kinase-data`. For the registered example with mean zero, variance one and correlation 0.8, the expected credit is `½ + arcsin(0.8)/π`, or 0.795167. With 600,000 Gaussian draws from NumPy PCG64, seed 241204, the simulated credit was 0.795222 with Monte Carlo standard error 0.000521. Their difference was 0.10 standard errors.

An independent integration conditions on the observed surprise and averages the posterior probability of an incorrect order. Across 49 combinations of means and correlations, the largest absolute difference from the search formula was 1.2 × 10⁻¹⁶ or less. On a synthetic six-target problem we checked every one of 27 possible actions against dense conditioning and against rankings from 120,000 simulated joint draws. All three methods picked the same winner in each screen. Other checks cover deterministic ties, zero-information purchases, perfectly redundant readings and buying both members of a target pair. Setting cross-screen correlation to zero gave every A action exactly zero expected gain over the prior. [Verification results and numerical tolerances](inventory/acquisition-math-checks.json)

## Rehearse the purchase policies on development sites

**23. Compare optimized B with gated A-or-B.** Run `python -m kinase_study primary_policies ../kinase-data`. Both policies use the same targets, prior, two-reading budget and updater. The gate chooses A only if it beats the optimized B pair by more than 0.5 model-expected correct orders and beats the same B pair in every refit. The fallback is the comparator's exact action.

For the development rehearsal, the site's kinase stays out of the initial fit and each gate refit. A gate refit leaves out one additional development kinase and uses the published correlation and noise settings. The output separates expected utility from credit against the archived development responses. [Rehearsal summary](inventory/primary-policies-summary.json) · [Decisions and fixed-action refit scores](inventory/primary-rehearsal-decisions.json.gz)

**24. Rehearse the controls.** Run `python -m kinase_study controls ../kinase-data`. The two-leader rule purchases the two highest fitted prior means among the six B targets and breaks ties by compound ID. The zero-reading references order those six by native WT strength or fitted prior mean. We track unrounded values for tied predictions. Forced A uses the same A optimizer as the gate. WT quartiles and maximum Morgan/Tanimoto distance supply two simple purchases per screen. The uniform controls average predictions over every eligible pair, using the same updater on all 288,528 development actions. The WT-rank-only models optimize A and B separately with the other covariance settings fixed. [Control summary](inventory/controls-summary.json) · [Development control results](inventory/control-rehearsal-details.json.gz)

For the BOISE-style comparator, native percent control at or below 35 counts as active. Each training site outside the held-out kinase contributes one equally weighted Bernoulli profile. With one active and one inactive pseudocount, the pooled per-compound rate supplies missing entries and shrinks each observed binary entry with weight two. We search the full eligible B menu and integrate over the four possible binary outcomes for every informer pair. We maximize expected hits among the top two of the six targets, then rank by posterior activity probability. A purchased target uses its observed activity. An unavailable reading contributes no evidence. Our adaptation uses finite development profiles and exact enumeration in place of the original Dirichlet-process mixture and search.

We checked the adaptation on a pinned subset of the authors' public PKIS1 example. The example uses the authors' row-wise inhibition threshold and an independent exact-rational calculation. Both methods selected compounds 44386338 and 9827373 among 15 pairs, matched all six posterior probabilities, and gave 1.2037778 expected active hits among the two leaders. This checks the adapted decision calculation on public data. [BOISE paper](https://academic.oup.com/biometrics/article/79/2/642/7513923) · [Pinned PKIS1 source](https://github.com/yup958/BOISE/blob/9da3b478e170c031ca391799d542db7ef64d87d7/R_package/data/pkis1.rda) · [Verification fixture](fixtures/boise-pkis1-example.json)

**25. Rehearse the secondary experiments.** Run `python -m kinase_study secondary_policies ../kinase-data`. The common-hidden comparison hashes the compact UTF-8 JSON array `[gene, variant, compound_id, "common-hidden-1"]`. Variant identifiers use the canonical WT letter, position, and substituted letter. We reserve the four targets with the smallest SHA-256 digests and exclude their IDs and parent connectivity matches from both menus. Both rules then optimize the same six hidden comparisons with two readings per site.

The mixed arm searches every eligible A × B action and uses the full covariance of its two readings. Within the mixed arm we break utility ties by the A ID followed by the B ID. We apply the same gate to A and mixed separately against optimized B, then pick the highest-utility passing action. Pure A takes precedence within the existing utility tie tolerance. If neither clears the gate, both policies share the same B fallback. A missing purchase still costs one reading.

The allocation experiment assigns three two-reading bundles by expected gain over each site's shared prior. Exact site ties use gene, numeric position, and substitution. We cross both funded-site lists with both action rules, and repeat with a maximum of one site per gene. Unfunded sites retain their prior rankings and ties. All gain-per-bundle values divide total extra credit by three. This development rehearsal pools site-wise held-out fits. The test allocation will use the single frozen model specified in the protocol. [Secondary rehearsal summary](inventory/secondary-policies-summary.json) · [Per-site and crossed allocation results](inventory/secondary-rehearsal-details.json.gz)

## Audit the acquisition and grading pipeline

**26. Separate selection, purchase, prediction, and grading.** Run `python -m kinase_study purchase_pipeline ../kinase-data` for the known-answer fixture. The selector receives masked inputs and fits over stdin in a separate worker that denies Python file access. The commitment binds the model, input rows, operative priors, and exact source cells. The broker checks it against the retained digest before releasing the purchased readings, including a missing reading that uses a budget slot. The predictor freezes means, ranks, ties, and pair probabilities before any grading request. The scorer checks the frozen prediction digest and target coordinates. The fixture gives 15 of 15 correct orders after the mixed purchase and 10 of 15 without a purchase.

**27. Rehearse the access controls on development data.** Run `python -m kinase_study pipeline_audit ../kinase-data`. Across 17 policy paths and 23 development sites, replacing every unpurchased response for each policy left its commitments and predictions identical. A purchased-cell change affected only predictions entitled to that cell. The audit covered both primary arms, hidden targets, mixed purchases, zero reads, and eight crossed six-reading allocations. It records granted cell IDs locally and checks that an extra-cell request is rejected before any read. Identical copies of a development cell count once and conflicting copies fail. Only aggregate counts and artifact digests are published. [Development audit summary](inventory/pipeline-audit-summary.json)

**28. Check precision before unlocking test outcomes.** Run `python -m kinase_study precision ../kinase-data`. We committed the design before running the simulations. The masked roster has 11 sites across three kinases with group sizes 3, 1, and 7. Under perfect within-kinase dependence and equal group-effect variance this is 2.051 effective groups. The simulations draw on 567 kinase-held-out B development residuals and preserve recurring compounds. Each of 64 settings uses 10,000 simulated panels and 10,000 whole-kinase bootstrap draws per panel.

Coverage ranged from 73.29% to 80.84%, below the registered 92–98% range in every setting. At a one-credit true effect, median interval half-width ranged from 1.83 to 2.17 credits, above the 0.5-credit limit in all 16 settings at that effect. Under the registered rule we will treat between-kinase intervals as descriptive and center interpretation on the fixed-panel estimate. The simulated scores depend on the locked synthetic assumptions and contain no test responses. [Simulation design](fixtures/precision-design.json) · [Results by setting](inventory/precision-summary.json)

## Freeze the analysis and commit the test purchases

**29. Register the analysis before selecting test readings.** We deposited the masked inputs, fitted models, source code and analysis plan in OSF registration 2. The registered ZIP has SHA-256 `53381c9ebff9c9554669947828acde7db95d0806a11aa9bfd76ac53a189a723c`. [OSF registration 2](https://osf.io/mdbvp/overview) · [Analysis plan](registration/analysis-plan.md)

**30. Publish the choices before opening test responses.** Both primary policies picked the same two B readings at each of the 11 sites. On average, the model expected 10.90 correct pair orderings out of 15 with no readings, 10.99 with the best two A readings and 12.32 with the best two B readings. A fell behind B at every site. With identical purchases and priors, the primary policies must tie on this panel whatever the readings show. Their absolute accuracy remains unknown.

The commitment covers 91 policy variants. It contains the chosen cells, priors, input hashes, candidate utilities and refit differences. Two runs produced identical compressed files. We also checked the winning utilities and refit differences for the main and common-hidden comparisons using a separate calculation. [Per-site choices and expected credits](inventory/test-action-summary.json) · [Full commitment](inventory/test-action-commitment.json.gz)

To reproduce the choices, use the registered versions of Python and the dependencies and extract `masked-inputs.json.gz` from the OSF archive. The first command writes a new output file. The second checks the published commitment using only the masked inputs.

```sh
python -m kinase_study.locked_choices masked-inputs.json.gz reproduced-actions.json.gz
python -m kinase_study.verify_test_commitment masked-inputs.json.gz inventory/test-action-commitment.json.gz
```

## Reveal, grade and audit the test panel

**31. Release the committed readings and freeze predictions.** Each primary policy received all 22 readings. We froze both policies' means, ranks, ties and pair probabilities before opening the B grading values. The two predictions were identical at every site, so their pair-direction disagreement bound was zero. We also froze the other registered policy variants, including all 137,271 two-reading realizations of the uniform controls. The archive of receipt and prediction hashes is public. [Prediction freeze](inventory/test-prediction-freeze.json)

**32. Grade twice against native Harvard results.** We graded all 165 scheduled primary pairs across 11 sites with half credit for a tie in either the prediction or the reference. The scorer used the precise deposited binding strengths. A second calculation used the frozen rank groups and read the 66 target coordinates directly from the checksum-pinned Harvard workbooks. Both calculations agreed for the 28 policy variants graded in this stage, including the primary comparison, controls, common-hidden comparison and batch allocations.

**33. Resample whole kinases.** Across 10,000 paired bootstrap draws, the descriptive interval for the primary gain was [0, 0] pair credits per site. The gene-equally-weighted estimate and every leave-one-kinase-out and leave-one-menu-out estimate were zero. We rebuilt all eight crossed allocations in each draw. The one-site-per-kinase allocation was infeasible in 7,835 draws because the resample contained fewer than three distinct kinases.

**34. Audit missingness and calibration.** All 165 primary pairs were available. The missing-pair bounds and the complete-case gain were both zero. Nineteen native pairs tied. Counting differences of at most one percentage point as ties raised that count to 47 and gave both policies 11.32 credits out of 15 per site. For the 66 pairs in which neither target was purchased, the Brier loss was 0.0912. It was 0.1017 across the 57 pairs with a strict native order. Both policies recovered 2 of 19 strict WT reversals and falsely reversed 15 of 124 strict reference orders preserved from WT. Mean top-choice regret was 3.50 percentage points. The summary records the five calibration bins and their denominators.

**35. Interpret the primary result.** Both policies earned 120.5 of 165 credits, or 10.95 out of 15 per site. The gain of zero falls below the registered margin of one extra correct pair per site. The policies bought the same cells and made the same predictions throughout this fixed panel. The bootstrap interval describes that panel, where the policies coincide. The precision simulations did not support a between-kinase superiority claim or exclusion of a one-credit population gain.

| Directly purchased members of a pair | Pairs | Mean credit for either policy | Paired gain per pair |
| ---: | ---: | ---: | ---: |
| 0 | 66 | 0.811 | 0 |
| 1 | 88 | 0.642 | 0 |
| 2 | 11 | 0.955 | 0 |

The forced-A control earned 12.23 of 15 credits per site under exact ties, 1.27 more than optimized B. With the one-point tie rule it earned the same 11.32 as B. Forced A was a prespecified control outside the primary comparison. [Scores, inference and diagnostics](inventory/test-results-summary.json)

After reconstructing the pinned source files and scoring stores as above, run the commands below. The prediction and grading files are saved locally because they include archived response values.

```sh
python -m kinase_study.test_reveal ../kinase-data masked-inputs.json.gz inventory/test-action-commitment.json.gz ../test-freeze
python -m kinase_study.test_grade ../kinase-data masked-inputs.json.gz inventory/test-action-commitment.json.gz ../test-freeze inventory/test-prediction-freeze.json ../test-grade.json.gz
python -m kinase_study.test_report masked-inputs.json.gz inventory/test-action-commitment.json.gz ../test-freeze inventory/test-prediction-freeze.json ../test-grade.json.gz ../test-summary.json
```

## Contact, model, compound and cost sensitivities

**36. Test the contact hypothesis.** All 44 common-hidden target slots lacked a direct-contact annotation. This left 66 target pairs with unknown contact status and zero eligible matches. The matching rule required discrepancies of at most 0.10 in both the frozen WT-rank gap and Tanimoto distance. A supported pair requires a directly contacting source probe, one directly contacting target and one target with observed non-contact. A discordant pair requires the same source evidence and two targets with observed non-contact. The registered three-kinase and three-scaffold coverage requirement was unmet, so the contact hypothesis is unresolved.

**37. Compare the frozen model branches.** We ran each branch on the original B purchases and on its own optimized purchases. All seven branches kept the gated policy on B at all 11 sites. The shuffle changed four of the nine observed contact profiles and reproduced the full model's three sets of site rankings exactly. None of the 66 primary target slots had an observed contact profile. The contact-only branch retained the fitted prior and used the missing-profile covariance rule for these targets. The score differences therefore give no evidence for a direct-contact mechanism.

| Prior and covariance branch | Original B purchases | Branch's optimized B purchases |
| --- | ---: | ---: |
| Full | 10.95 | 10.95 |
| WT-only mean with WT-rank covariance | 12.50 | 12.23 |
| Fitted mean with WT-rank covariance | 12.32 | 11.95 |
| Chemistry | 10.77 | 10.32 |
| Contact | 10.59 | 12.14 |
| Chemistry plus WT rank | 11.23 | 10.50 |
| Shuffled contact | 10.95 | 10.95 |

Scores are average correct pair credits out of 15 per site. The summary includes Brier loss and calibration on the frozen predictions. Each of the ten timed same-screen searches, including the compound sensitivities and gene-disjoint fit, evaluated 137,271 pairs. The measured wall times were 1.42–1.98 seconds per branch, with 13.55–15.48 MB of peak traced allocations on the study machine. [Resource measurements](inventory/test-sensitivity-resources.json)

**38. Check compounds and menus.** Expanding the exclusion from measured A compounds to the full OKL catalog replaced one KIT:L576P target. All 11 sites and five distinct menus remained. Mean nearest-source Tanimoto similarity was 0.299 under the measured exclusion and 0.297 under the catalog exclusion. Neither shortlist contained an exact source scaffold match. The scaffold-held-out replay used five fits, excluded the target scaffolds from development, and reproduced the primary B score of 10.95. The 20-point WT span threshold retained every site. With the catalog shortlist and reoptimized purchases, both policies scored 11.05 of 15 and their gain remained zero.

**39. Replay purchase costs.** Both primary policies paid for the same B readings under all nine relative-price and setup combinations. The realized difference was zero in every scenario. Changing A's price cannot change the cost or the score for these frozen B-only actions, so there is no unique break-even A price. Setup is charged once for each screen and compound, and reuse never adds readings beyond the paid cells.

| Setup charge per compound (B-cell units) | Sites funded | Readings paid for | Total cost | Mean credit out of 15 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 11 | 22 | 22.0 | 10.95 |
| 0.5 | 9 | 18 | 20.5 | 10.95 |
| 1 | 8 | 16 | 21.0 | 11.05 |

The budget is 22 B-cell units in every scenario. Means include all 11 scheduled sites, with the frozen prior used for unfunded sites. The fitted prior without purchased readings averaged 12.18 credits per site. [Sensitivity results and cost ledgers](inventory/test-sensitivities-summary.json)

```sh
python -m kinase_study.test_sensitivities grade masked-inputs.json.gz inventory/test-action-commitment.json.gz ../test-freeze inventory/test-prediction-freeze.json ../kinase-data ../test-sensitivity-grades.json.gz
python -m kinase_study.test_sensitivities summarize masked-inputs.json.gz inventory/test-action-commitment.json.gz ../test-freeze inventory/test-prediction-freeze.json ../test-sensitivity-grades.json.gz inventory/coverage-summary.json ../test-sensitivities.json
python -m kinase_study.profile_ablations masked-inputs.json.gz inventory/test-action-commitment.json.gz ../ablation-profile.json
```

**40. Record the optional encoder decision.** At registration 2 we had no trained, frozen and overlap-audited ESM-2 challenger. We therefore close this optional step without an encoder score. The model comparisons in step 37 use the branches that were frozen before the test reveal. [Registered model scope](registration/analysis-plan.md)

**41. Record external access.** We fixed separate lineage, matching, eligibility and outcome rules for Apsel repeatability, Harvard dose shift, Davis affinity, Karaman affinity and MET cell fitness. [Campaign records](registration/external-access.md)

**42. Replay paired Apsel readings.** We found separately labeled Assay 1 and Assay 2 percent-inhibition readings in Table S2. All seven compounds were tested at 1 µM. The ATP concentration is a separate assay condition. We identified 16 single substitutions. Ten had at least six paired compounds and the same ATP concentration for WT and mutant. Two more qualified at different WT and mutant ATP concentrations, which we report separately. Four sites had only five paired compounds. We matched the source label BRAF V599E to the corrected BRAF V600E numbering. [Apsel supplement, Tables S2–S3 and methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC2880455.1/NIHMS69615-supplement-1.pdf) · [BRAF numbering correction](https://aacrjournals.org/clincancerres/article/9/9/3362/204475/BRAF-Mutations-in-Metastatic-MelanomaA-Possible)

We published the campaign rules before retrieving the Apsel supplement. A PDF preview while locating the table exposed some mutant values before we committed the purchases. We retained the original rules. The selection program receives compound identities, structural annotations, WT means and row coordinates. It uses the frozen direct-screen model to choose two probes, with separate observation noise across readings. The same six targets and two probes apply in both directions. [WT-based purchase commitment](inventory/apsel-actions.json) · [Compound crosswalk](fixtures/apsel-compounds.json)

Six compounds yield 15 pairwise comparisons per site. The table gives mean credits per site with half credit for a tie on either side. “No read” uses the frozen fitted model and WT information. In each direction, “two probes” adds exactly two mutant readings from the purchase column and grades predictions against the other column. We committed both prediction hashes before grading. [Prediction hashes](inventory/apsel-prediction-freeze.json) · [Scores for every site](inventory/apsel-repeatability.json)

| WT and mutant ATP conditions | Sites | Read 1 vs. read 2 agreement | Buy on 1, grade on 2 (no read → two probes) | Buy on 2, grade on 1 (no read → two probes) |
| --- | ---: | ---: | ---: | ---: |
| Same ATP | 10 | 13.85 | 13.35 → 12.85 | 13.15 → 12.55 |
| Different ATP | 2 | 10.75 | 9.25 → 7.75 | 8.50 → 8.00 |

The ten matched sites span six genes, with seven compounds and six distinct Murcko scaffolds across their shortlists. The two columns agreed closely across the 150 pairs, and the two purchased readings lowered the mean prediction score in both directions. Seven of the ten substitutions also appeared in primary development. The primary test set shares zero substitutions with this comparison. The external compounds had no exact full InChIKey match in the frozen primary feature table. All 12 modeled sites used the registered missing-contact handling. The supplement labels two readings for each compound and reagent but supplies no physical run or plate identifiers. This measures repeatability within the Apsel catalytic assay. Independent-run reproducibility and transfer between assays remain untested by this comparison.

To reproduce the replay, install the study dependencies and the PDF extractor. The action file records the source coordinates as PDF page and data-row number within that page. Each prediction command decodes its two purchased cells per site. The grading command checks both prediction files against the published hashes.

```sh
python -m pip install pypdf==6.21.4
curl -fL https://pmc-oa-opendata.s3.amazonaws.com/PMC2880455.1/NIHMS69615-supplement-1.pdf -o ../apsel-supplement.pdf
python -m kinase_study.apsel_source ../apsel-supplement.pdf ../apsel
python -m kinase_study.apsel_repeat plan ../apsel ../apsel/actions.json
python -m kinase_study.apsel_repeat predict ../apsel ../apsel/prediction-1.json --column 1
python -m kinase_study.apsel_repeat predict ../apsel ../apsel/prediction-2.json --column 2
python -m kinase_study.apsel_repeat freeze ../apsel ../apsel/prediction-freeze.json
python -m kinase_study.apsel_repeat grade ../apsel ../apsel/results.json
```

**43. Compare Harvard at 1 and 10 µM.** We rebuilt the 10 µM purchase and target menus using the primary reagent matches, original exclusion flags, and measured Mills compound exclusions. All 11 test sites still produced a six-compound shortlist. Every set changed, and the median WT span across the six compounds fell from 92 to 2.5 percentage points. The 10 µM spans ranged from 0 to 5.4 points, consistent with a ceiling among the strongest WT readings. [Harvard native archive](https://lincs.hms.harvard.edu/_static/db/prod-20200624/kinomescan.html) · [Shortlists, WT ranges, omissions, and source coordinates](inventory/harvard-dose-actions.json)

We matched the doses by exact site, compound parent, full chemical identity, workbook, and compound batch. The test comparison retained three compounds per site, or 33 compound pairs across the 11 sites. WT order agreed across doses on all 33 pairs. Mutant order agreed at 71.2% and rankings by mutant-minus-WT change agreed at 81.8%, using half credit for ties. The development results were 78.7%, 78.4%, and 64.0% over 70 compound pairs, with equal weight per site. No site had six matched compounds, so these are within-campaign dose comparisons. [Results by site](inventory/harvard-dose-results.json)

**44. Check Davis and Karaman affinity.** We matched the native WT and mutant reagent labels, RefSeq accession, and recorded state within each panel. We used −log10 molar Kd. A screened blank can describe either weak binding or a screen-negative result, so we left it unresolved. The order of a censored pair is scored only when its bounds force a strict direction. [Davis supplements](https://doi.org/10.1038/nbt.1990) · [Karaman supplements](https://doi.org/10.1038/nbt1358)

| Native affinity panel | Assays × compounds | Matched WT–mutant constructs (sites) | Compound pairs with both orders identifiable | Reversed strict orders |
| --- | ---: | ---: | ---: | ---: |
| Davis | 442 × 72 | 45 (40) | 21,289 | 3,489 |
| Karaman | 317 × 38 | 19 (19) | 2,366 | 388 |

The panels share 32 named compounds after alias matching and 19 exact substitutions. Among matched reagent labels and RefSeq accession bases, 2,052 of 2,093 paired numeric cells have exactly the same affinity. We treat that overlap as likely reuse of reported measurements. The supplements lack run identifiers to trace individual records. Davis derivatives such as DeepDTA are copies for lineage purposes. Compound and site overlaps with Mills and Harvard are listed separately because those primary measurements use percent control. Karaman has no WT–mutant site with six quantified compounds unique to its panel. The registered disjoint-menu transfer estimate is unavailable. [Affinity audit and compound crosswalk](inventory/affinity-extension.json) · [DeepDTA data lineage](https://pmc.ncbi.nlm.nih.gov/articles/PMC6129291/)

**45. Match MET cellular fitness.** We froze exact parent InChIKeys and amino-acid substitutions before reading scores from the authors’ exon-14-retaining TPR-MET dataset. Three inhibitor conditions matched the primary Mills menus at both MET substitutions. Y1235D had all four readings needed for each comparison. We subtracted the same-residue synonymous fitness under drug and made the same adjustment under DMSO, then subtracted the two differences. M1250T had no same-residue synonymous reference in the released table. [Study and data](https://doi.org/10.7554/eLife.101882.3) · [Frozen crosswalk and native row IDs](inventory/met-fitness-crosswalk.json)

For Y1235D, the vehicle-adjusted fitness differences were −0.450 for cabozantinib, −0.486 for crizotinib, and −0.019 for tepotinib in the published fitness units. Positive values would indicate relative growth under inhibitor. None of the cellular inhibitors matched a shortlisted Harvard target at either site, so there were no target pairs for the shared-contact versus discordant contrast. [MET results](inventory/met-fitness-results.json)

For the affinity replay, save the three original files listed in the [affinity audit](inventory/affinity-extension.json) with their listed names in `../external`. For MET, save [the pinned authors’ TSV](https://github.com/fraser-lab/MET_kinase_Inhibitor_DMS/blob/c2052b97e12859e71cebd4ccd947c02e1084bc51/WT_rosace_effect_all.tsv) in the same directory. The extensions check the source digests or the published comparison rosters before grading.

```sh
python -m kinase_study.harvard_dose ingest ../kinase-data
python -m kinase_study.harvard_dose plan ../kinase-data ../external/harvard-plan.json
python -m kinase_study.harvard_dose grade ../kinase-data ../external/harvard-results.json
python -m pip install pdfplumber==0.11.8
python -m kinase_study.affinity_extension ../kinase-data ../external ../external/affinity-results.json
python -m kinase_study.met_fitness plan ../kinase-data ../external/WT_rosace_effect_all.tsv ../external/met-plan.json
python -m kinase_study.met_fitness grade ../kinase-data ../external/WT_rosace_effect_all.tsv ../external/met-results.json
```
