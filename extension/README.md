# Extension: composition and activity programmes in the human MASLD liver

This folder holds the analyses added after v1.0.0 of the repository. It does not modify any file of the main pipeline
(`scripts/01`–`18`, `Makefile`, `results/`). Everything here uses public data only.

## What is in each folder

| Folder | Content |
|---|---|
| `scripts/` | Steps 19 to 67; `ext_common.py` (loaders), `ext_stats.py` (the single implementation of the meta-analysis, FDR, per-gene OLS and scores, used by steps 21b, 31 to 35, 37 and 38 and tested in `tests/`), `ext_fig.py` (figure style), `ext_meth.py` (methylome helpers), `ext_opentargets.py` (Open Targets client of steps 64a and 64b) |
| `supplementary_tables/` | Copies of the tables cited in the manuscript, named by their number there (step 67) |
| `asrun/` | Exact code of the blocks that are not scripts yet, cut from the recorded session, and the full record (`session_record.ipynb`, 144 cells with outputs) |
| `metadata/` | Public sample annotation that the scripts need and that GEO does not ship as a table (series records, pairing of GSE175448 and GSE83452, probe map of GPL16686) |
| `intermediate/` | Per-cohort coefficients of step 21 (`two_axes_per_cohort.pkl`) and the gene sets and modules derived from them |
| `results/blockN/` | Tables and figures as produced during the analysis, by block |
| `results/rerun/` | Outputs of steps 21b and 31–43 with the per-cohort fits of step 21 (kept as the record), and of steps 44–56 |
| `results/primary/` | Steps 21b, 31–41, 43 and 46 on the primary model of step 44: **the source of the numbers to quote** |

## How to run

```bash
conda env create -f extension/environment.yml && conda activate liver-spectra-ext
bash extension/fetch_inputs.sh /path/to/inputs            # GEO supplementary files, about 1.9 GB
bash extension/run_extension.sh /path/to/inputs /path/to/out
```

`run_extension.sh` starts from `intermediate/two_axes_per_cohort.pkl`. To rebuild that file run step 21 (pyDESeq2, slow on a laptop):
`python extension/scripts/21_fibrosis_vs_activity.py <repo_root> <inputs>/geo extension/metadata/geo_series.pkl <outdir>`.
Steps 19–30 take their arguments from the command line; each script states its usage in the first lines.

## Status of each block

| Block | Content | Code | Status |
|---|---|---|---|
| 1–4 | Robust meta-analysis, replication cohorts, two-axis models | 19, 20, 21, **21b** | scripted; 21b re-run |
| 5 | Target tiers and tractability | `asrun/block5_*` | as-run code only |
| 6 | Tesamorelin, longitudinal per gene, genetic direction, colocalisation | **41, 42**; as run in `asrun/block6_*` | scripted, re-run (ext-v0.6.0) |
| 7 | Reference deconvolution, controls, serum proteomics | 22, 23, 24 | scripted |
| 8 | Sample type, sensitivity with pyDESeq2 | 25 | scripted |
| 9 | H3K27ac, regulons, ENCODE binding | 26, 27 | scripted |
| 10 | Cell type of peaks, motifs; first evolution model | 28, 29 | scripted; 29 is superseded by 34 |
| 11 | Diet and bariatric cohort GSE83452, per gene | **41**; as run in `asrun/block11_*` | scripted, re-run, now paired (ext-v0.6.0) |
| 12 | Liver and plasma proteomes, CollecTRI; De Nardo 2025 | 30; `asrun/block12_*` | scripted except De Nardo |
| 13 | Dilution, NAS components, sex and age | **33**; male-like score in `asrun/block13_*` | scripted except the male-like score |
| 14–15 | Tests of the model, paired cohorts, measurement model | **34** | scripted, re-run |
| 16–17 | Activity modules, length-adjusted axis, scores | **31, 32, 33** | scripted, re-run |
| 18 | Audit | **35** | scripted, re-run |
| 19 | Sample size of a trial by fibrosis endpoint | **36** | scripted, re-run |
| 20 | Reduced gene panels (20 genes per score) | **37** | scripted, re-run |
| 21 | Positional spectra of the main pipeline against composition and activity programmes | **38** | scripted, re-run |
| 22 | Spectral results of the main pipeline with control for the long-gene axis and composition | **39** | scripted, re-run |
| 23 | Sensitivity of the robust label (leave-one-cohort-out, Hartung-Knapp) | **40** | scripted, re-run |
| 24 | Patients shared between cohorts; identity of the labelled pairs | **43** | scripted, re-run |
| 25 | Primary model; second cohort with repeated histology (ATLAS) | **44, 45** | scripted, run |
| 26 | Targets and drugs; the two axes in liver and plasma proteomes; plasma replication | **46, 47, 49** | scripted, run |
| 27 | Checks of the second review; permutation null of the primary model | **48, 50** | scripted, run (50: 100 permutations of each of three nulls) |
| 28 | H3K27ac, reversibility, pathways, regulons and networks, integrated targets | **51, 52, 53, 54** | scripted, run |
| 29 | DNA methylation with advanced fibrosis; specificity of the composition scores | **55, 55b, 55c, 56** | scripted, run |
| 30 | Stage-resolved trajectories of composition, inflammation and activity | **57** | scripted, run |
| 31 | Main figures; robustness of the change of slope, NAS by component, covariates; curated drugs; quality figure | **58, 59, 59b, 60, 61** | scripted, run |
| 32 | Biology of the two phases and where the drugs act | **62, 62b** | scripted, run |
| 33 | Independent measurement of composition with single-nucleus data (reference tables by 63a, figure by 63b) | **63, 63a, 63b** | scripted, run |
| 34 | Repositioning candidates from the robust genes (Open Targets queries by 64a and 64b) | **64, 64a, 64b** | scripted, run |
| 35 | Cohort context and a signature selected out of sample; meta-analysis estimator; numbered supplementary tables | **65, 65b, 66, 67** | scripted, run |

Re-run check: steps 31–35 reproduce the tables of the analysis (modules identical; `Table_Y1`, `Table_Y5` identical;
measurement model 0.96 [0.51, 1.34] against 0.96 [0.51, 1.37], the difference is the bootstrap seed).

## Numbers that changed with the single meta-analysis function

The meta-analysis was implemented three times with small differences. With `ext_common.dl_meta` the headline counts are:
unadjusted fibrosis 2,076 (table of block 4: 2,077), unadjusted NAS 460 (461), adjusted fibrosis 39 (40), adjusted NAS 399 (399).
Use `results/rerun/b21/Table_D2_two_axes_summary.csv` from now on.


## After external review (ext-v0.5.0)

- **The robust label depends on the estimator of uncertainty** (step 40). Of 399 activity genes and 39 adjusted fibrosis genes, 118 and 4
  keep the label in all eight leave-one-cohort-out rounds, and none passes FDR < 0.05 with the modified Hartung-Knapp test (with k = 8
  the smallest attainable FDR is 0.25). The sign is the same in all eight rounds for 386 and 38. Gene lists are therefore sets of
  consistent direction, not lists of individually significant genes; conclusions rest on set-level replication (held-out cohorts,
  external cohort, chromatin, protein, permutation null). Scores from the 118-gene core agree with the full set (rho 0.92 to 0.97).
- **Step 37** no longer lets the held-out cohort enter the expression filter or the module definition. The composition panel keeps
  rho 0.26 to 0.68 with stage in 8 of 8 held-out cohorts; only 7 of its 20 genes are in all eight fold panels, so the test validates the
  procedure. Activity panels are unstable across folds and the inflammatory-matrix panel has 3 to 20 genes whatever its nominal size.
  Scores need a fixed reference: `Table_P4` shows that half a cohort as reference reproduces the score (rho 0.998).
- **Step 36** now varies how much of the treatment effect the score registers and uses the reliability of the 20-gene panel:
  from 28 per arm (full score, full response) to 110 (half response) and 174 (panel, half response), against 63 for the binary endpoint.
- **Step 34**: undefined bootstrap resamples are excluded from the denominator and their share is reported (`Table_W4`).
- **Step 19**: the docstring lists the files the script writes (R0, R1).
- **Main pipeline, `scripts/05`**: neighbourhoods "within one TAD" counted the label -1 (outside every domain) as a domain. The
  That fix was itself wrong and is superseded by point 1 of the second external review below.

## Steps 41 to 43 (ext-v0.6.0)

**Error corrected.** Step 34 of earlier versions took the treatment arm of GSE150026 from the letter in the sample name
(`X01N`, `X02M`). That letter is not the arm. The arm is now read from the GEO record (`metadata/GSE150026_samples.csv`:
18 tesamorelin, 21 placebo). Only the row "tesamorelin vs placebo" of `Table_W2` changes; persistence, the measurement model and
the panels use all 39 pairs and are unchanged. The as-run block 6 already used the GEO record.

**Step 41, per-gene change within patients** (`results/rerun/b41`). One moderated-t implementation for the three paired cohorts.
- GSE83452 is now analysed as pairs, with the change of scan batch inside the pair as covariate (follow-up arrays were often
  scanned in another batch than the baseline). Genes with FDR < 0.05: bariatric surgery 2,791, diet 21, NASH vs no NASH at
  baseline 0. The unpaired block-11 analysis gave 4,833 and 325.
- Both interventions move the activity genes against the disease direction (rho with the activity axis: diet −0.19, surgery −0.26).
  Diet lowers the inflammatory-matrix module (89 % of M3 genes down) and leaves the secreted-protein module unchanged; surgery
  lowers M3 (93 % down) and restores M1 (86 % up).
- Tesamorelin against placebo: no gene with FDR < 0.05 and no reversal of the activity genes (rho +0.12).
- Untreated pairs: the change per point of NAS follows the modules (M3 80 %, M1 87 % of genes in the expected direction); no
  single gene reaches FDR < 0.05. (These percentages are those of the step-21 model; since ext-v0.10.0 the modules for this test are
  built without GSE193066 and the figures to quote are in the section on the primary model.)

**Step 42, genetic direction reviewed gene by gene** (`results/rerun/b42/Table_F7`). 34 gene-trait rows, 27 genes.
- Not interpretable (coding or splice variant of the same gene in the credible set): HSD17B13 (rs72613567, posterior 0.90),
  PNPLA3 (K434E), GCKR (P446L), FRK (G122R), GPAM for liver fat (I43V). For HSD17B13 the eQTL sign ("higher expression lowers ALT",
  66 of 66 colocalisations) is the opposite of the established genetics; the rule removes it.
- Inconsistent signs across tissues, QTL types or traits: APOL3, BLOC1S2, CNGA1, FGF7, GLDC, GPAM, HSD17B11, INSR, PIGV.
- Supported (liver colocalisation or loss-of-function burden; direction for ALT, not an indication to intervene): STARD10 and TNFRSF10B (up in disease, higher activity raises ALT),
  DMTN and TM6SF2 (up in disease, protective), SLC12A2 (down in disease, harmful when high).
- Suggestive (consistent, no liver tissue): DHRS9, GINS1, LPL, PKLR, TP53INP1, ATRAID, CRIM1, NIPSNAP2, MTCH2, PEPD.
`--fetch` downloads the three input tables again from the public Open Targets API.

**Step 43, shared patients** (`results/rerun/b43`). 81 autosomal genes whose expression is fixed within a person (test-retest
above 0.8 in two trial cohorts); identity score = correlation across those genes minus the hubness of the samples.
- Between cohorts (13 cohorts, 78 pairs of cohorts, GSE225740 included): largest score 0.19, threshold 0.29, no pair above it.
- Within cohorts: 2 pairs in GSE130970, 3 samples plus 1 pair in GSE135251 and 5 pairs in GSE193066 look like the same person or
  a first-degree duplicate (`Table_K3`). They are 11 of 1,323 samples and were not removed.
- Labelled pairs of GSE193066: in three (HUnafld035, 038, 039) the two biopsies do not correlate (r −0.05 to 0.04) and in two of
  them another sample matches one of the biopsies. Without them the measurement model does not change (composition persistence
  0.84, composition at first biopsy against stage at second 0.49, stage reliability 0.18; `Table_K6`).

## Primary model and second paired cohort (ext-v0.7.0)

**Step 44, primary model** (`results/rerun/b44`, `intermediate/primary_per_cohort.pkl`). pyDESeq2 in the five cohorts with counts
and a moderated linear model in the three without, with the long-gene index as covariate and the 421 marker and IEG genes fitted
but not tested. Run here on 2026-12-04; it replaces `two_axes_per_cohort.pkl` as the source of the headline numbers.
Steps 21b, 31, 32, 34, 35 and 40 were re-run on it (`results/primary/bNN`).

| | step 21 | primary model | keeps the label in all leave-one-cohort-out rounds | modified Hartung-Knapp |
|---|---|---|---|---|
| fibrosis stage, not adjusted (composition) | 2,076 | 1,567 | 843 | 391 |
| fibrosis stage, composition-adjusted | 39 | 61 | 7 | 0 |
| NAS, not adjusted | 460 | 579 | 181 | 0 |
| NAS, composition-adjusted (activity) | 399 | 440 | 134 | 0 |

- The stage association is attenuated by the composition scores: for the 1,567 genes the adjusted effect is a median of 27 % of
  the unadjusted one (step 48). The fall from 1,567 to 61 robust genes is a change of classification, not the size of that
  attenuation: 49 of the 61 were in the first list, 12 enter after adjustment, and 96 of the 1,567 still have FDR < 0.05.
  391 composition genes pass the strictest meta-analysis.
- The activity axis is a set-level result. No single activity gene passes modified Hartung-Knapp; the sets replicate when genes
  are selected in seven cohorts and tested in the eighth (A ~ NAS 0.25 and C ~ stage 0.43, 8/8). For the module scores the
  figures of step 35 (I ~ NAS 0.28, H ~ NAS 0.17) used modules built with all eight cohorts; with modules also built without the
  held-out cohort they are 0.15 and 0.13 in the six folds where four modules form (step 48).
- Modules re-derived on the primary model: the inflammatory-matrix module (47 of 69 genes shared with the earlier M3) and the
  long-gene module (77 of 123) are stable. The other two are not: the new first cluster is a ribosomal-protein module (47 genes,
  all down) and the second mixes 109 up and 37 down genes, among them 28 of the earlier secreted-protein module. **The module
  names in `results/primary/b31` are those of step 21 and do not describe the new clusters 1 and 2**; step 31 has to name
  modules from their content, and the hepatocyte contrast H = M2 - M1 stays exploratory.
- Paired cohorts with the new sets: composition persistence 0.76, 0.65, 0.55, 0.43 and 0.51; measurement model in GSE193066:
  stability 0.91 [0.51, 1.23], reliability of the composition score 0.84 [0.59, 1.25], of stage 0.20 [-0.09, 0.51].

**Step 45, second cohort with repeated histology: ATLAS** (Boel et al. 2025, Commun Med; `results/rerun/b45`). GEO has no second
untreated cohort with paired genome-wide liver RNA and histology (GSE182060 has 78 pairs but a 202-gene panel and no stage;
GSE68421 has 16 pairs without histology). ATLAS has stage and NAS at up to three biopsies per patient, a liver proteome at the
first biopsy and plasma proteomes at the first and follow-up visits.

| | GSE193066, untreated (n 58) | ATLAS, follow-up (n 41) | ATLAS, no surgery (n 30) | ATLAS, to surgery (n 27) |
|---|---|---|---|---|
| same stage | 48 % | 59 % | 57 % | 70 % |
| weighted kappa | 0.18 (-0.09 to 0.43) | 0.61 (0.31 to 0.78) | 0.62 (0.27 to 0.80) | 0.61 (0.29 to 0.82) |
| SD of the change / sqrt 2 (stages; upper bound of staging error) | 0.65 | 0.44 | 0.42 | 0.51 |
| improved by one stage or more, among F1 or more | 26 % (15/58) | 20 % (5/25) | 11 % (2/19) | 11 % (2/19) |

- **The low reliability of stage in GSE193066 (0.19) does not generalise.** In ATLAS repeated staging agrees much better, and
  the plasma measurement model gives a reliability of stage of 0.74 to 1.01 depending on the penalty of the plasma score
  (`Table_V3`). That model is weakly identified: only 18 %, 54 % and 61 % of bootstrap resamples give a stability and two
  reliabilities between 0 and 1.
- **The advantage of the molecular score over the first stage does not replicate.** In GSE193066 the composition score of the
  first biopsy predicts the later stage better than the first stage (0.49 against 0.19; difference 0.30, -0.02 to 0.60). In ATLAS
  the composition score of the liver proteome predicts it worse than the first stage (0.56 against 0.80 to the biopsy at surgery,
  difference -0.25, -0.54 to -0.01; 0.24 against 0.59 to follow-up, difference -0.36, -0.74 to -0.05).
- What both cohorts share: the stage differs between two biopsies of the same patient by an SD of 0.6 to 0.9 stages, and 11 to
  26 % of patients with fibrosis have a lower stage at the later biopsy without an effective treatment. How much of this is
  staging error and how much true change cannot be separated: SD / sqrt 2 (0.42 to 0.65 stages) is an upper bound of the error
  of one staging, valid as an estimate only without true change.
- The two cohorts differ in tissue (FFPE against fresh), molecular layer (RNA against protein), range of stage (F1 to F3 against
  mostly F0 to F2) and reading of the biopsies; the comparison cannot separate these.

**Step 46, targets and drugs on the primary model** (`results/rerun/b46`).
- Of 156 targets of drugs in phase 2 or later for MASLD/MASH, 116 are tested in bulk liver; 40 are not (GLP1R, GIPR, CNR1, LOXL2,
  SLC10A2 among them: low expression in liver, or marker genes). 19 % of the tested targets are composition genes against 11.9 %
  of all genes (odds ratio 1.75, P 0.029); 4.3 % are activity genes against 3.3 % (P 0.44). Targets of phase 3 or approved drugs
  show no enrichment on either axis.
- Most late-stage targets are on neither axis (FXR, PPARA/D/G, GCGR, KLB, FGFR4, ACACA, MAP3K5, SLC5A2): their expression does not
  change with stage or NAS. THRB, the target of resmetirom, is a composition gene (falls with stage, z -5.7), so an agonist acts
  against the disease direction. Activity genes with a drug in MASLD/MASH: DPP4, DGAT1, CCR5 (up) and GHR, ATP1B2.
- Semaglutide has no target in the liver, but its serum footprint follows the activity axis: 37 of 48 proteins that fall in serum
  with semaglutide are higher in liver with NAS (P 2e-4, robust activity genes 5), and 8 of 9 that rise are lower with NAS.
- Candidates on the activity axis, ranked by independent lines of support (stable to leaving out any cohort, reversed by surgery
  or diet, genetics, druggable, serum change with semaglutide): 28 genes with three or more. Four lines: APOF, CDNF, SERPINC1
  (down in disease, restored by surgery, rise with semaglutide) and TP53I3 (up, reversed by surgery and diet, falls with
  semaglutide). Three lines with a concordant genetic direction for ALT, MASLD or liver fat: PKLR, LPL and ATRAID. A colocalisation is a
  hypothesis of mediation for that trait, not evidence that changing the gene improves fibrosis.

**Step 47, the two axes at protein level** (`results/rerun/b47`). Same design as step 44 on the liver proteomes of ATLAS
(58 biopsies) and of Niu et al. 2022 (15 controls, 20 NASH, 10 cirrhosis) and on the plasma proteome of ATLAS (136 samples);
marker proteins are fitted and not tested.

| liver proteins | not adjusted | composition-adjusted |
|---|---|---|
| ATLAS, fibrosis stage, FDR < 0.05 (P < 0.01) | 87 (191) | 0 (42) |
| ATLAS, NAS, FDR < 0.05 (P < 0.01) | 132 (430) | 102 (386) |
| Niu, cirrhosis vs NASH, FDR < 0.05 | 2,650 | 98 |
| Niu, NASH vs control, FDR < 0.05 | 75 | 39 |

- The result of the transcriptome holds in protein, in two cohorts: the association with fibrosis disappears when the
  composition scores enter the model (ATLAS 87 to 0; Niu 2,650 to 98, a loss of 96 %), and the association with activity stays
  (132 to 102; 75 to 39).
- Direction agrees with the RNA axes of the primary model: 67 % of 601 composition genes (ATLAS) and 78 % of 640 (Niu) change in
  the same direction as protein; 71 % of 216 activity genes (ATLAS) and 74 % of 207 (Niu). Sign tests from 1e-10 to 1e-49.
- Plasma: 13 proteins follow NAS at equal stage (CTSD, VTN, ALDOB, F9, AFM up; ADIPOQ, GSN, PON3, APOF, GPX3 down) and one follows
  stage at equal NAS (C7). The plasma change of a protein does not follow its change in liver (rho 0.07, 228 proteins).
- Candidates of step 46 with protein support: TP53I3 rises with NAS in the liver proteome (FDR 0.04) and APOF falls with NAS in
  plasma (FDR 0.013). Eleven activity genes pass FDR < 0.05 in the liver proteome in the RNA direction (CAPG, FBXO2, FOLR2, GPD1,
  HDAC6, HSD17B11, LAMP2, SHTN1, TP53I3, TYMP, YWHAH).

## Second external review (ext-v0.9.0)

1. **Table S5k of the main pipeline.** The fix of ext-v0.5.0 dropped observed neighbourhoods with no gene in a domain and kept
   random windows in that situation. `scripts/05_composition_distance_tads.py` now applies the same condition to both. The
   review computed 53.9 % observed against 53.7 % expected (P 0.51): **there is no enrichment of neighbourhoods within one TAD.**
   Step 05 needs the intermediate `K_tad.pkl` and was not re-run here; `audit_numbers.py` now checks observed / chance = 1.
2. **Modules in held-out validation** (`rerun/b48/Table_RV1`, `RV2`). With modules built without the held-out cohort, four modules
   form in 6 of 8 folds; H ~ NAS 0.127 (0.058 to 0.197) and I ~ NAS 0.152 (0.045 to 0.259), both 6/6. A ~ NAS 0.248 and
   C ~ stage 0.430 do not use modules (8/8). Steps 37 and 41 still take the modules of all cohorts; see the note under step 41.
3. **Null under the design of the primary model** (`Table_RV3`). Linear model with the long-gene index, markers not tested,
   permutation of residuals of the model without NAS: 444 robust genes observed, median 0 and maximum 1 in 30 permutations.
   `Table_Z3` of step 35 tests the model of step 21. The pyDESeq2 fits of step 44 have no permutation null of their own.
4. **ATLAS.** Wording corrected above: the SD of the change is not an estimate of staging error, and the plasma model is weakly
   identified. The advantage of the transcriptomic score in GSE193066 has an interval of -0.02 to 0.60, and ATLAS compares a
   proteomic score: the two comparisons are not the same test.
5. **Attenuation** (`Table_RV4`). Fibrosis stage: adjusted / unadjusted effect 0.27 (bootstrap over genes 0.26 to 0.28; 0.22 to
   0.29 leaving one cohort out), 16 % of genes keep more than half of the effect, 11 % change sign. NAS: 0.79 (0.77 to 0.80),
   92 % keep more than half. Marker scores do not separate cell number from cell state.
6. **Genetics.** The readings of step 42 are now statements of direction for the trait of the credible set
   ("concordant" / "discordant"), without "inhibit" or "restore".

**Step 49, a second plasma proteome** (De Nardo et al. 2025, 160 patients, trend no pathology < MASL < MASH; `rerun/b49`).
Of the 13 plasma proteins that follow NAS in ATLAS, 8 are measured; 7 go in the same direction and 5 replicate with P < 0.05
(APOF, AFM, VTN, F9, SERPINF1). Over 190 shared proteins the non-depleted measurement agrees with ATLAS (rho 0.30, P 3e-5); the
enriched measurement does not (rho -0.09). No further liver-tissue proteome could be added: the PRIDE file server is not
reachable from the analysis machine, and the candidates need their processed tables supplied by hand.

## Everything on the primary model (ext-v0.10.0)

`results/primary/bNN` now holds steps 21b, 31 to 41, 43 and 46 run on `intermediate/primary_per_cohort.pkl`, with three changes
asked for by the second review:
- **Modules are named by rule** (step 31): M1 mostly down, smaller; M2 mostly up, larger; M3 mostly up, smaller; M4 mostly down,
  larger. Their content is in `b31/Table_X1b`: M1 is ribosomal and translation genes (38 % of its 47 genes, median length 6 kb),
  M2 hepatocyte lipid metabolism (PPARA, SREBF1 and HNF4A targets), M4 long genes (median 93 kb). M3 keeps 47 of the 69 genes of
  the earlier inflammatory-matrix module; the score tables still print the earlier names of M3 and M4.
- **No fall-back to the modules of all cohorts.** Step 37 gives no M3 or M2 - M1 panel in a fold without four modules (6 of 8 folds
  have them); step 41 builds the modules for the untreated pairs without GSE193066.
- **Null with the fits of the primary model itself** (step 50, `rerun/b50`): NAS permuted within cohort and stage, pyDESeq2 refitted.
  The table lists the permutations finished here; the script resumes and takes the number of permutations as an argument.

Numbers that the manuscript should quote from `results/primary`:
- Cross-section (b33): A ~ NAS 0.32, M3 ~ NAS 0.28, M2 - M1 ~ NAS 0.16 (8/8). External GSE225740: M3 rho 0.53 with NAS,
  composition rho 0.60 with stage.
- Paired cohorts (b34): composition persistence 0.76, 0.65, 0.55, 0.43, 0.51; measurement model in GSE193066: stability 0.91
  [0.51, 1.23], reliability of the score 0.84 [0.59, 1.25], of stage 0.20 [-0.09, 0.51].
- Panels (b37): composition, 20 genes, rho 0.52 with stage in held-out cohorts (0.35 to 0.65, 8/8). M3 and M2 - M1 panels:
  0.19 and 0.21 with NAS, positive in 5 of 6 folds; not ready.
- Interventions per gene (b41): bariatric surgery 2,791 genes and diet 21 with FDR < 0.05; rho with the activity axis -0.25 and
  -0.17. Surgery reverses M3 (95 % of its genes down) and M2 (75 %); diet reverses M3 (93 %) and M2 (82 %). Untreated pairs, with
  modules built without that cohort: change per point of NAS follows M1 (81 %), M3 (67 %) and M4 (67 %), not M2 (53 %).
- Sample size (b36) still takes the staging error of GSE193066 as one of its two calibrations. After step 45 that calibration
  is one cohort's value, not a general one; the table is a conditional projection.
- `Table_Z2` of step 35 kept the modules of all cohorts for H and I until ext-v0.13.0; see the repository review below.

## Chromatin, reversibility, mechanism and integrated targets (ext-v0.11.0)

**Step 50, null with the fits of the primary model**: 10 permutations of NAS within cohort and stage with pyDESeq2 refitted:
median 0 and maximum 8 robust activity genes, against 440 observed.

**Step 51, the two axes in chromatin** (H3K27ac, 99 biopsies, GSE267119; cell-type scores from peaks accessible in one cell type
of a liver multiome; `rerun/b51`).

| | not adjusted | cell-type-adjusted | adjusted / unadjusted effect |
|---|---|---|---|
| peaks with FDR < 0.05, fibrosis stage | 17,894 | 0 | 0.23 (0.13 to 0.46 over patients) |
| peaks with FDR < 0.05, NAS | 2,944 | 2,434 | 0.91 (0.81 to 0.99 over patients) |

Promoter acetylation follows the RNA axes: 82 % of 970 composition genes and 77 % of 304 activity genes in the same direction.
The same contrast now holds in three layers: the cell-type scores absorb 73 % of the fibrosis effect in RNA, 77 % in H3K27ac and
all significant stage proteins in two proteomes, and 21 % and 9 % of the NAS effect. No second chromatin cohort with histology
was found in GEO; the candidate for an epigenome replication is DNA methylation (GSE180474, 341 livers with fibrosis stage).

**Step 52, reversibility** (GSE83452; `rerun/b52`). Shifts are expressed in the histological units of the primary model: the
number of NAS points, or fibrosis stages, that would move the same genes by the same amount. The disease effect is estimated
in patients without a second biopsy, so it shares no sample with the change.

| programme | gap NASH - no NASH | surgery, NASH resolved (n 14) | diet, NASH resolved (n 6) | diet, NASH persists (n 16) |
|---|---|---|---|---|
| activity, NAS points | 1.17 (0.36 to 1.94) | -3.68 (-4.73 to -2.91) | -0.64 (-1.31 to -0.12) | -0.32 (-1.31 to 0.85) |
| module M3, NAS points | 1.37 (0.19 to 2.48) | -6.53 (-7.68 to -5.22) | -1.48 (-2.46 to -0.34) | -1.06 (-2.68 to 0.61) |
| module M2, NAS points | 1.36 (0.19 to 2.40) | -3.95 (-5.15 to -2.99) | -0.39 (-1.38 to 0.95) | -0.70 (-2.06 to 0.88) |
| composition, fibrosis stages | 0.36 (0.03 to 0.75) | -0.29 (-0.54 to -0.09) | -0.06 (-0.36 to 0.59) | 0.13 (-0.14 to 0.40) |

- The activity programme is reversible within a year and the size of the reversal follows the outcome: several NAS points after
  surgery, under one point after diet with resolution, none measurable when NASH persists.
- Composition moves by a third of a stage after surgery and not at all with diet. Expressed as a fraction of the baseline gap this
  is 0.82 or 2.18 depending on the reference used for the gap (`Table_RM1`): the fraction is not a quantity to quote.
- The ratio change / gap (reversal fraction) is in `Table_RM1`; the gap in this obese cohort is small and its interval wide, so
  the ratios are unstable (after surgery 3.15, interval 1.81 to 10.31: beyond the level of obese patients without NASH and
  outside the range of an exponential relaxation). No half-time is reported: in no group do R and its interval lie within 0 to 1.
  The data show a fall between biopsies, not how long it takes. The changes in units are the robust quantity. Microarray compression makes them lower bounds.

**Step 53, mechanism across layers** (`rerun/b53`).
- GSEA (Hallmark): the activity axis is lipid and sterol metabolism (fatty acid metabolism, peroxisome, adipogenesis, cholesterol
  homeostasis, bile acid metabolism, mTORC1), with support in the Niu proteome and reversed by surgery. The inflammatory sets
  (TNF-NFkB, IL6-JAK-STAT3, allograft rejection, EMT) belong to the composition axis in cross-section and fall after surgery.
- Regulons (CollecTRI, the successor of DoRothEA): SREBF2, MLXIPL (ChREBP) and SREBF1 lead the activity axis, with support in
  protein (Niu, t 4.3 and 4.5 for the SREBFs), in promoter H3K27ac (3.4 and 3.5) and with reversal after surgery (-4.2 and -4.0).
- Co-expression network on composition-adjusted residuals (4,000 genes, 14 modules): N3 (372 genes; cholesterol synthesis and
  cell cycle; SREBF1/2 and E2F regulons; hubs ME1, IDI1, SQLE, FDFT1, HMGCS1, ELOVL6, DHCR7) rises with NAS in 8/8 cohorts and
  falls after surgery. N4 (185 genes; PLIN1, FNDC5, CES3, ENO3, INHBE, CEBPA) rises with NAS and falls with stage (6/8 cohorts). N7 (117 genes;
  glucocorticoid and fasting programme: TAT, PPARGC1A, PER1, KLF15, KLF9, TSC22D3; NR3C1 regulon) falls with NAS.

**Step 54, integrated targets** (`rerun/b54/Table_T8`, `Fig_integrated_targets.png`). Eight lines of evidence for the 440 activity
genes (they are not all independent: liver and plasma proteomes of ATLAS come from the same patients, and stability to leaving a
cohort out uses the RNA data that selected the genes). Five layers: ACOT12, APOF, TP53I3. Four: GCAT, AMDHD1, P4HA1, PPIF, CES1, PKLR, ENO3, NT5E, MYH10, ME1, CD151, CDNF,
SERPINC1, ACAT1, PEPD. Of the activity genes measured in each layer, 32 % have support in liver protein, 22 % in promoter
H3K27ac and 11 % in plasma. A count of layers ranks hypotheses; it is not evidence of benefit from intervention.

## Known limits (see also `results/rerun/b35`)

1. "Composition" means cell-type programmes: markers and deconvolution in bulk tissue cannot separate cell number from cell state.
2. Modules and the hepatocyte contrast H = M2 − M1 were defined after looking at the data; results that rest on them are exploratory.
   With genes and modules selected in seven cohorts and tested in the eighth they keep a third to a half of the size seen with
   modules of all cohorts (`primary/b35/Table_Z2`, `rerun/b48/Table_RV1`), and the partition into modules changes with the gene filter.
3. The primary model (step 44) is the source of the headline numbers, and `results/primary` holds every step re-run on it
   (ext-v0.10.0). `results/rerun/b21` to `b43` and `results/blockN` are the earlier model and are kept as the record. Step 46 mixes the primary model with tables of steps 41 and 42
   and of blocks 5 and 7, which predate it.
4. Five cohorts enter the meta-analysis with pyDESeq2 and three with OLS (no raw counts).
5. The measurement model with liver RNA has one cohort of 58 untreated pairs, and its two clinical conclusions do not replicate
   in ATLAS (step 45); the activity side is not identified (intervals from −0.8 to 0.9,
   reliabilities above 1 in `Table_W4` are artefacts of that).
6. Step 43 finds no patient shared between cohorts, but its power is low for FFPE cohorts (19 of 58 labelled pairs of GSE193066
   pass the threshold that all 58 pairs of the two fresh-frozen trial cohorts pass). Step 42 sets the direction aside whenever a
   coding or splice variant of the gene is in the credible set; the published directions in its `KNOWN` table still need their
   references checked before they are cited.
7. Step 36 assumes that a drug that lowers true fibrosis moves the composition score in proportion; no trial of an effective
   drug has tested this. The saving in sample size goes from none to about 18-fold depending on the error of staging and on the
   reliability of the composition score; with the staging agreement of ATLAS it is 3-fold at the point estimate and 10-fold at the lower limit of that agreement
   (`primary/b36/Table_T1`, `Table_T3`, `Table_T4`). These are scenarios of the model, not estimates.
8. Step 37: the 20-gene composition panel holds in held-out cohorts and in FFPE pairs; the reduced inflammatory-matrix and
   hepatocyte panels lose performance in FFPE pairs and are not ready (`Table_P3`).
9. Step 38: the long-range positional structure of the composition-adjusted fibrosis effect disappears when the long-gene index
   is a covariate (band above 300 genes: z 3.9 to 1.1). Gene length is itself organised along the genome, so long-wavelength
   positional signals need this control. The scores come from the same expression as the spectra: association, not cause.
10. Step 39: the long-gene index is not associated with stage (rho -0.05), so it does not explain the stage effects of the main
    pipeline; it is the largest source of variation of the log spectra between samples. Composition explains the stage effect on
    the offset and on the exponent of most chromosomes (11 to 4); chromosome 5 keeps its effect under every model.
11. Block 5 and part of blocks 12 and 13 are not scripts. Their code in `asrun/` uses scratch paths and service clients of the session.

## ext-v0.12.0: DNA methylation with advanced fibrosis (step 55)

Cohort: GSE180474, 341 liver samples of 325 individuals on the EPIC array, no fibrosis (210 individuals) against stage 3, 3-4 or 4 (115).
The series has no NAS, so only the fibrosis contrast is repeated. Input: `GSE180474_MatrixProcessed.csv.gz` from the series
supplementary files, hg38 probe coordinates from github.com/zhou-lab/InfiniumAnnotationV1 (`Anno/EPIC/EPIC.hg38.manifest.tsv.gz`).

- `55_composition_in_methylome.py`: model without and with six cell-type methylation scores (CpGs inside regions accessible in exactly
  one cell type of GSE296875). CpGs with FDR < 0.05 for advanced fibrosis: 361,257 of 547,413 without the scores, 4,389 with them
  (with the quality control and the array effect of ext-v0.14.0; 368,255 and 10,516 of 589,562 before).
  Median ratio adjusted / unadjusted effect 0.039. Promoter methylation follows the RNA fibrosis effect with the expected opposite sign
  (rho -0.22; 67.1 % of 1,464 robust RNA genes).
- `55b_methylome_random_score_control.py`: six scores from random CpGs leave a ratio of 0.66 (0.39 to 0.87 in 20 draws); the first
  principal component of the other CpGs leaves 0.01. The cell-type scores explain 72 % of the fibrosis variance.
- `55c_methylome_figure.py`: `Fig_methylome_composition.png` and the scores per individual.

Limit of this step: the cell-type scores coincide with the main axis of variation of the methylome, and the design compares extreme
groups. The data show that the fibrosis signal lies on one axis that maps to cell-type-specific regulatory regions; they do not
separate a change in cell proportions from a change inside the cells along that same axis.

Search for advanced stages (2026-12-04): GEO has no bulk chromatin cohort of patient liver with stage 4 (GSE267119 ends at F2-3;
GSE281367 and GSE298719 are single-nucleus with few donors). Liver proteomes with cirrhosis: Niu 2022 (PXD027722, already in step 47).
Other methylation series with advanced fibrosis for a later replication: GSE31803 and GSE49542 (450K), GSE48325.

## Repository review (ext-v0.13.0, 2026-12-04)

State of the public repository at the review: commit dfc721d, tag ext-v0.11.0; scripts and tables identical to the package.

**Corrected**
- **Step 35, `Table_Z2`.** H and I were scored with the modules of all eight cohorts, so the table was not a held-out test of the
  modules although the README said so. Modules are now built without the held-out cohort (`ext_common.modules_from`). On the
  primary model: A ~ NAS 0.248 (8/8) and C ~ stage 0.430 (8/8) are unchanged; H ~ NAS 0.116 (6/6 folds with four modules),
  I ~ NAS 0.128 (5/6). Step 48 gives 0.127 (6/6) and 0.152 (6/6) for the same test: the two steps filter genes differently and in
  one fold (GSE192959) the Ward partition changes (module sizes 112/119/98/127 against 69/178/113/96). The module scores are
  therefore quoted as a range, 0.12 to 0.15 SD per NAS point, and the modules stay exploratory.
- **Step 36.** The stability of the latent variable was fixed at 0.96 (model of step 21) also in the run on the primary model,
  whose estimate is 0.91; it is now an argument. A third calibration of staging error uses the repeated biopsies of ATLAS
  (Spearman 0.58): for a true effect of 0.5 SD, n per arm is 92 for the 1-stage endpoint against 31 for the composition score
  (3-fold); with the calibration to GSE193066 it is 545 against 31 and with the placebo rate of trials 60 against 31.
- **Score labels.** Tables of `results/primary` and steps 37, 38 and 43 printed the names of the step-21 modules
  ("inflammatory-matrix", "secreted-protein"). They now print the rule names (M1 to M4). Labels only; no number changes.
- **Step 54** wording: the eight layers are lines of evidence, not independent tests.
- `run_extension.sh`: the block of step 55 used paths relative to the working directory; it now uses the same variables as the rest.

**New control: step 56, specificity of the composition scores** (`rerun/b56`). The central result (the stage effect disappears with
the composition scores and the NAS effect stays) had no control for the trivial explanation that any six covariates built from
the data absorb the main axis of variation.

| scores in the adjusted model | RNA, stage effect left | RNA, NAS effect left | H3K27ac, stage | H3K27ac, NAS |
|---|---|---|---|---|
| six composition scores | 0.28 (0.15 to 0.53 over cohorts) | 0.79 (0.65 to 0.90) | 0.23 | 0.91 |
| six scores from random features | 0.74 (0.52 to 0.83) | 0.85 (0.77 to 0.89) | 0.73 (0.45 to 0.93 over draws) | 0.92 |
| first principal component | 0.86 (0.27 to 1.00) | 0.96 (0.65 to 1.00) | 0.25 | 0.99 |
| first six principal components | 0.21 (0.14 to 0.49) | 0.47 (0.23 to 0.76) | 0.15 | 0.35 |

(Values of ext-v0.14.0: scores and components are built from one random half of the non-marker features and the attenuation is
measured in the other half.) The composition scores remove the stage effect and leave the NAS effect in place; random scores
remove little of either; six principal components remove both. The attenuation is selective for stage in RNA and in chromatin.
It is not shown to be specific to the marker scores: in H3K27ac the first principal component alone gives the same pattern
(0.25 and 0.99). That the axis removed is a change in cell proportions follows from how the scores are defined, not from this
control, and needs an independent measurement of proportions in the same samples (histomorphometry, single-nucleus counts).
In the methylome (step 55) the NAS half of the control is not available.

**Open, not correctable from the extension**
- (Closed in ext-v0.19.0.) `results/tables/Table_S5k_neighbourhoods_within_one_TAD.csv` and supplementary figure S4 of the main
  pipeline were regenerated with the corrected `scripts/05`: 53.9 % of neighbourhoods of three genes or more within one TAD
  against 53.8 % by chance, P 0.52 (68.2 % against 70.4 % in the table of 2026-10-02). No enrichment, as before.
- `CHANGELOG.md` of the repository root had no entry for the extension; one is added in this version.
- (Closed in ext-v0.25.0.) Step 50 has 100 permutations of each of the three nulls (smallest attainable P 0.0099); see the
  section of ext-v0.25.0 at the end.
- Steps 47, 49, 51, 53 and 55 need files that `fetch_inputs.sh` does not download (supplementary tables of Boel 2025, Niu 2022 and
  De Nardo 2025; GSE267119; GSE296875; GSE180474; MSigDB Hallmark; CollecTRI). They run only when the variables ATLAS, CHROM,
  HALLMARK, COLLECTRI and METH are set; the README of each step lists the files.
- Block 5 and parts of blocks 12 and 13 are still as-run code (limit 11).

## Third external review (ext-v0.14.0, 2026-12-04; review of main at 20f5a23)

Six points, all reproduced and corrected.

1. **Step 36, persistence of the 20-gene panel.** The launcher passed 0.68 (model of step 21); with the primary model it is 0.62
   (`primary/b37/Table_P3`). With 0.62 the panel needs 54 per arm against 60 for the 1-stage endpoint (210 if it registers half of
   the effect). The default of the script and the launcher are now 0.62.
2. **Step 36, calibration to ATLAS.** The correlation of 0.58 comes from 30 patients, 3 of them in the range of the simulated
   trial (F2-F3). `Table_T4` repeats the calibration at the limits of its interval: at 0.28 the histological endpoint needs 314 per
   arm against 31 for the score; 0.79 cannot be reached by the model (error-free staging gives 0.77 with these cut-points). The
   3-fold saving is one scenario.
3. **Step 55, quality control.** Values with detection P > 0.05 are now set to missing before the filter (0.068 % of all values;
   no sample above 1 %), the general probe mask of Zhou et al. is applied, and the array enters every model as a fixed effect
   (44 arrays). The loader is `scripts/ext_meth.py`. CpGs tested 547,413 (589,562 before); associated with advanced fibrosis
   361,257 without the scores and 4,389 with them (368,255 and 10,516 before); median ratio 0.039 (0.006 before); the scores
   explain 72 % of the fibrosis variance; promoter against RNA rho -0.22, 67.1 % in the opposite direction. The conclusion does
   not change; every number of step 55 does.
4. **Step 56, same features on both sides.** Principal components and random scores were built from the features in which the
   attenuation was measured. They are now built from a disjoint half. The pattern holds (table above). The interpretation is
   narrowed: selective attenuation, not proof that the scores measure proportions.
5. **Steps 52 and 53, degrees of freedom and one-sided residualisation.** Step 52 took pairs - 1 degrees of freedom for the paired
   test although the fit has batch-change terms: activity genes reversed after surgery go from 124 to 119 of 351; the projections
   in histological units do not use those P values and are unchanged. Step 53 regressed a module score made of residuals on stage
   and NAS without the covariates; the covariates are now in that model and counted in the degrees of freedom. N3, N4, N7 and N5
   keep sign and significance with NAS (0.23, 0.21, -0.11, -0.08); N4 against stage is now 6/8 cohorts (8/8 before). N14 falls with
   stage more than before (-0.27, P 0.00026, 7/8 cohorts; -0.17 before; ext-v0.14.0 stated the opposite, by a misread of the table). Pathway and regulon tables and the integrated targets (step 54) are identical.
6. **Launcher.** Step 46 wrote to `b46` and step 54 read `primary/b46`, so a clean run stopped before steps 55 and 56. Step 46 now
   writes to `primary/b46`.

## Fourth external review (ext-v0.15.0, 2026-12-04; review of main at 99f8056)

1. **Launcher.** Steps 53 and 54 read tables of steps 47, 49 and 51, which run only with ATLAS and CHROM. They are now skipped
   without those inputs, and steps 55 and 56 are reached.
2. **N14.** Corrected above: the module falls with stage (-0.27, 7/8 cohorts).
3. **Step 36.** The persistence of the 20-gene panel is that of the model in use: 0.70 with the fits of step 21 (`rerun/b36`: 41
   per arm) and 0.62 with the primary model (`primary/b36`: 54 per arm). The launcher passes each explicitly. A calibration target
   above what the model can give is now skipped with a message also for the point estimate.
4. **Intervals of the attenuation.** Resampling features gives the precision of a median over many correlated features, not the
   uncertainty of the cohort. Steps 51 and 55 now also resample patients with the feature set fixed:

   | layer | effect left | interval over features | interval over patients |
   |---|---|---|---|
   | H3K27ac, stage | 0.23 | 0.22 to 0.23 | 0.13 to 0.46 |
   | H3K27ac, NAS | 0.91 | 0.91 to 0.92 | 0.81 to 0.99 |
   | methylome, advanced fibrosis | 0.039 | 0.038 to 0.040 | -0.006 to 0.091 |

   The intervals over patients are the ones to quote. For RNA the corresponding figure is the range over cohorts (0.15 to 0.53).
5. **Step 50, null.** Permuting NAS within stage keeps its relation with stage and breaks the one with the other covariates.
   A second null (`residual`) permutes the residuals of NAS given every other term of the adjusted model and adds them back to
   the fitted values. With it, 10 permutations give 0 robust genes and 0 genes with FDR < 0.05 in every draw, against 440 and
   1,274 observed (`rerun/b50/Table_RV6`). The within-stage null (median 0, maximum 8) stays as a control of exchange.
6. **Step 52, timing.** The table labelled R > 1 as "under one interval". A rate and a half-time are now given only when R and
   its whole interval lie within 0 to 1, which happens in no group. The 119 reversed genes and the changes in histological units
   stand; the time of reversal is not determined by these data.

## Fifth external review (ext-v0.16.0, 2026-12-04; review of main at 8be67e8)

1. **Step 50, no exact null.** The residual null puts NAS off its scale (0.3 to 21 % of the simulated values outside 0 to 8,
   by cohort) and treats residuals as exchangeable across stages. A third null (`strata`) permutes observed NAS values within
   cohort, stage and third of the NAS predicted from the other covariates (leave-one-out prediction). `Table_RV7` states what
   each null keeps of the relation between NAS and the covariates within stage (observed: 11.5 to 21.9 % by cohort):

   | null | keeps values on the scale | NAS within stage explained by covariates (range over cohorts) | robust genes in 10 draws (observed 440) |
   |---|---|---|---|
   | stage | yes | 3.4 to 20.5 % (below the observed in 7 of 8) | median 0, maximum 8 |
   | strata | yes | 8.7 to 19.1 % (below the observed in 7 of 8) | median 0, maximum 16 |
   | residual | no | 14.0 to 35.4 % (above the observed in 8 of 8) | 0 in every draw |

   The observed dependence lies between the nulls that stay on the scale and the one that does not. All three give counts far
   below the observed 440. None is an exact null of the adjusted model, and the result is quoted with the three.
   A first version of the strata null predicted NAS within each stage without leaving the patient out; the patient's own NAS
   entered the strata and the draws kept true signal (31 to 48 robust genes). It was replaced before release; the reason is in
   the code.
2. **Attenuation by range of fibrosis (steps 51 and 56).** The removal of the stage effect by the composition scores is driven by
   advanced fibrosis.

   | patients | RNA, stage effect left (cohorts) | RNA, NAS effect left | H3K27ac, stage, peaks of the whole cohort | H3K27ac, stage, peaks re-selected | H3K27ac, NAS |
   |---|---|---|---|---|---|
   | all stages | 0.27 (0.15 to 0.52; 8) | 0.80 | 0.23 | 0.23 | 0.91 |
   | up to F2 | 0.55 (0.27 to 0.92; 7) | 0.72 | 0.29 | 0.35 | 0.87 to 0.90 |
   | up to F1 | 0.58 (0.32 to 1.02; 6) | 0.74 | 0.37 | 0.74 | 0.86 to 0.87 |

   In H3K27ac up to F1 only 1,033 peaks pass P < 0.01 against 696 expected by chance and none passes FDR 0.05, so the
   re-selected set is mostly chance findings; the fixed set gives 0.37. In RNA, with the gene set fixed, more than half of the
   stage effect remains when the patients are restricted to F0-F2, and the contrast with NAS narrows (0.55 against 0.72).
   Consequence for the claim, as first written: "composition accounts for the signature of advanced fibrosis (F3-F4)". That
   wording went beyond the comparison and is replaced in the sixth review below.
3. **Launcher.** Optional variables are initialised empty; step 53 also requires COLLECTRI; step 55 also requires MANIFEST and CHROM.
4. **Step 52, denominator.** `Table_RM1` now gives the reversal fraction with two references (independent patients; the group's
   own baseline against patients without NASH). For composition after surgery they give 0.82 and 2.18. The fraction is not quoted;
   the change between biopsies in histological units and the 119 reversed genes are.
5. **Step 36, label.** "No true change" is now "no treatment": the latent burden drifts between biopsies also without treatment
   (SD 0.42 latent SD with stability 0.91).

## Sixth external review and stage-resolved trajectories (ext-v0.17.0, 2026-12-04; review of main at 43dc421)

1. **Step 50, strata null.** With leave-one-out predictions ranked together, a patient's NAS still reached the patient's own
   stratum through the predictions of the others. The strata now come from two-fold cross-fitting (each half of the cohort is
   predicted from a fit on the other half; thirds within half and stage), so a stratum never depends on the patient's own NAS.
   Ten draws: median 3 robust genes, maximum 44 (observed 440); genes with FDR < 0.05, maximum 257 (observed 1,274). It keeps
   4.7 to 19.5 % of the covariate relation by cohort (observed 11.5 to 21.9 %; within-stage null 3.4 to 19.4 %). It is a
   sensitivity analysis on the clinical scale and an approximate null, like the other two. Across the three nulls the largest
   count in any draw is 44, a tenth of the observed.
2. **Steps 51 and 56, range of fibrosis.** The sentence about F3-F4 is withdrawn: H3K27ac has 4 biopsies at F3 and none at F4,
   and the early RNA subsets included 45 controls without NAFLD. `Table_SC4` now gives each range with and without controls and
   the late range on its own (stage effect left after adjustment, median over cohorts; NAS in brackets):

   | patients | cohorts | stage effect left | NAS effect left |
   |---|---|---|---|
   | F0 to F4, no controls | 8 | 0.27 (0.15 to 0.53) | 0.80 |
   | F0 to F2, no controls | 7 | 0.55 (0.27 to 0.81) | 0.73 |
   | F0 to F1, no controls | 6 | 0.47 (0.32 to 0.89) | 0.76 |
   | F2 to F4 | 6 | 0.36 (0.25 to 0.54) | 0.79 |

   The attenuation depends on the range studied: it is largest over the whole range, and within either half a third to a half
   of the stage effect is left. In every range the scores remove more of the stage effect than of the NAS effect.
3. **Step 51, two counts.** `Table_K6c` estimated the variance moderation on the tested peaks only and `Table_K1c` on all peaks.
   Both now use all peaks: 17,894 in both tables; the ratios are unchanged.
4. **Step 52, intervals.** Each ratio is now followed by its own interval, and the gap of the group itself has one (pairs and
   reference patients resampled together). For composition after surgery that gap is 0.14 (-0.33 to 0.61), which is why the
   ratio of 2.18 has an interval from -13 to 18. Intervals now come from 4,000 resamples (they moved in the second decimal
   between runs of 500; diet with resolution has 6 pairs: activity -0.64, -1.31 to -0.12).

**Step 57, stage-resolved trajectories** (`rerun/b57`, `Fig_stage_trajectories.png`). Estimates by stage with their intervals,
without a significance filter; eight cohorts, patients with NAFLD. Slopes per stage, pooled (SD of the score; NAS in points):

| score | F0 to F2 | F2 to F4 |
|---|---|---|
| hepatocyte markers | -0.30 (-0.40 to -0.19) | -0.42 (-0.58 to -0.26) |
| stellate cell markers | +0.19 (0.08 to 0.29) | +0.48 (0.34 to 0.63) |
| cholangiocyte markers | +0.28 (0.19 to 0.37) | +0.60 (0.47 to 0.74) |
| macrophage markers | +0.16 (0.05 to 0.28) | -0.18 (-0.34 to -0.02) |
| lymphocyte markers | +0.26 (0.16 to 0.36) | +0.25 (0.05 to 0.44) |
| endothelium markers | -0.05 (-0.17 to 0.08) | -0.15 (-0.30 to 0.00) |
| inflammatory response | +0.25 (0.15 to 0.36) | +0.20 (-0.01 to 0.41) |
| TNFA signalling via NFKB | +0.27 (0.17 to 0.36) | +0.20 (0.05 to 0.35) |
| interferon gamma response | +0.20 (0.09 to 0.31) | +0.08 (-0.13 to 0.29) |
| epithelial-mesenchymal transition | +0.23 (0.13 to 0.32) | +0.44 (0.29 to 0.59) |
| fatty acid metabolism | -0.23 (-0.33 to -0.13) | -0.45 (-0.61 to -0.29) |
| activity score | +0.29 (0.16 to 0.43) | -0.42 (-0.57 to -0.27) |
| NAS | +0.89 (0.60 to 1.18) | +0.22 (-0.19 to 0.63) |

Reading (as revised in ext-v0.18.0, where the change of slope is tested directly). Composition changes from the first stage and
progressively. The change of slope at F2 is supported, after correction over the 15 scores, for the activity score (rises, then falls),
NAS (rises less from F2: late slope +0.22 points per stage, interval -0.19 to 0.63) and cholangiocyte markers (steeper).
For macrophage markers (rise, then fall) it is exploratory: nominal P 0.015, q 0.055. For stellate markers and the epithelial-mesenchymal programme the late
slope is larger but equal slopes are not excluded; the inflammatory programmes rise along the whole range without a detectable
change of slope. At equal NAS the early slopes of composition and inflammation remain (`Table_ST2`), and the
activity score no longer rises with stage (+0.02), as expected of a score defined by NAS. The activity score is built from
genes selected in these cohorts, so its trajectory is descriptive.

## Seventh external review (ext-v0.18.0, 2026-12-04; review of main at d0d0a50)

1. **Step 57, change of slope tested directly.** A hinge model per cohort (score ~ stage + max(stage - 2, 0); F2 patients enter
   once), pooled over the seven cohorts with patients on both sides (`Table_ST4`):

   | score | late minus early slope | P |
   |---|---|---|
   | activity score | -0.72 (-1.04 to -0.40) | 0.000008 |
   | NAS (points) | -0.87 (-1.47 to -0.26) | 0.005 |
   | cholangiocyte markers | +0.32 (0.11 to 0.52) | 0.002 |
   | macrophage markers | -0.33 (-0.59 to -0.06) | 0.015 |
   | stellate cell markers | +0.25 (-0.02 to 0.53) | 0.07 |
   | epithelial-mesenchymal transition | +0.24 (-0.10 to 0.57) | 0.16 |
   | interferon gamma response | -0.17 (-0.41 to 0.07) | 0.16 |
   | fatty acid metabolism | -0.16 (-0.39 to 0.07) | 0.18 |
   | inflammatory response | -0.10 (-0.33 to 0.14) | 0.42 |
   | hepatocyte markers | -0.05 (-0.28 to 0.17) | 0.65 |
   | TNFA signalling via NFKB | 0.00 (-0.23 to 0.23) | 0.98 |

   With q over the 15 scores (column added in ext-v0.19.0): activity score 0.0001, cholangiocyte 0.017, NAS 0.025, macrophage
   0.055, stellate 0.21. What changes at F2 is, first, metabolic activity (the score rises and then falls) and NAS (it rises less:
   the late slope is +0.22 with an interval that includes zero), then the ductular component (steeper). The reversal of
   macrophage markers is exploratory. The stromal acceleration is a trend in the expected direction, not an established change.
   Hepatocyte loss and inflammatory programmes are progressive along the whole range.
2. **Step 57, cohorts behind each point.** The figure prints the number of cohorts under each pooled point (7 for F1 to F3, 4 for
   F4) and adds the curve of the four cohorts with all five stages (GSE135251, GSE162694, GSE174478, GSE193080); the patterns are
   the same. The late segment is labelled "F2 on": `Table_ST2` says how many of its cohorts reach F4. All estimates are
   cross-sectional differences between patients.
3. **Step 50.** The cross-fitted strata null is approximate in two further ways: after a permutation the strata would no longer be
   the same if rebuilt from the permuted labels, and 157 of 812 patients sit in groups too small for thirds and are permuted
   within stage only. It stays a sensitivity analysis. With 10 draws per null the largest count was 44; that is not a bound
   (see ext-v0.19.0).
4. **Step 52.** Where the baseline gap admits zero the ratio has no bounded confidence set; the table now says "unbounded"
   instead of printing percentiles (composition, all three groups, with the gap of the group itself).

## ext-v0.19.0: supplement and citation closed (2026-12-04; review of main at e082513)

- Table S5k and supplementary figure S4 of the main pipeline replaced by the regenerated versions (see above).
- `CITATION.cff` carries the authors; the root README and the Makefile point to the inventory of external inputs that the README
  itself contains (the file `data/external/README.md` never existed in the tree).
- Step 57: `Table_ST4` has q over the 15 scores; two sentences corrected (NAS rises less from F2, it is not shown to fall;
  the reversal of macrophage markers is exploratory).
- Step 50, wording: the largest count of 10 draws per null (44) is not a bound. The figures to quote are those of 100 draws per
  null (median, 95th percentile, maximum, empirical P, mean null count over 440), to be filled from the run on the cluster.

## ext-v0.20.0: main figures and nomenclature (step 58)

`58_main_figures.py` draws the seven main figures of the manuscript from the tables of the extension, in the style of the figures
of the main pipeline (`rerun/b58`, PNG and PDF). Nothing is recomputed except the counts of biopsies per dataset and stage.

| figure | message | panels |
|---|---|---|
| 1 | two separable components | NAS by stage; datasets; stage and NAS effect per gene before and after the composition scores; effect left per cohort with controls; by range of stages; robust genes |
| 2 | two phases along fibrosis stage | composition markers; inflammatory programmes; activity, EMT, fatty acid metabolism; change of slope at F2 with P and q |
| 3 | the same contrast in other layers | counts by layer; effect left with intervals; liver proteome per protein; agreement with RNA; methylation scores per individual |
| 4 | what the activity component is | Hallmark sets and regulons across layers; co-expression modules |
| 5 | what reverts | scores per patient before and after; change in histological units; per gene after surgery |
| 6 | drugs on the two components | drug targets on the two components; per target; the drugs, target by target (26 targets that are robust genes of a component, with drug, phase and action) |
| 7 | candidates of the activity component | activity candidates and their lines of evidence; serum proteins that change with semaglutide |

Nomenclature. The cohorts were recruited and scored under the definitions of NAFLD and NASH (NASH CRN system: NAFLD Activity
Score, NAS, 0 to 8, sum of steatosis, lobular inflammation and ballooning; fibrosis stage F0 to F4). The manuscript uses MASLD and
MASH (Rinella et al. 2023), given the near-complete overlap of the two definitions; the cardiometabolic criteria of MASLD and the
alcohol thresholds of MetALD cannot be checked patient by patient in the public metadata. NAS keeps its name.

## ext-v0.21.0: layout of the main figures

Every main figure is 183 mm wide and at most 247 mm tall (Fig. 2, the tallest), saved at that exact size (no tight bounding box).
Panels are placed in inches from the top-left corner, so left edges and tops of a row coincide; the letters of the left column share
one x, the letters of a row one y. `finish()` in `58_main_figures.py` prints an audit per figure: text that leaves the page, text
that overlaps other text, text that enters another panel. All seven figures report none; pairs of diagonal labels are checked by eye.

Changes: the old Fig. 6 (320 mm tall) is now Fig. 6 (drugs) and Fig. 7 (activity candidates, semaglutide); `Fig6_targets.*` is
obsolete and can be removed (`git rm extension/results/rerun/b58/Fig6_targets.*`). Fig. 1B: layer labels no longer enter panel A.
Fig. 3A and 3E: shorter labels, n and P inside the bars. Fig. 4A and 4B: vertical column labels, colour bars on their own axes.
Fig. 5C: legend inside the panel. Fig. 6B: gene labels moved off the axis and off the points.

## ext-v0.22.0: robustness of the change of slope, NAS by component, covariates, curated drugs (steps 59 and 60)

Step 59 (`rerun/b59`, `SuppFig_hinge_robustness`) asks how far the change of slope at F2 of step 57 depends on its choices.

| question | result |
|---|---|
| position of the breakpoint (F1, F2, F3; AIC against a straight line in the 3 cohorts that fit the three) | F2 fits best for the activity score (-33.3; F1 -18.3, F3 -15.4), NAS (-23.4; -11.6, -16.0), cholangiocyte and macrophage markers; for the other scores no breakpoint improves on the line |
| leave one cohort out (7 cohorts) | activity score -0.62 to -0.86, largest P 0.001; NAS -0.68 to -1.04, largest P 0.056; cholangiocyte 0.25 to 0.40, largest P 0.065; macrophage -0.26 to -0.42, largest P 0.13 |
| age and sex in the model (6 cohorts, 513 patients; GSE135251 reports neither) | activity score -0.62 (P 0.001) to -0.48 (P 0.026); NAS -0.75 (P 0.056) to -0.63 (P 0.18); cholangiocyte 0.25 (P 0.065) to 0.19 (P 0.17) |
| body-mass index and diabetes (GSE281797 only, n = 94, F0 to F3) | slopes per stage and per NAS point change little (activity score per NAS point 0.29 to 0.29) |
| the two components with age (linear models, 7 cohorts) | effect left after the composition scores: stage 0.17 without and 0.17 with age; NAS 0.82 and 0.80; z with against without age, rho 0.98 to 0.99 |
| NAS by component (GSE130970, GSE281797, ATLAS clinical table; 322 patients, 5 at F4) | change of slope at F2: steatosis -0.57 grades per stage (P 0.003; same sign in the three data sets), lobular inflammation -0.19 (P 0.49), ballooning -0.11 (P 0.65); NAS -0.97 points (P 0.019) |
| ATLAS, independent of the RNA cohorts | NAS in 154 patients with histology: change of slope at F2 -1.63 points (-2.62 to -0.63, P 0.001; 10 patients above F2). Liver proteome (55 patients F0 to F2): early slopes of 13 protein-level scores against the RNA slopes, rho 0.75 (P 0.003) |

Reading. The change of slope of the activity score holds for the position of the breakpoint, for every cohort left out and for age
and sex. The change of slope of NAS itself is replicated in ATLAS and has the same size without any one cohort, with wider
intervals. The changes of the cholangiocyte and macrophage markers are suggestive: same sign throughout, P between 0.002 and
0.17 according to the cohorts and covariates. Among the NAS components, steatosis is the one that stops rising after F2 in the
three data sets. The liver proteomes of ATLAS have three patients above F2, so the late phase cannot be tested at protein level;
the early phase agrees with RNA. The components of NAS are public for five patients at F4.

Step 60 (`rerun/b60/Table_T9`) places a curated list of 17 drugs (`metadata/curated_mash_drugs.csv`: approved, phase 3, phase 2,
off-label, stopped or not approved) on the two components, target by target; it replaces the first-drug-per-target panel in
Fig. 6C. Of 28 drug-target pairs, 5 have a target below the expression filter of the biopsies (GLP1R, GIPR, LOXL2), 5 a robust gene of
the composition component (THRB, ACACB, CCR2, CASP1, CASP8) and 1 a robust gene of the activity component (CCR5). The status column
is curated from the literature and trial registries and has to be checked against the registries before submission.

## ext-v0.23.0: six main figures

Fig. 7 is now panels D and E of Fig. 6 (`Fig6_drugs_and_candidates`, 183 x 247 mm): the candidates of the activity component as a
matrix with genes in columns, and the serum proteins that change with semaglutide. `Fig6_drugs_on_the_two_components.*` and
`Fig7_activity_candidates.*` are obsolete (`git rm`). Step 58 draws six figures.

## ext-v0.24.0: five main figures, supplement and quality figure (step 61)

Main figures (`rerun/b58`): Fig. 1 two components (panel F, range of stages, moved out; robust genes are panel E and the controls
panel F); Fig. 2 two phases; Fig. 3 other layers (panel A, counts by layer, moved out); Fig. 4 what reverts (was Fig. 5); Fig. 5
drugs and candidates (was Fig. 6; the semaglutide panel moved out). Obsolete files: `Fig4_activity_programme.*`,
`Fig5_reversal.*`, `Fig6_drugs_and_candidates.*` (`git rm`).

| supplementary figure | file | content |
|---|---|---|
| S1 | `b61/SuppFig_quality` | P values of the meta-analysis; agreement between cohorts; correlation between composition scores; leave one cohort out; heterogeneity; permutation nulls |
| S2 | `b58/SuppFig_additional_panels` | features associated by layer; effect left by range of stages; serum proteins with semaglutide |
| S3 | `b59/SuppFig_hinge_robustness` | position of the breakpoint; leave one cohort out; age and sex; protein against RNA; NAS by component |
| S4 | `b58/SuppFig_activity_programme` | Hallmark sets and regulons across layers; co-expression modules (was Fig. 4) |
| S5 | `b55/Fig_methylome_composition` | methylome, GSE180474 |

Step 61 draws S1 from tables of steps 40, 44, 50 and 59. What it shows: the P values of the four effects are flat away from zero;
the per-gene effects agree between cohorts more for stage (median Spearman rho 0.33 over the 28 pairs) than for NAS after the
composition scores (0.09); the stage effect of GSE130970 does not agree with five of the other cohorts (rho -0.15 to 0.04; 0.46 and 0.17 with the
other two), with stage and NAS in the same model and 78 patients; the stellate and cholangiocyte scores are correlated (0.63) and both oppose the
hepatocyte score (-0.52, -0.37); 54 % of the composition genes and 30 % of the activity genes keep the robust label in the eight
leave-one-cohort-out rounds; median I2 0.43 and 0.29; the permutation panel reads the tables of step 50 (100 draws per null since
ext-v0.25.0). The sample checks of the methylome are in `b55/Table_ME0_sample_check.csv`.

## ext-v0.25.0: step 50 with 100 permutations of each null (2026-12-04)

The three nulls of step 50 were run with 100 permutations each (pyDESeq2 refitted in every draw; 16 threads on the cluster), with
the code of ext-v0.17.0 for the cross-fitted strata null. Draws 1 to 10 of each null reproduce the earlier tables exactly (seeds
20261204 + i), and `Table_RV7` is unchanged. `Table_RV5`, `RV6` and `RV8` now hold 100 draws; `Table_RV9` summarises them.
Supplementary figure S1 (`b61/SuppFig_quality`, panel F) was redrawn from them.

| null | robust genes: median | 95th percentile | maximum | draws with 440 or more | empirical P | mean of the null / 440 |
|---|---|---|---|---|---|---|
| within stage (`RV5`) | 0 | 13 | 131 | 0 | 0.0099 | 0.010 (4.4 genes) |
| residual (`RV6`) | 0 | 0 | 2 | 0 | 0.0099 | 0.0001 (0.04 genes) |
| strata, cross-fitted (`RV8`) | 6 | 44 | 88 | 0 | 0.0099 | 0.028 (12.2 genes) |

Empirical P = (1 + draws with 440 or more) / 101, the smallest attainable with 100 draws; the 95th percentile is interpolated.
The observed count is compared with the three reference distributions: no draw reaches it. The mean of the null over the
observed count is a description of that distance. It is not an estimate of the share of false positives in the list of 440
genes: the nulls are approximate, and a false discovery rate for the list would need a calibration that was not done.

- No draw of any null reaches the observed 440. The largest count is 131 (within stage, draw 61; 125 in draw 36), a third of the
  observed. The maximum of 44 quoted from 10 draws per null (ext-v0.17.0) is exceeded by two draws of the within-stage null and
  five of the strata null (largest 88): the null distributions have long right tails that ten draws did not show.
- Genes with FDR < 0.05 (observed 1,274): maximum 790 within stage, 3 residual, 705 strata; medians 0, 0 and 21.
- The ranking of the nulls follows `Table_RV7`: the residual null, which keeps the most of the relation between NAS and the
  covariates, gives the fewest genes; the strata null, the most. None is an exact null of the adjusted model (see the fifth and
  sixth reviews), and the result is quoted with the three.

Environment notes for re-running: `pyannotables` 0.5 imports `pkg_resources`, removed in setuptools 81, so `requirements.txt`
and `environment.yml` now pin `setuptools<81`; pyDESeq2 needs PyYAML through anndata and zarr, now listed in `environment.yml`.
Run with `PYTHONNOUSERSITE=1` so that packages in the user site-packages do not shadow those of the environment.

## ext-v0.26.0: biology of the two phases and where the drugs act (step 62)

Step 62 (`rerun/b62`) asks what changes before and after F2: activity of 465 transcription-factor regulons (CollecTRI), 16 curated
signatures (`metadata/phase_signatures.csv`) and the targets of the curated drugs, with the slopes of step 57 (early, F0 to F2;
late, F2 on), the coefficient of NAS at equal stage and the change after bariatric surgery.

| pattern | what moves | numbers (SD per stage; pooled) |
|---|---|---|
| slope detected in the early segment only | scar-associated macrophages, linked to NAS and reversed after surgery; regulons E2F1, SPI1, STAT1, IRF4 (118 regulons, q < 0.05) | macrophages early +0.43 (P 2e-10), late +0.10 (P 0.28), NAS +0.20 per point (P 1e-4), surgery mean t -3.3 (P 0.035) |
| slope detected in the late segment only | de novo lipogenesis and the SREBF1 regulon fall; Kupffer cells fall; regulons SRF, NOTCH1, TGFB1I1, SOX9, TEAD1 rise (62 regulons) | lipogenesis early -0.02, late -0.35 (P 1e-4), still +0.09 per NAS point (P 0.002); Kupffer late -0.31; SRF late +0.50 |
| both, faster after F2 | ductular reaction, capillarised endothelium, YAP and TEAD targets, MRTF and SRF targets rise; sinusoidal endothelium and pericentral hepatocytes fall | change of slope at F2: ductular +0.28 (P 0.025), capillarised +0.34 (P 0.005), YAP/TEAD +0.29 (P 0.010), MRTF/SRF +0.44 (P 0.007), sinusoidal -0.48 (P 0.001), pericentral -0.28 (P 0.016) |
| both, steady | hepatocyte identity, periportal hepatocytes and fatty acid oxidation fall; regulons PPARA, NR1H4, HNF4A, THRB fall; stellate activation, stress and senescence, NFKB rise (103 regulons) | PPARA regulon -0.28 and -0.44; NR1H4 -0.31 and -0.41 |

Layers and reversal (Table_BP3). Robust genes of the composition component: promoter methylation with the sign expected from the
RNA in 67.1 % (P 6e-40) and promoter H3K27ac in 82.1 %; after the cell-type scores 47.5 % and 53.4 %. That fall is compatible with
a change of composition; these layers alone cannot tell it from a change within a cell type (step 63 addresses it). After
surgery, 720 of 1,132 (63.6 %) move against the RNA direction, 180 (15.9 %) with FDR < 0.05 per gene. Robust genes of the
activity component: 44.1 % agreement of sign with methylation in advanced fibrosis, 77.0 % with H3K27ac for NAS; after surgery 284
of 351 (80.9 %) move against the RNA direction, 119 (33.9 %) with FDR < 0.05 per gene.

Drugs (Table_BP4, Table_BP5). The receptors of the approved and late-stage metabolic drugs fall with stage: THRB -0.21 per stage
early and -0.34 late; KLB -0.29 late; PPARA and NR1H4 regulons as above. The programmes that weight loss lowers (SREBF1 regulon,
surgery t -4.0; de novo lipogenesis; scar-associated macrophages) belong to the early phase or are linked to NAS. The drugs that
were stopped aimed at programmes of the early phase or of both (CCR2 and CCR5, caspases, LOXL2). The programmes that accelerate
after F2 (ductular reaction, YAP and TEAD, MRTF and SRF, capillarisation) have no drug in the curated list and no clear change
after surgery (mean t -0.1 to -1.6, P 0.13 to 0.85).

Limits of this step, once: the slopes compare patients, not times; the signatures are curated by hand and three of them have
three to six genes on the array of the surgery cohort; the ductular and stellate signatures share genes with the composition
scores; the placement of drugs on programmes is a reading of their mechanism, not a test of efficacy.

Figures: Fig. 3 is `Fig3_biology_of_the_two_phases` (62b). Main figures are now six: 1 two components, 2 two phases, 3 biology,
4 other layers, 5 what reverts, 6 where the drugs act (A programmes and drugs, B curated drugs, C candidates). The enrichment
and per-target panels moved to `SuppFig_additional_panels` (D, E). Obsolete: `Fig3_other_layers.*`, `Fig4_reversal.*`,
`Fig5_drugs_and_candidates.*`.

Fig. 6A carries a colour key for its four columns (early slope, late slope, NAS at equal stage, change after surgery) in place of
column headers. With the 100 permutations of step 50 (ext-v0.25.0) the list of pending runs of the extension is empty.

## ext-v0.27.0: eighth external review and an independent measurement of composition (step 63)

Review of 19390f3, four points.

1. Labels of Fig. 3. "Early only" and "late only" said in which segment a slope passes q < 0.05; they are not a test that the two
   slopes differ. The direct test (change of slope at F2) passes q < 0.05 in 0 of 465 regulons (P < 0.05 in 41) and in 4 of 16
   signatures (sinusoidal endothelium, capillarised endothelium, MRTF and SRF targets, YAP and TEAD targets). Step 62 now writes
   the column `slope detected in` (early segment, late segment, both segments, neither) and prints those counts; Fig. 3A carries
   them in its legend and Fig. 3B shows the P of the change of slope for each signature (bold: q < 0.05).
2. Permutations. The sentence that read the mean of the null over 440 as a share of false positives is withdrawn (section of
   ext-v0.25.0).
3. Reversal and epigenetic layers. Counts and the per-gene FDR criterion are given next to the agreement of sign (Table_BP3,
   Fig. 3D): 284 of 351 activity genes move against the RNA direction after surgery, 119 with FDR < 0.05.
4. Step 58 reads the tables of the run: the launcher passes `$OUT` and `$Q` (arguments 7 and 8), and the only archived table read
   is `results/block12/Table_Q2`.

Step 63 (`rerun/b63`, `SuppFig_single_nucleus`). Composition measured without the marker scores, with two public single-nucleus
data sets: GSE212837 (128,851 labelled nuclei of 12 livers) as reference and GSE202379 (59 samples, 47 patients, SAF score; 99,809
nuclei labelled here with that reference). `63a_single_nucleus_reference.py` prepares the tables in `b63/single_nucleus`.

| question | result |
|---|---|
| nuclei by stage (45 patients; share among non-hepatocyte nuclei) | cholangiocyte nuclei rise with stage (rho 0.37, P 0.013; median 10 % at F0 and 24 % at F4); lymphoid nuclei fall (rho -0.31, P 0.039); stellate, endothelial and myeloid nuclei show no trend (P 0.21 to 0.38); the share of hepatocyte nuclei varies between preparations (47 % to 92 % by stage) and has no trend |
| class in which the genes are expressed (reference) | composition genes that rise: 0.3 % highest in hepatocytes (15.7 % of all tested genes), 33 % in stellate cells, 32 % in cholangiocytes, 25 % in immune cells; composition genes that fall: 55 % highest in hepatocytes; activity genes are spread over the classes (up: 32 % hepatocyte) |
| within hepatocyte nuclei (pseudobulk per patient) | the 397 hepatocyte genes of the composition component that fall with stage also fall inside hepatocyte nuclei (score against stage rho 0.70, P 7e-8; +0.36 SD per stage at equal SAF activity, P 0.004); the activity genes follow the SAF activity grade weakly (rho 0.24, P 0.14, 40 biopsies) |
| bulk cohorts, fractions estimated with the reference (NNLS) | against the marker scores, median rho over the 8 cohorts: hepatocyte 0.78, cholangiocyte 0.82, stellate 0.81, lymphocyte 0.67, macrophage 0.61, endothelium 0.46 |
| the two components with estimated fractions in place of marker scores (linear models, 8 cohorts) | effect left for stage 0.28 (marker scores 0.23) and for NAS 0.83 (0.81); adjusted z of the two models agree with rho 0.87 and 0.91 |

Reading. The separation into a stage component that the composition term absorbs and a NAS component that it leaves holds when
composition is estimated from an independent atlas with markers taken from the data. What that stage component is has two parts:
the genes that rise are genes of non-hepatocyte cells (stellate, cholangiocyte, immune), and the genes that fall are hepatocyte
genes whose expression also falls inside hepatocyte nuclei. So "composition" in this repository means the remodelling of the
tissue measured by the marker scores: more cells of the niche and hepatocytes that lose their programme, not only a change of
proportions. Counting nuclei supports the expansion of cholangiocytes; it does not show the other changes of proportion.

Limits, once: nuclei are not cells (hepatocytes are often polyploid or binucleate, and the yield of hepatocyte nuclei depends on
the preparation); 45 patients, three at F0; the reference has no myeloid class, so macrophages are split from the immune nuclei
with canonical genes and the bulk fraction is "immune"; labels of GSE202379 come from correlation with the reference, not from
the authors; step 63 uses linear models on log expression, not the primary model.

## ext-v0.28.0: panels reserved for schematics; "remodelling" in the figure labels

Three main figures carry a panel reserved for a schematic drawn outside the scripts: Fig. 1A (design: the biopsy as a mixture of
cells, the two histological readings, the model with and without cell-type scores), Fig. 3D (the tissue in the two phases) and
Fig. 5A (the cohort with paired biopsies). `reserve()` draws a dashed frame with a note of what the schematic should show;
`LS_SCHEMATIC=blank` leaves the space empty for the final export. Panel letters moved: Fig. 1 B to G, Fig. 5 B to E. The bars of
agreement of sign that were Fig. 3D are `b58/SuppFig_sign_agreement` (S7); the single-nucleus figure is S6.

Figure labels say "remodelling" for the stage component and "cell-type scores" for the marker scores, after step 63 showed that
the component is more than a change of proportions. Table columns and file names keep "composition".

## ext-v0.29.0: Fig. 1H

Fig. 1 has an eighth panel beside G, on the same axis: the effect left for stage and NAS with the cell-type scores (0.23, 0.81)
and with fractions estimated from the independent single-nucleus atlas (0.28, 0.83), from `b63/Table_SN6` (linear models, eight
cohorts). Step 58 therefore needs step 63.


## ext-v0.30.0: drugs directed at the fibrotic niche in the curated list; marker genes told apart from undetected genes (steps 60, 62 and Fig. 6)

The curated list (`metadata/curated_mash_drugs.csv`) goes from 17 to 24 drugs and from 28 to 40 drug-target pairs. The seven additions are
directed at the fibrotic niche: lixudebart (CLDN1; phase 1b in advanced liver fibrosis), BMS-986263 (SERPINH1; phase 2 in compensated MASH
cirrhosis, terminated), and five drugs tested in other diseases, with the new status `other indication`: bexotegrast (ITGAV, ITGB6, ITGB1;
primary sclerosing cholangitis and idiopathic pulmonary fibrosis), BI 765423 (IL11; idiopathic pulmonary fibrosis), pamrevlumab (CCN2;
discontinued), belumosudil (ROCK2; graft-versus-host disease) and VT3989 (TEAD1 to TEAD4; oncology). The status of six of them was read in
trial registries, company statements or the publication of the trial on 2026-12-05; that of belumosudil is from memory. The whole column
still has to be checked against the registries before submission.

`metadata/programmes_and_drugs.csv` assigns them to programmes and adds two rows, MRTF and SRF targets and capillarised endothelium.
Of the four programmes whose slope accelerates after F2, three now have a drug in the list (ductular reaction: bexotegrast; YAP and TEAD
targets: VT3989; MRTF and SRF targets: belumosudil, which acts upstream, on Rho kinase 2) and one has none (capillarised endothelium). None
of the three has been tested in MASH. The statement of ext-v0.26.0 that no drug of the list aims at those programmes held for the 17 drugs
developed for MASH and no longer holds for the list.

Correction. Step 60 labelled every target without an estimate as "below the expression filter". Two of them are expressed and are left out
of the primary model by design, because they are marker genes of the stellate score: LOXL2 (simtuzumab) and CCN2 (pamrevlumab). Step 60 now
takes the repo root as an optional fifth argument, reads the marker patterns and writes "marker gene of the cell-type scores, not tested";
Fig. 6B prints "marker gene, not tested". Both rise with stage in step 62 (`rerun/b62/Table_BP4`): LOXL2 +0.26 SD per stage from F0 to F2,
CCN2 +0.44 SD per stage after F2. Earlier sections that list LOXL2 among the targets below the expression filter are wrong on that point.
Not detected: GLP1R, GIPR, ITGB6, IL11.

New targets in the primary model (z over eight cohorts; remodelling, activity): ITGAV 6.98 and 2.05 (robust remodelling gene), TEAD2 3.97
and -2.38 (robust remodelling gene), TEAD4 3.10 and -0.11, SERPINH1 2.79 and 0.97, ROCK2 -2.83 and -0.51 (robust remodelling gene that
falls with stage, so the inhibitor does not act against its direction), CLDN1 -2.54 and 6.06 (robust activity gene). Step 62 was run again
with the new table: the regulon, signature and sign-agreement tables (BP1, BP2, BP3) are identical; BP4, BP5 and BP6 gain the new targets
and rows. Fig. 6: panel A has 14 programmes, panel B 40 rows in seven status groups.

## ext-v0.31.0: Fig. 6 without the drugs that were stopped; repositioning candidates from the robust genes (step 64)

Fig. 6B shows the 16 drugs of the curated list that are in use or in development (12 for MASH or liver fibrosis and 4 tested in other
diseases). The 8 that were stopped or not approved (obeticholic acid, elafibranor, selonsertib, cenicriviroc, emricasan, simtuzumab,
BMS-986263, pamrevlumab) stay in `metadata/curated_mash_drugs.csv` and in `rerun/b60/Table_T9`, and
`metadata/programmes_and_drugs.csv` lists them in a column of their own (`rerun/b62/Table_BP5`). Panel B now marks the action in the row
label, (+) agonist and (−) inhibitor or antagonist, and the status once per group.

Step 64 starts from the genes instead of the drugs. `64a` asked the Open Targets Platform (2026-12-05) for the drugs of the 1,946
robust genes of either component (`rerun/b64/Table_RP0`, 1,946 drug-target rows, 213 targets, 1,433 drugs). A pair is a candidate when
the drug is approved in some indication, its action has a direction and the action goes against the direction of the gene in disease.
For the remodelling component only genes that rise count (genes of the niche); a remodelling gene that falls is mostly a hepatocyte gene
lost with the hepatocyte programme.

| | activity | remodelling |
|---|---|---|
| robust genes | 440 | 1,567 |
| target of an approved drug | 45 | 109 |
| candidate targets (drug against the direction of the gene) | 20 (17 up, 3 down) | 40 (all up) |
| approved drugs on them | 81 | 190 |
| of them, without a trial in MASLD or MASH in Open Targets or the curated list | 77 | 179 |
| targets that move against the disease direction after bariatric surgery (FDR < 0.05) | 5 (MME, FGR, SERPINC1, ERBB2, TYMP) | 3 |

Activity targets with the largest effect: DPP4 (gliptins), MME (sacubitril, racecadotril), FRK and FGR (dasatinib), GHR (pegvisomant),
CCR5 (maraviroc). Remodelling: MMP7, EPHA3, calcium channel subunits, ITGAV, the phosphodiesterases PDE1A, PDE3A, PDE4D and PDE7A
(pentoxifylline, dipyridamole, cilostazol, apremilast), JAK3 (tofacitinib and other JAK inhibitors), SRC, FGFR3 (nintedanib, pazopanib),
PTGS1 (aspirin and other NSAIDs), SLC5A1 (sotagliflozin). Fig. 6C shows the 20 activity targets and the 20 remodelling targets with the
largest z; the 18 activity genes with several lines of evidence move to Fig. 6D.

Limits. The list is mechanical: it holds cytotoxic drugs, toxins and pairs in which the gene is a minor target of the drug (abciximab
and ITGAV, doxycycline and MMP7). The direction of expression is not a causal effect: a gene can rise as a response that protects. Open
Targets marks a trial in MASLD or MASH only when the indication is annotated; the absence of the mark is not the absence of a trial.
Nothing is tested in step 64. It is a list of hypotheses.
Labels: the late segment reads "F2 to F4" in Fig. 3A and Fig. 6A, and the legend of Fig. 3E names the NR1H4 regulon as FXR, without a drug.

## ext-v0.32.0: repair of the figure script, uniform labels, repositioning panel without oncology-only drugs

Repair. The edit of ext-v0.31.0 removed by mistake the block of `58_main_figures.py` that draws Fig. 4 (block 3) and left the method
notes of Fig. 6 in the block of the supplementary figure of the activity programme. The file `Fig4_other_layers` of the repository was
not affected, because nothing redrew it, but the script of ext-v0.31.0 could not draw it. The block is back, taken from ext-v0.29.0, and
all the figures of the script were drawn again with it.

Labels. Fig. 4 says "Remodelling" and "Remodelling genes" where it said "Fibrosis" and "Fibrosis genes". The late segment reads "F2-F4"
in Fig. 1B and in the twelve panels of Fig. 2. The layer labels of Fig. 1C sit next to the names of the data sets.

Step 64. `64b` asked Open Targets for the approved indications of the 835 approved drugs of Table_RP0 (`rerun/b64/Table_RP0b`): 160 have
only cancers among them ("oncology only") and 88 have no approved indication listed. Step 64 marks them in RP1 and counts apart, in RP2,
the drugs outside oncology. Candidate targets with a drug approved outside oncology: 17 of 20 in the activity component and 32 of 40 in
the remodelling component. Fig. 6C shows those 17 and the 20 of the 32 with the largest z, and names only drugs outside oncology. The
mark follows the annotation of Open Targets: a cytotoxic drug with one approved indication that is not a cancer stays (doxorubicin,
fluorouracil).

## ext-v0.33.0: cohort context and a signature selected out of sample (step 65)

Two objections of an internal review were tested (`scripts/65_cohort_context_and_held_out_signature.py`, figure with `65b`;
results in `results/rerun/b65`).

**Clinical context of two cohorts.** The GEO records state that GSE192959 holds biopsies taken when a NAFLD-related
hepatocellular carcinoma was ablated and GSE193080 tumour-adjacent tissue from resections; together they hold 37 of the 68
patients at F4. GSE192959 never entered the hinge model (two patients below F2). Without the two cohorts (six cohorts, 705
patients): robust genes 1,224 for stage and 59 after the cell-type scores; 734 and 526 for NAS. 85.4% of the 440 activity genes
and 71.6% of the 1,567 remodelling genes remain robust, all with the same sign. Change of slope at F2: activity score −0.82
(−1.11 to −0.53; −0.79 with the genes selected again), NAS −1.04 points (−1.62 to −0.46), sinusoidal endothelium −0.58,
capillarised endothelium +0.40, MRTF and SRF targets +0.51, YAP and TEAD targets +0.28, cholangiocyte score +0.32, de novo
lipogenesis −0.40. The macrophage score (−0.28, P = 0.051) and the scar-associated macrophages (−0.28, P = 0.10) weaken.
Without the three cohorts of Fujiwara et al. the change of slope of the activity score is −0.95 (−1.21 to −0.70).

**Signature selected without the cohort in which it is read.** Genes selected in seven cohorts, score and hinge in the eighth:
pooled change of slope −0.55 (−0.86 to −0.24; P = 0.0005; six of seven cohorts with that sign), against −0.72 in sample. The
held-out score follows the NAS at equal stage in the eight cohorts (0.03 to 0.41 SD per point).

**What it also shows.** The change of slope comes from GSE130970, GSE135251, GSE162694 and GSE174478. In GSE193066 and
GSE193080 the activity score does not rise before F2 nor fall after it (change 0.02 and −0.03), and in GSE281797, with six
patients above F2, it is not estimable with precision (−0.10; −1.09 to 0.88). The cancer context does not produce the hinge;
it dilutes it.

## ext-v0.34.0: meta-analysis estimator, figure 2 and numbered supplementary tables (steps 66 and 67)

**Meta-analysis estimator** (`scripts/66_meta_analysis_estimator_sensitivity.py`, results in `results/rerun/b66`). The per-cohort
estimates of the primary model and of the hinge model were pooled again with the REML estimate of the between-cohort variance, and with
the Hartung-Knapp standard error tested against t with k - 1 degrees of freedom.

- REML with the normal test: 1,550 and 61 robust genes for stage (without and with cell-type scores), 579 and 441 for NAS; 95 to 99 % of
  the robust genes of the primary analysis remain robust.
- Hartung-Knapp: 653, 0, 15 and 1 robust genes. With five to eight cohorts this test has little power for a genome-wide FDR; 439 of the
  440 activity genes and 1,535 of the 1,567 remodelling genes keep P < 0.05 with the same sign. The identity of the gene sets therefore
  rests on the normal test; the held-out signature of step 65 is the check that does not depend on it.
- Change of slope at F2 with Hartung-Knapp: activity score -0.72 (-1.11 to -0.32, P = 0.004; q over the 15 scores 0.067), NAS -0.86
  points (-1.67 to -0.05, P = 0.041), cholangiocyte +0.32 (P = 0.017), macrophage -0.34 (P = 0.040). Estimates unchanged, intervals wider.

**Figure 2** (`scripts/58_main_figures.py`, block 2). The activity panel is titled "Activity score", segment labels use an en dash, and
P and q are written with two significant digits (powers of ten below 1e-4). The title of panel 1B uses the same format from now on.

**Supplementary tables** (`scripts/67_supplementary_tables.sh`, folder `supplementary_tables/`). Copies of the tables cited in the
manuscript, named by their number there (order of first citation in the main text); see the README of that folder.

## v2.1.0: release (2026-12-05)

Release of the repository at ext-v0.34.0. It carries the repairs of v2.0.0 (tag of 249c709), restored here after the
commit of ext-v0.33.0 replaced this README with an earlier copy:

- **Eleven tables of `results/primary` could not be read** by a CSV reader: the module labels `module M4, long genes (G)` and
  `M1 (mostly down, smaller) (membership)` to `M4 (...)`, renamed in the tables in ext-v0.13.0, were written without quotes,
  so their rows had one field too many (`b33/Table_Y5`, `Y6`, `Y7`, `Y7b`, `Y7c`; `b34/Table_W1` to `W4`; `b38/Table_SP3`,
  `SP4`). The labels are quoted; no value changed. The scripts write these tables with pandas, which quotes them.
- **Steps 64a and 64b** called a function `open_targets_graphql` that existed only in the session that wrote their tables.
  `ext_opentargets.py` provides it, and both scripts run from the command line (a new query reads the current release of
  the Open Targets Platform).
- **`ext_stats.py`** holds the statistics of `ext_common.py` (bh, dl_meta, dl_scalar, ols_genes, zmat, zc, set_score), moved
  unchanged except for `.sum(axis=1)` in place of `.sum(1)`, which pandas 4 will require. `ext_common` imports them.
- `environment.yml` lists `h5py` (step 63a).
- Test suite in `tests/` (see the main README). Step 66 and the tables of `supplementary_tables/` are checked as well: step 66
  rerun from the shipped inputs reproduces `results/rerun/b66`, and each numbered table is an exact copy of its source.

## v2.1.1: final figures; drug names in step 64 (2026-12-05)

`manuscript_figures/` holds the six main figures in their final form, with the schematics of Figs. 1A, 3D and 5A drawn outside the scripts.

Step 64 counted salts and esters of one drug once by keeping the first word of the name. That cut METHYLENE BLUE to "Methylene" in
Fig. 6C and merged different drugs (SODIUM NITROPRUSSIDE with SODIUM OXYBATE; two biologics named HUMAN ...). It now drops only the
trailing words that name the form (HYDROCHLORIDE, SODIUM, MESYLATE, ANHYDROUS, ...). Table_RP2 changes in drug names and in two
counts (IMPDH1 6 to 7 and PTGS1 49 to 50 approved drugs); the candidate targets and the counts with a drug outside oncology are the
same. Fig. 6 was redrawn and `supplementary_tables/Table_S8` copied again.
