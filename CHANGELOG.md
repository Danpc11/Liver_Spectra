# Changelog

## Unreleased
* Zenodo DOI of v2.1.2 (10.5281/zenodo.24886357) in the README badge, the citation and CITATION.cff.

## v2.1.2 (2026-12-05)
* Graphical abstract (`extension/manuscript_figures/Graphical_Abstract_MASLD`, PDF and PNG), shown at the top of the README.

## v2.1.1 (2026-12-05)
* `extension/manuscript_figures/`: the six main figures in their final form, with the schematics of Figs. 1A, 3D and 5A; Figs. 2, 4 and 6
  are copies of `results/rerun/b58`. The README shows these figures.
* Step 64: salts and hydrates of one drug are merged by dropping the words that name the form; until now the first word was kept,
  which cut METHYLENE BLUE to "Methylene" in Fig. 6C and merged different drugs (SODIUM NITROPRUSSIDE and SODIUM OXYBATE). Table_RP2
  (and its copy, Table S8) changes only in drug names and in the counts of two targets (IMPDH1 6 to 7, PTGS1 49 to 50 approved
  drugs); the 20 and 40 candidate targets, and the 17 and 32 with a drug outside oncology, do not change. Fig. 6 redrawn.
* Tests: Figs. 2, 4 and 6 of `manuscript_figures` are identical to the script output; drug names in Table_RP2 are whole.

## v2.1.0 (2026-12-05)
The repository at ext-v0.34.0, with the repairs and tests of v2.0.0. Numbers of earlier steps do not change.

* ext-v0.33.0, step 65: cohort context and a signature selected out of sample. Without GSE192959 and GSE193080 (biopsies at
  ablation of hepatocellular carcinoma and tumour-adjacent tissue; 37 of the 68 patients at F4), 85.4 % of the 440 activity genes
  and 71.6 % of the 1,567 remodelling genes stay robust with the same sign, and the change of slope at F2 of the activity score is
  -0.82 (-1.11 to -0.53). Genes selected in seven cohorts and scored in the eighth give a change of slope of -0.55 (-0.86 to -0.24;
  P = 0.0005), against -0.72 in sample. Supplementary figure `b65/SuppFig_held_out_signature`.
* ext-v0.34.0, step 66: meta-analysis estimator. REML keeps 95 to 99 % of the robust genes; with Hartung-Knapp the genome-wide counts
  fall (653, 0, 15 and 1), while 439 of the 440 activity genes and 1,535 of the 1,567 remodelling genes keep P < 0.05 with the same
  sign; change of slope of the activity score -0.72 (-1.11 to -0.32, P = 0.004).
* ext-v0.34.0, step 67: `extension/supplementary_tables/`, the tables cited in the manuscript named by their number (S2 to S9).
  Fig. 2 relabelled (activity score, P and q with two significant digits).
* Repaired: `extension/README.md` lost the sections of v2.0.0 when ext-v0.33.0 replaced it with an earlier copy; restored.
* Tests: step 66 rerun from the shipped inputs reproduces `results/rerun/b66`; the numbered supplementary tables are exact copies
  of their sources; every helper module of the extension is named in its README.

## v2.0.0 (2026-12-05)
Release that brings the main pipeline (v1.0.0) and the extension (ext-v0.1.0 to ext-v0.32.0) together, with the figures of the
manuscript drawn by the extension (step 58). No analysis and no number changed.

* Tests: `tests/` with about 300 tests (statistics against reference implementations, integrity of the repository, numbers of
  the shipped tables, including the 81 checks of `audit_numbers.py`, and an end-to-end run of steps 01 and 21b that reproduces
  `extension/results/primary/b21` exactly); `make test`; GitHub Actions workflow
  (`.github/workflows/tests.yml`); `requirements-test.txt`, `pytest.ini`.
* Repaired: eleven tables of `extension/results/primary` (b33, b34, b38) had unquoted module labels with commas and could not be
  read as CSV; labels quoted, values unchanged.
* Repaired: steps 64a and 64b needed a function defined only in the session that wrote their tables; `extension/scripts/ext_opentargets.py`
  provides the Open Targets client. 64b creates its output folder.
* `extension/scripts/ext_stats.py`: the statistics of `ext_common.py`, moved unchanged (except `.sum(axis=1)` for pandas 4) so
  that they can be tested; `ext_common` imports them.
* `scripts/audit_numbers.py` writes its table to `LS_AUDIT_OUT` when set.
* README rewritten around the two parts of the repository and the current figures; Makefile help (run time, figure steps);
  `extension/environment.yml` lists `h5py`; LICENSE names the authors; CITATION.cff with version, abstract, ORCID and
  Valeria Violante-Soria among the authors.

## Extension (`extension/`, tags ext-v0.26.0 to ext-v0.32.0) - 2026-12-05
* ext-v0.26.0: biology of the two phases (step 62): CollecTRI regulons, 16 curated signatures and drug targets with the early and
  late slopes, NAS at equal stage and the change after surgery; Fig. 3.
* ext-v0.27.0: eighth external review (change of slope tested directly: 4 of 16 signatures and 0 of 465 regulons with q < 0.05;
  permutation sentence withdrawn; counts beside agreement of sign) and step 63, composition measured with single-nucleus data
  (GSE212837 reference, GSE202379; effect left 0.28 for stage and 0.83 for NAS with estimated fractions).
* ext-v0.28.0 and 0.29.0: panels reserved for schematics (Figs 1A, 3D, 5A); "remodelling" in figure labels; Fig. 1H.
* ext-v0.30.0: seven drugs directed at the fibrotic niche in the curated list (24 drugs, 40 drug-target pairs); marker genes
  (LOXL2, CCN2) told apart from undetected targets in step 60.
* ext-v0.31.0: Fig. 6 without the drugs that were stopped; step 64, repositioning candidates from the robust genes (Open Targets).
* ext-v0.32.0: Fig. 4 block of `58_main_figures.py` restored; uniform labels; candidates with drugs approved outside oncology
  (17 activity, 32 remodelling targets) in Fig. 6C.

## Extension (`extension/`, tags ext-v0.1.0 to ext-v0.25.0) — 2026-12-04
Analyses with public data added after v1.0.0. They do not change the tables of the main pipeline except where stated.
* ext-v0.1.0 to 0.5.0: robust meta-analysis of eight cohorts, composition and activity axes, paired cohorts, measurement model,
  audit, sample size, reduced panels, positional spectra against composition and gene length (steps 19-40).
* ext-v0.6.0 to 0.9.0: per-gene paired changes, genetics reviewed gene by gene, shared patients (41-43); primary model (44);
  ATLAS as second cohort with repeated histology (45); targets and drugs (46); proteomes (47, 49); second external review (48).
* ext-v0.10.0 to 0.11.0: every step on the primary model (`extension/results/primary`); permutation null (50); H3K27ac (51);
  reversibility (52); pathways, regulons and networks (53); integrated targets (54).
* ext-v0.12.0: DNA methylation with advanced fibrosis, GSE180474 (55).
* ext-v0.13.0: repository review. Step 35 builds the modules without the held-out cohort; step 36 takes the stability of the
  primary model and a calibration to ATLAS; rule names of the modules in all tables; specificity control of the composition
  scores (56).
* ext-v0.14.0: third external review. Step 36 with the panel persistence of the primary model (0.62) and the interval of the
  ATLAS calibration; step 55 with detection P, probe mask and array effect; step 56 with disjoint feature halves and a narrower
  reading; degrees of freedom of steps 52 and 53; path of step 46 in the launcher.
* ext-v0.15.0: fourth external review. Launcher guards for steps 53 and 54; N14 statement corrected; panel persistence per model in
  step 36; intervals of the attenuation over patients (51, 55); covariate-preserving null in step 50; no half-time in step 52.
* ext-v0.16.0: fifth external review. Three nulls and their diagnostics in step 50; attenuation by range of fibrosis in steps 51
  and 56 (the composition result holds for advanced fibrosis; about half of the stage effect remains up to F2); two references for
  the reversal fraction in step 52; launcher conditions; label of step 36.
* ext-v0.17.0: sixth external review (cross-fitted strata null in step 50; ranges of fibrosis with and without controls in step 56;
  one variance model in step 51; intervals of both ratios in step 52) and step 57, stage-resolved trajectories.
* ext-v0.18.0: seventh external review. Step 57 tests the change of slope at F2 with a hinge model and shows the cohorts behind
  each point; unbounded ratios flagged in step 52.
* ext-v0.19.0: Table S5k and supplementary figure S4 regenerated (53.9 % against 53.8 % by chance, P 0.52: no enrichment);
  CITATION.cff with authors; inventory path in README and Makefile; q values and two sentences in step 57.
* ext-v0.20.0 to 0.24.0: main figures (step 58), robustness of the change of slope, NAS by component, covariates and curated
  drugs (59, 60), quality figure (61); see `extension/README.md`.
* ext-v0.25.0: step 50 with 100 permutations of each of the three nulls (`Table_RV5`, `RV6`, `RV8`; summary `RV9`): no draw reaches
  the 440 observed activity genes (empirical P 0.0099 for each); maxima 131 (within stage), 2 (residual), 88 (strata); mean of the
  null / observed 0.010, 0.0001 and 0.028. Supplementary figure S1 redrawn. `setuptools<81` pinned and PyYAML added to the
  environment files.
* Main pipeline: `scripts/05_composition_distance_tads.py` and `scripts/audit_numbers.py` corrected twice for Table S5k
  (neighbourhoods within one TAD); the table and figure S4 in the repository are now those of the corrected code.


## v1.0.0 additions (pre-release)
* Corrections after editorial review and a clean end-to-end re-run (98 released tables reproduced; S16c changed by design):
  - GWAS Catalog analysis moved into `15_gwas_loci_neighbourhoods.py` (it was not generated by the pipeline), fails loudly if the
    catalogue is missing, uses all locus genes (the previous 400-gene subsample was not reproducible) and writes S16c–d.
  - Values typed into figures replaced by values read from tables: TAD P (0.26, not "≈ 0.5"), TAD containment chance (new S5k),
    offset model of Fig. 2C (new S6d: t −8.1 → +1.3, R² 0.15 → 0.65).
  - Fig. 2D ΔAIC label corrected (AIC linear − AIC step); Fig. 2B wording; Fig. 6E uses the reviewed evidence categories
    (`data/curated/drug_landscape.csv`, columns `evidence_category`, `target_or_role_reviewed`, `evidence_note_reviewed`).
  - Supplementary GWAS figure shows both endpoints; panel letters upper-case in the Genome Research set.
  - New `17_supplementary_figures.py`: Supplementary Figures S1–S9 in order of citation.
  - Static clean-up: unused imports and one unused variable removed. Audit extended to 81 checks.
* `15b_mechanical_switch.py`: gene-level, pathway, driver and positional analysis of the F3→F4 switch (Supplementary Table S17; Fig. 3D–H of the JHEP figure set).
* Hepatocytes admitted to the scRNA-seq analyses (≥40 cells per donor, flagged low coverage); bulk-defined hepatocyte class and receptors of hepatocyte-directed drugs (S9c–d, S17i) in Fig. 6C,F,G.
* `18_snrnaseq_gse202379.py`: validation in snRNA-seq of 47 SAF-staged donors (S18a–g; Supplementary Fig. S8).
* GWAS figure moved to Supplementary; circos and two-layer/target panels split into Figs 5 and 6.

## v1.0.0 — 2026-10-02
First public release, accompanying the submitted manuscripts.

Pipeline (scripts 01–16) reproduces every Supplementary Table (S1–S16) and both figure sets
(`results/figures/genome_research`, `results/figures/jhep`) from the raw inputs.

Verified in this release:
* clean end-to-end re-run on one core, < 3 GB RAM, ~35 min;
* automated cross-check of 60 numbers quoted in the manuscripts against the regenerated tables
  (`results/tables/audit_number_checks.csv`): 58 matched, 2 corrected (lineage-intrinsic targets 154
  not 152; distance-stratified TAD test P = 0.26 not ≈ 0.5). See `scripts/audit_numbers.py` and `results/tables/audit_number_checks.csv`.

Known limitations are listed in the README (Limitations) and in `extension/README.md` (Known limits).
