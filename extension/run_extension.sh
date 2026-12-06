#!/usr/bin/env bash
# Steps 21b and 31-56 of the extension, from the per-cohort coefficients of step 21 and then on the primary model of step 44. Usage: bash extension/run_extension.sh <inputs_dir> <outdir>
# <inputs_dir> is the folder filled by fetch_inputs.sh. Needs results/intermediate of the main pipeline (step 01).
set -euo pipefail
# optional inputs: a step that needs several of them runs only when all are set (ATLAS, CHROM, HALLMARK, COLLECTRI, METH, MANIFEST)
: "${ATLAS:=}" "${CHROM:=}" "${HALLMARK:=}" "${COLLECTRI:=}" "${METH:=}" "${MANIFEST:=}"
IN=${1:?inputs dir}; OUT=${2:?output dir}; HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(dirname "$HERE"); S=$HERE/scripts
B="$ROOT $IN/geo $HERE/metadata/geo_series.pkl"; PER=$HERE/intermediate/two_axes_per_cohort.pkl
python $S/21b_two_axes_meta.py $B $PER $OUT/b21
python $S/31_activity_modules.py $B $PER $OUT/b31 ${COLLECTRI:-}
python $S/32_activity_axis_length_adjusted.py $B $PER $OUT/b31/activity_modules.pkl $OUT/b32
python $S/33_scores_cross_section.py $B $OUT/b32/activity_v2_sets.pkl $OUT/b31/activity_modules.pkl $HERE/results/block7/Table_G2_fractions_per_sample.csv $OUT/b33 \
       $HERE/results/block9/Table_C2_H3K27ac_per_gene.csv $HERE/results/block12/Table_Q1_liver_proteome_Boel_per_protein.csv $HERE/results/block12/Table_Q4_liver_proteome_Niu_per_protein.csv
python $S/34_paired_cohorts_and_measurement_model.py $B $OUT/b32/activity_v2_sets.pkl $OUT/b31/activity_modules.pkl $HERE/metadata $IN/tx/GSE150026_normalizedReadCounts.txt.gz $IN/tx/GSE83452_series_matrix.txt.gz $OUT/b34
python $S/35_audit.py $B $PER $OUT/b31/activity_modules.pkl $OUT/b35 30 $IN/tx $IN/ref $HERE/metadata
python $S/36_endpoint_sample_size.py $OUT/b34/Table_W6_untreated_pairs_per_patient.csv $OUT/b36 0.18 0.70 0.58 0.96 0.28 0.79
python $S/37_reduced_panel.py $B $PER $OUT/b31/activity_modules.pkl $HERE/metadata $IN/tx/GSE150026_normalizedReadCounts.txt.gz $OUT/b37
python $S/38_positional_spectra_vs_axes.py $B $OUT/b21/Table_D1_two_axes_meta_per_gene.csv $OUT/b31/activity_modules.pkl $OUT/b33/Table_Y4_scores_per_sample_8_cohorts.csv $HERE/results/block8/Table_S1_surgery_score_per_sample.csv $OUT/b38 200
python $S/39_spectral_parameters_length_control.py $ROOT $OUT/b33/Table_Y4_scores_per_sample_8_cohorts.csv $OUT/b39
python $S/40_robust_label_sensitivity.py $B $PER $OUT/b40
python $S/41_within_patient_changes_per_gene.py $B $PER $OUT/b31/activity_modules.pkl $HERE/metadata $IN/tx/GSE150026_normalizedReadCounts.txt.gz $IN/tx/GSE83452_series_matrix.txt.gz $OUT/b41
python $S/42_genetic_direction_review.py $HERE/results/block6/Table_F4_genetic_direction_evidence.csv $HERE/results/block6/Table_F5_coloc_GWAS_QTL.csv $HERE/metadata/open_targets_credible_set_coding_variants_2026-12-04.csv $OUT/b21/Table_D1_two_axes_meta_per_gene.csv $OUT/b42
python $S/43_shared_patients_check.py $B $HERE/metadata $IN/tx/GSE150026_normalizedReadCounts.txt.gz $OUT/b43 $OUT/b34/Table_W6_untreated_pairs_per_patient.csv
# Primary model (several minutes per cohort with 2 cores) and the steps that depend on it; second paired cohort (needs the supplementary data of Boel et al. 2025 in $ATLAS)
python $S/44_primary_model.py $B $OUT/b44
P=$OUT/b44/primary_per_cohort.pkl; mkdir -p $OUT/primary
python $S/21b_two_axes_meta.py $B $P $OUT/primary/b21
python $S/31_activity_modules.py $B $P $OUT/primary/b31 ${COLLECTRI:-}
python $S/32_activity_axis_length_adjusted.py $B $P $OUT/primary/b31/activity_modules.pkl $OUT/primary/b32
python $S/40_robust_label_sensitivity.py $B $P $OUT/primary/b40
python $S/34_paired_cohorts_and_measurement_model.py $B $OUT/primary/b32/activity_v2_sets.pkl $OUT/primary/b31/activity_modules.pkl $HERE/metadata $IN/tx/GSE150026_normalizedReadCounts.txt.gz $IN/tx/GSE83452_series_matrix.txt.gz $OUT/primary/b34
python $S/35_audit.py $B $P $OUT/primary/b31/activity_modules.pkl $OUT/primary/b35 30 $IN/tx $IN/ref $HERE/metadata
[ -n "${ATLAS:-}" ] && python $S/45_second_paired_cohort_ATLAS.py $ATLAS $HERE/results/block12/Table_Q2_liver_proteome_Boel_scores_per_patient.csv $OUT/primary/b34/Table_W6_untreated_pairs_per_patient.csv $OUT/b45
python $S/46_targets_and_drugs_primary_model.py $OUT/primary/b21/Table_D1_two_axes_meta_per_gene.csv $OUT/primary/b40/Table_R5_per_gene_stability.csv.gz $OUT/primary/b31/Table_X1_activity_modules_genes.csv $HERE/results/block5/Table_E0_open_targets_drugs_targets.csv $HERE/results/block5/Table_E3_targets_tiered.csv $OUT/b41/Table_B1_GSE83452_per_gene.csv.gz $OUT/b42/Table_F7_genetic_direction_review.csv $HERE/results/block7/Table_P4_semaglutide_proteins_on_axes.csv $OUT/primary/b46
[ -n "${ATLAS:-}" ] && python $S/47_two_axes_in_proteomes.py $ATLAS $ROOT $OUT/primary/b21/Table_D1_two_axes_meta_per_gene.csv $OUT/b47
python $S/48_review_checks_primary_model.py $B $P $OUT/b48 30
[ -n "${ATLAS:-}" ] && python $S/49_plasma_replication_DeNardo.py $ATLAS $OUT/b47/Table_N4_plasma_ATLAS_per_protein.csv $OUT/primary/b21/Table_D1_two_axes_meta_per_gene.csv $OUT/b49
# remaining steps on the primary model, and the permutation null with its own fits (slow: one full refit per permutation)
Q=$OUT/primary
python $S/33_scores_cross_section.py $B $Q/b32/activity_v2_sets.pkl $Q/b31/activity_modules.pkl $HERE/results/block7/Table_G2_fractions_per_sample.csv $Q/b33 $HERE/results/block9/Table_C2_H3K27ac_per_gene.csv $HERE/results/block12/Table_Q1_liver_proteome_Boel_per_protein.csv $HERE/results/block12/Table_Q4_liver_proteome_Niu_per_protein.csv
python $S/36_endpoint_sample_size.py $Q/b34/Table_W6_untreated_pairs_per_patient.csv $Q/b36 0.18 0.62 0.58 0.91 0.28 0.79
python $S/37_reduced_panel.py $B $P $Q/b31/activity_modules.pkl $HERE/metadata $IN/tx/GSE150026_normalizedReadCounts.txt.gz $Q/b37
python $S/41_within_patient_changes_per_gene.py $B $P $Q/b31/activity_modules.pkl $HERE/metadata $IN/tx/GSE150026_normalizedReadCounts.txt.gz $IN/tx/GSE83452_series_matrix.txt.gz $Q/b41
python $S/43_shared_patients_check.py $B $HERE/metadata $IN/tx/GSE150026_normalizedReadCounts.txt.gz $Q/b43 $Q/b34/Table_W6_untreated_pairs_per_patient.csv
python $S/38_positional_spectra_vs_axes.py $B $Q/b21/Table_D1_two_axes_meta_per_gene.csv $Q/b31/activity_modules.pkl $Q/b33/Table_Y4_scores_per_sample_8_cohorts.csv $HERE/results/block8/Table_S1_surgery_score_per_sample.csv $Q/b38 200
python $S/39_spectral_parameters_length_control.py $ROOT $Q/b33/Table_Y4_scores_per_sample_8_cohorts.csv $Q/b39
python $S/50_permutation_null_pydeseq2.py $B $P $OUT/b50 ${NPERM:-30} ${NCPU:-16} stage
python $S/50_permutation_null_pydeseq2.py $B $P $OUT/b50 ${NPERM:-30} ${NCPU:-16} residual
python $S/50_permutation_null_pydeseq2.py $B $P $OUT/b50 ${NPERM:-30} ${NCPU:-16} strata
python $S/50_permutation_null_pydeseq2.py $B $P $OUT/b50 1 1 diagnose
# chromatin, reversibility, mechanism, integrated targets ($CHROM holds GSE267119 counts, its metadata pickle and the GSE296875 peak annotation; $HALLMARK the MSigDB gmt)
[ -n "${CHROM:-}" ] && python $S/51_two_axes_in_chromatin.py $CHROM/GSE267119_liver_biopsies_h3k27ac_cutrun_cnts.txt.gz $CHROM/h3k27ac_meta.pkl $CHROM/GSE296875_peaks_celltype.bed.gz $Q/b21/Table_D1_two_axes_meta_per_gene.csv $OUT/b51
python $S/52_reversibility_model.py $B $Q/b21/Table_D1_two_axes_meta_per_gene.csv $Q/b31/activity_modules.pkl $HERE/metadata $IN/tx/GSE83452_series_matrix.txt.gz $OUT/b52 4000
[ -n "${HALLMARK:-}" ] && [ -n "${COLLECTRI:-}" ] && [ -n "${ATLAS:-}" ] && [ -n "${CHROM:-}" ] && python $S/53_pathways_regulons_networks.py $B $Q/b21/Table_D1_two_axes_meta_per_gene.csv $OUT/b47/Table_N2_liver_ATLAS_per_protein.csv $OUT/b47/Table_N3_liver_Niu_per_protein.csv $OUT/b51/Table_K3c_promoter_per_gene.csv $OUT/b52/Table_RM3_reversal_per_gene.csv.gz $HALLMARK $COLLECTRI $OUT/b53
[ -n "${ATLAS:-}" ] && [ -n "${CHROM:-}" ] && python $S/54_integrated_targets.py $Q/b46/Table_T6_activity_candidates_ranked.csv $OUT/b47/Table_N2_liver_ATLAS_per_protein.csv $OUT/b47/Table_N3_liver_Niu_per_protein.csv $OUT/b51/Table_K3c_promoter_per_gene.csv $OUT/b47/Table_N4_plasma_ATLAS_per_protein.csv $OUT/b49/Table_PL1_DeNardo_plasma_per_protein.csv $OUT/b54

# methylome with advanced fibrosis (step 55; METH = GSE180474_MatrixProcessed.csv.gz, MANIFEST = EPIC.hg38.manifest.tsv.gz of zhou-lab/InfiniumAnnotationV1, with EPIC.hg38.mask.tsv.gz in the same folder)
if [ -n "${METH:-}" ] && [ -n "${MANIFEST:-}" ] && [ -n "${CHROM:-}" ]; then
  python $S/55_composition_in_methylome.py "$METH" $HERE/metadata/GSE180474_samples.csv "$MANIFEST" $CHROM/GSE296875_peaks_celltype.bed.gz $Q/b21/Table_D1_two_axes_meta_per_gene.csv $OUT/meth_cache $OUT/b55
  python $S/55b_methylome_random_score_control.py $HERE/metadata/GSE180474_samples.csv "$MANIFEST" $CHROM/GSE296875_peaks_celltype.bed.gz $OUT/meth_cache $OUT/b55
  python $S/55c_methylome_figure.py $HERE/metadata/GSE180474_samples.csv "$MANIFEST" $CHROM/GSE296875_peaks_celltype.bed.gz $OUT/meth_cache $OUT/b55
fi
# specificity of the composition scores (step 56); the chromatin part runs when CHROM is set
python $S/56_composition_score_specificity.py $B $Q/b21/Table_D1_two_axes_meta_per_gene.csv $OUT/b56 ${CHROM:+$CHROM/GSE267119_liver_biopsies_h3k27ac_cutrun_cnts.txt.gz $CHROM/h3k27ac_meta.pkl $CHROM/GSE296875_peaks_celltype.bed.gz}
# stage-resolved trajectories (step 57)
[ -n "${HALLMARK:-}" ] && python $S/57_stage_resolved_trajectories.py $B $Q/b21/Table_D1_two_axes_meta_per_gene.csv $HALLMARK $OUT/b57
# robustness of the change of slope at F2, NAS by component, clinical covariates (step 59) and its figure
if [ -n "${HALLMARK:-}" ] && [ -n "${ATLAS:-}" ]; then
  python $S/59_hinge_robustness_components_covariates.py $B $Q/b21/Table_D1_two_axes_meta_per_gene.csv $HALLMARK $ATLAS $OUT/b57/Table_ST2_slopes_early_and_late.csv $OUT/b59
  python $S/59b_figure_hinge_robustness.py $OUT/b59 $OUT/b59
fi
# curated list of drugs for MASH on the two components (step 60)
python $S/60_curated_drugs_on_components.py $Q/b21/Table_D1_two_axes_meta_per_gene.csv $HERE/metadata/curated_mash_drugs.csv $HERE/results/block5/Table_E0_open_targets_drugs_targets.csv $OUT/b60 $ROOT
RP0=${RP0:-$HERE/results/rerun/b64/Table_RP0_open_targets_drugs_of_robust_genes.csv}
python $S/64_repositioning_candidates.py $Q/b21/Table_D1_two_axes_meta_per_gene.csv $RP0 ${RP0%_open_targets_drugs_of_robust_genes.csv}b_approved_indications_of_the_drugs.csv $HERE/results/block5/Table_E0_open_targets_drugs_targets.csv $OUT/b60/Table_T9_curated_drugs_on_components.csv $OUT/b52/Table_RM3_reversal_per_gene.csv.gz $OUT/b64
# biology of the two phases (step 62) and Fig. 3
if [ -n "${COLLECTRI:-}" ] && [ -f $OUT/b53/Table_G2_regulon_activity_t.csv ] && [ -f $OUT/b55/Table_ME3_promoter_per_gene.csv ]; then
  python $S/62_biology_of_the_two_phases.py $B $Q/b21/Table_D1_two_axes_meta_per_gene.csv $COLLECTRI $HERE/metadata/phase_signatures.csv $HERE/metadata/programmes_and_drugs.csv $OUT/b60/Table_T9_curated_drugs_on_components.csv $OUT/b52/Table_RM3_reversal_per_gene.csv.gz $OUT/b53/Table_G2_regulon_activity_t.csv $OUT/b55/Table_ME3_promoter_per_gene.csv $OUT/b51/Table_K3c_promoter_per_gene.csv $OUT/b62
  python $S/62b_figure_biology.py $OUT/b62 $OUT/b58
fi
# independent measurement of composition with single-nucleus data (step 63); the tables of 63a are in the repository
SN=${SN:-$HERE/results/rerun/b63/single_nucleus}
python $S/63_independent_composition.py $B $Q/b21/Table_D1_two_axes_meta_per_gene.csv $SN $OUT/b63 && python $S/63b_figure_single_nucleus.py $OUT/b63 $OUT/b63
# main figures (step 58); needs the tables of every step above
[ -n "${HALLMARK:-}" ] && [ -n "${ATLAS:-}" ] && [ -n "${CHROM:-}" ] && [ -n "${METH:-}" ] && python $S/58_main_figures.py $B $HERE $OUT/b58 1,2,3,4,5,6,7 $OUT $Q
# quality figure for the supplement (step 61); needs steps 40, 44, 50 and 59
[ -f $OUT/b59/Table_HR0_scores_and_clinical_per_patient.csv ] && python $S/61_quality_figure.py $Q/b21/Table_D1_two_axes_meta_per_gene.csv $HERE/intermediate/primary_per_cohort.pkl $Q/b40/Table_R5_per_gene_stability.csv.gz $OUT/b50 $OUT/b59/Table_HR0_scores_and_clinical_per_patient.csv $OUT/b61
true
# Cohort context and held-out signature
python $S/65_cohort_context_and_held_out_signature.py $B $OUT/b44/primary_per_cohort.pkl $HERE/metadata/phase_signatures.csv $OUT/b65 && python $S/65b_figure_held_out_signature.py $OUT/b65 $OUT/b65
# Meta-analysis estimator (REML, Hartung-Knapp) and the supplementary tables named by their number in the manuscript
[ -f $OUT/b57/Table_ST3_per_cohort.csv ] && python $S/66_meta_analysis_estimator_sensitivity.py $OUT/b44/primary_per_cohort.pkl $OUT/b57/Table_ST3_per_cohort.csv $OUT/b66
[ -f $OUT/b64/Table_RP2_repositioning_candidates_per_target.csv ] && bash $S/67_supplementary_tables.sh $HERE $OUT $Q
