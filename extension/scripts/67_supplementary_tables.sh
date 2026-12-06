#!/usr/bin/env bash
# 67 — Copies the result tables cited in the manuscript to supplementary_tables/, named by their number in the manuscript
# (numbered in the order of first citation in the main text). Tables S1A, S1B and S6 are in the supplementary document.
# Usage: bash 67_supplementary_tables.sh <extension dir> [results of the rerun, default <extension dir>/results/rerun] [primary results, default <extension dir>/results/primary]
set -euo pipefail
X=$1; R=${2:-$X/results/rerun}; Q=${3:-$X/results/primary}; T=$X/supplementary_tables; mkdir -p $T
cp $Q/b21/Table_D1_two_axes_meta_per_gene.csv $T/Table_S2_per_gene_effects_primary_model.csv
cp $X/metadata/phase_signatures.csv $T/Table_S3_signatures_and_genes.csv
cp $R/b62/Table_BP1_regulons_by_phase.csv $T/Table_S4a_regulons_by_stage_segment.csv
cp $R/b62/Table_BP2_signatures_by_phase.csv $T/Table_S4b_signatures_by_stage_segment.csv
i=0; for f in $R/b63/Table_SN[1-8]_*.csv; do b=$(basename $f); n=${b#Table_SN}; l=$(echo abcdefgh | cut -c${n%%_*}); cp $f $T/Table_S5${l}_${n#*_}; done
cp $R/b62/Table_BP5_programmes_and_drugs.csv $T/Table_S7_programmes_and_drugs.csv
cp $R/b64/Table_RP2_repositioning_candidates_per_target.csv $T/Table_S8_repositioning_candidates_per_target.csv
cp $R/b64/Table_RP1_approved_drug_target_pairs.csv $T/Table_S9a_approved_drug_target_pairs.csv
cp $R/b64/Table_RP0_open_targets_drugs_of_robust_genes.csv $T/Table_S9b_open_targets_drugs_of_robust_genes.csv
cp $R/b64/Table_RP0b_approved_indications_of_the_drugs.csv $T/Table_S9c_approved_indications_of_the_drugs.csv
ls $T
