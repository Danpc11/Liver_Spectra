#!/usr/bin/env bash
# Public inputs of the extension (GEO supplementary files). Usage: bash extension/fetch_inputs.sh <target_dir>
set -euo pipefail
D=${1:?target directory}; mkdir -p "$D/geo" "$D/tx" "$D/ref"
g() { local acc=$1 file=$2 sub=$3; local stub="${acc:0:$((${#acc}-3))}nnn"; [ -s "$D/$sub/$file" ] || curl -fL --retry 3 -o "$D/$sub/$file" "https://ftp.ncbi.nlm.nih.gov/geo/series/$stub/$acc/suppl/$file"; }
g GSE174478 GSE174478_raw_gene_counts_matrix.txt.gz geo
g GSE175448 GSE175448_Centaur_rawReadCount.txt.gz geo
g GSE192959 GSE192959_NAFLD.TUn48.gct.gz geo
g GSE193066 GSE193066_NAFLD.HUn106.gct.gz geo
g GSE193066 GSE193066_NAFLD.HUn164.gct.gz geo
g GSE193080 GSE193080_NAFLD.KUTHn59.gct.gz geo
g GSE225740 GSE225740_NAFLD_RNA_counts.csv.gz geo
g GSE225740 GSE225740_NAFLD_phenotypes.csv.gz geo
g GSE240729 GSE240729_merged.counts.67samp.txt.gz geo
g GSE276114 GSE276114_raw.count.txt.gz geo
g GSE281797 GSE281797_GeneCount.txt.gz geo
g GSE150026 GSE150026_normalizedReadCounts.txt.gz tx
g GSE115469 GSE115469_Data.csv.gz ref
g GSE115469 GSE115469_CellClusterType.txt.gz ref
g GSE151648 GSE151648_liver-iri-counts.txt.gz ref
[ -s "$D/tx/GSE83452_series_matrix.txt.gz" ] || curl -fL --retry 3 -o "$D/tx/GSE83452_series_matrix.txt.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE83nnn/GSE83452/matrix/GSE83452_series_matrix.txt.gz"
echo "done. Compare with extension/results/rerun/b35/Table_Z4_input_manifest_sha256.csv"
