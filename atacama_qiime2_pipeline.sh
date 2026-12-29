#!/bin/bash
# End-to-End 16S rRNA Amplicon Sequencing Analysis Pipeline (Atacama Desert Soil)
# Environment: QIIME 2 (qiime2-amplicon-2024.10)

# 1. Data Import & Demultiplexing
qiime tools import \
  --type EMPPairedEndSequences \
  --input-path raw_data \
  --output-path emp-paired-end-sequences.qza

qiime demux emp-paired \
  --m-barcodes-file sample-metadata.tsv \
  --m-barcodes-column barcode-sequence \
  --p-rev-comp-mapping-barcodes \
  --i-seqs emp-paired-end-sequences.qza \
  --o-per-sample-sequences demux.qza \
  --o-error-correction-details demux-details.qza

qiime demux summarize \
  --i-data demux.qza \
  --o-visualization demux.qzv

# 2. Quality Control & Denoising (DADA2) + Feature Filtering
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs demux.qza \
  --p-trim-left-f 0 \
  --p-trunc-len-f 150 \
  --p-trim-left-r 13 \
  --p-trunc-len-r 140 \
  --o-representative-sequences asv-seqs.qza \
  --o-table asv-table.qza \
  --o-denoising-stats denoising-stats.qza

qiime feature-table filter-features \
  --i-table asv-table.qza \
  --p-min-samples 2 \
  --o-filtered-table asv-table-ms2.qza

qiime feature-table filter-seqs \
  --i-data asv-seqs.qza \
  --i-table asv-table-ms2.qza \
  --o-filtered-data asv-seqs-ms2.qza

qiime feature-table summarize \
  --i-table asv-table-ms2.qza \
  --m-sample-metadata-file sample-metadata.tsv \
  --o-visualization asv-table-ms2.qzv

# 3. Taxonomic Classification (SILVA 138)
qiime feature-classifier classify-sklearn \
  --i-classifier classifier.qza \
  --i-reads asv-seqs-ms2.qza \
  --o-classification taxonomy.qza

qiime taxa barplot \
  --i-table asv-table-ms2.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file sample-metadata.tsv \
  --o-visualization taxa-bar-plots.qzv

# 4. Phylogenetic Tree & Alpha/Beta Diversity (Rarefaction Depth = 1,500)
qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences asv-seqs-ms2.qza \
  --o-alignment aligned-rep-seqs.qza \
  --o-masked-alignment masked-aligned-rep-seqs.qza \
  --o-tree unrooted-tree.qza \
  --o-rooted-tree rooted-tree.qza

qiime diversity core-metrics-phylogenetic \
  --i-phylogeny rooted-tree.qza \
  --i-table asv-table-ms2.qza \
  --p-sampling-depth 1500 \
  --m-metadata-file sample-metadata.tsv \
  --output-dir core-metrics-results

qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/shannon_vector.qza \
  --m-metadata-file sample-metadata.tsv \
  --o-visualization core-metrics-results/shannon-group-significance.qzv

qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/faith_pd_vector.qza \
  --m-metadata-file sample-metadata.tsv \
  --o-visualization core-metrics-results/faith-pd-group-significance.qzv

qiime diversity beta-group-significance \
  --i-distance-matrix core-metrics-results/unweighted_unifrac_distance_matrix.qza \
  --m-metadata-file sample-metadata.tsv \
  --m-metadata-column transect_name \
  --o-visualization core-metrics-results/unweighted-unifrac-significance.qzv \
  --p-pairwise

# 5. Differential Abundance Testing at Genus Level (ANCOM-BC)
qiime taxa collapse \
  --i-table asv-table-ms2.qza \
  --i-taxonomy taxonomy.qza \
  --p-level 6 \
  --o-collapsed-table genus-table.qza

qiime composition ancombc \
  --i-table genus-table.qza \
  --m-metadata-file sample-metadata.tsv \
  --p-formula transect_name \
  --p-reference-levels 'transect_name::Baquedano' \
  --o-differentials ancombc-genus-results.qza

# 6. Krona Interactive Pie Chart
qiime tools export --input-path asv-table-ms2.qza --output-path krona_temp
qiime tools export --input-path taxonomy.qza --output-path krona_temp
biom convert -i krona_temp/feature-table.biom -o krona_temp/table.tsv --to-tsv

cat << 'EOF' > make_krona.py
import pandas as pd
t = pd.read_csv("krona_temp/table.tsv", sep="\t", skiprows=1, index_col=0)
tax = pd.read_csv("krona_temp/taxonomy.tsv", sep="\t", index_col=0)
df = pd.DataFrame({"count": t.sum(axis=1), "tax": tax["Taxon"]}).dropna()
with open("krona_temp/krona_input.txt", "w") as f:
    for _, row in df.iterrows():
        taxa = "\t".join([x.strip() for x in row["tax"].split(";")])
        f.write(f"{int(row['count'])}\t{taxa}\n")
EOF

python3 make_krona.py
ktImportText krona_temp/krona_input.txt -o krona_pie_chart.html
rm -rf krona_temp make_krona.py

qiime composition da-barplot \
  --i-data ancombc-genus-results.qza \
  --o-visualization ancombc-genus-barplot.qzv
