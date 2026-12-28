# 16S rRNA Amplicon Sequencing Analysis of Atacama Desert Soil Microbiome

This repository documents my end-to-end 16S rRNA amplicon sequencing workflow using **QIIME 2 (v2024.10)** to explore bacterial and archaeal communities in hyper-arid soil samples from the Atacama Desert, Chile. The analysis compares microbial diversity and composition across two geographic transects (**Baquedano** and **Yungay**) as well as soil samples with and without **vegetation**.

---

## 📁 Repository Structure

* **`images/`** — Quality control plots, taxonomic bar charts, 3D PCoA plots, alpha/beta diversity boxplots, and differential abundance results.
* **`results/`** — Exported taxonomic abundance tables (Phylum & Genus levels), statistical test outputs (Kruskal-Wallis & PERMANOVA), sample metadata, and provenance script.

---

## 🔬 Workflow & Commands Used

### 1. Data Import & Demultiplexing
Raw paired-end reads and barcode files were imported in EMP format and demultiplexed using sample metadata (`75 samples`, `472,199 total reads`).

```bash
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
```

### 2. Quality Control & Denoising (DADA2)
Based on the interactive quality plots, forward reads maintained high Phred quality scores (>30) up to 150 bp, while reverse reads were trimmed at the 5' end (13 bp) and truncated at 140 bp to remove low-quality bases before merging. Features present in fewer than 2 samples were filtered out, retaining **54 samples** and **865 ASVs** (`203,577 total features`).

| Forward Reads Quality | Reverse Reads Quality |
| :---: | :---: |
| ![Forward Quality Plot](images/02_forward_quality_plot.png) | ![Reverse Quality Plot](images/01_reverse_quality_plot.png) |

```bash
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
```

---

### 3. Taxonomic Classification (SILVA 138)
ASVs were classified against the pre-trained **SILVA 138 (99% OTUs)** Naive Bayes classifier.

* **Dominant Phyla:** The soil communities across both transects were heavily dominated by **Actinobacteriota** (up to ~83% in certain samples) and **Proteobacteria**, followed by **Firmicutes** and **Chloroflexi** (more prominent in Baquedano).
* **Dominant Genera:** Stress-tolerant desert genera such as *Rubrobacter*, *Solirubrobacter*, *Blastococcus*, and *Streptomyces* were consistently abundant.

| Phylum Level (Level 2) | Genus Level (Level 6) |
| :---: | :---: |
| ![Phylum Barplot](images/03_taxa_phylum.png) | ![Genus Barplot](images/04_taxa_genus.png) |

```bash
qiime feature-classifier classify-sklearn \
  --i-classifier classifier.qza \
  --i-reads asv-seqs-ms2.qza \
  --o-classification taxonomy.qza

qiime taxa barplot \
  --i-table asv-table-ms2.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file sample-metadata.tsv \
  --o-visualization taxa-bar-plots.qzv
```

---

### 4. Alpha & Beta Diversity Analysis
Samples were rarefied to a sampling depth of **1,500 reads per sample**, retaining **50 samples (92.59%)** and **75,000 features**.

```bash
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
```

#### Key Diversity Findings:
* **Effect of Vegetation on Alpha Diversity:** While geographic location (`transect_name`) showed no significant difference in species richness/evenness (**Shannon `p = 0.165`**, **Faith's PD `p = 0.662`**), the presence of **vegetation** strongly increased microbial diversity (**Shannon `p = 0.00496`**, **Faith's PD `p = 0.000007`**).
* **Community Clustering (Beta Diversity):** Unweighted UniFrac PCoA and **PERMANOVA** confirmed distinct microbial community structures between transects (**`pseudo-F = 2.96, p = 0.003`**), with an even stronger separation driven by **vegetation** presence.

| Shannon Diversity (Vegetation) | Faith's Phylogenetic Diversity (Vegetation) |
| :---: | :---: |
| ![Shannon Vegetation](images/09_shannon_vegetation.png) | ![Faith PD Vegetation](images/11_faith_pd_vegetation.png) |

| 3D PCoA by Transect | 3D PCoA by Vegetation |
| :---: | :---: |
| ![3D PCoA Transect](images/05_3D_PCoA_transect_name.png) | ![3D PCoA Vegetation](images/06_3D_PCoA_vegetation.png) |

---

### 5. Differential Abundance Testing (ANCOM-BC)
Using **ANCOM-BC** with `Baquedano` as the reference level, several bacterial taxa were identified as significantly enriched (blue) or depleted (orange) in the hyper-arid `Yungay` transect.

![ANCOM-BC Barplot](images/07_ANCOMBC_plot.png)

```bash
qiime composition ancombc \
  --i-table asv-table-ms2.qza \
  --m-metadata-file sample-metadata.tsv \
  --p-formula transect_name \
  --p-reference-levels 'transect_name::Baquedano' \
  --o-differentials ancombc-results.qza

qiime composition da-barplot \
  --i-data ancombc-results.qza \
  --o-visualization ancombc-barplot.qzv
```

---

## 🛠️ Tools & Environment
* **Platform:** WSL2 (Ubuntu 22.04 LTS)
* **Software:** QIIME 2 (`qiime2-amplicon-2024.10`), DADA2, MAFFT, FastTree, ANCOM-BC
* **Database:** SILVA 138 (99% full-length 16S rRNA classifier)
