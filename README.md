# 16S rRNA Amplicon Sequencing Analysis of Atacama Desert Soil Microbiome

This repository documents an end-to-end 16S rRNA amplicon sequencing workflow using **QIIME 2 (v2024.10)** to characterize bacterial and archaeal communities in hyper-arid soil samples from the Atacama Desert, Chile. The study compares microbial diversity and composition across two geographic transects (**Baquedano** and **Yungay**) as well as soil samples with and without **vegetation**.

---

## 📁 Repository Structure

* **`atacama_qiime2_pipeline.sh`** — Complete, reproducible shell script containing all QIIME 2 commands executed in this study.
* **`images/`** — Quality control plots, taxonomic bar charts, 3D PCoA plots, alpha/beta diversity boxplots, and genus-level differential abundance results.
* **`results/`** — Exported taxonomic abundance tables (Phylum & Genus levels), statistical test outputs (Kruskal-Wallis & PERMANOVA), sample metadata (`sample-metadata.tsv`), and provenance log (`workflow-provenance.bash`).

---

## 🔬 Workflow & Key Findings

### 1. Data Import & Demultiplexing
Raw paired-end reads and barcode files were imported in EMP format and demultiplexed using sample metadata (**75 samples**, **472,199 total raw reads**).

### 2. Quality Control & Denoising (DADA2)
Based on interactive quality plots, forward reads maintained high Phred quality scores (>30) up to 150 bp, while reverse reads were trimmed at the 5' end (13 bp) and truncated at 140 bp to remove low-quality bases before merging. Features present in fewer than 2 samples were filtered out, retaining **54 samples**, **865 unique ASVs**, and **203,577 total sequence reads**.

| Forward Reads Quality | Reverse Reads Quality |
| :---: | :---: |
| ![Forward Quality Plot](images/02_forward_quality_plot.png) | ![Reverse Quality Plot](images/01_reverse_quality_plot.png) |

---

### 3. Taxonomic Classification (SILVA 138)
Denoised ASVs were classified using a Naive Bayes classifier trained on the **SILVA 138** reference database (clustered at 99% sequence similarity).

* **Dominant Phyla:** Soil communities across both transects were heavily dominated by **Actinobacteriota** (reaching up to ~83% relative abundance in certain samples) and **Proteobacteria**, followed by **Firmicutes** and **Chloroflexi** (more prominent in Baquedano).
* **Dominant Genera:** Stress-tolerant desert genera such as *Rubrobacter*, *Solirubrobacter*, *Blastococcus*, and *Streptomyces* were consistently abundant.

| Phylum Level (Level 2) | Genus Level (Level 6) |
| :---: | :---: |
| ![Phylum Barplot](images/03_taxa_phylum.png) | ![Genus Barplot](images/04_taxa_genus.png) |

---

### 4. Alpha & Beta Diversity Analysis
Samples were rarefied to an even sampling depth of **1,500 reads per sample**, retaining **50 samples (92.59%)** and **75,000 total rarefied reads** (`50 × 1,500`).

* **Effect of Vegetation on Alpha Diversity:** While geographic transect (`transect_name`) showed no significant difference in within-sample diversity (**Shannon `p = 0.165`**, **Faith's PD `p = 0.662`**), the presence of **vegetation** strongly increased microbial richness and phylogenetic diversity (**Shannon `p = 0.00496`**, **Faith's PD `p = 0.000007`**).
* **Community Clustering (Beta Diversity):** Unweighted UniFrac PCoA and **PERMANOVA** confirmed distinct microbial community structures between transects (**`pseudo-F = 2.96, p = 0.003`**), with an even clearer clustering pattern driven by **vegetation** presence.

| Shannon Diversity (Vegetation) | Faith's Phylogenetic Diversity (Vegetation) |
| :---: | :---: |
| ![Shannon Vegetation](images/09_shannon_vegetation.png) | ![Faith PD Vegetation](images/11_faith_pd_vegetation.png) |

| 3D PCoA by Transect | 3D PCoA by Vegetation |
| :---: | :---: |
| ![3D PCoA Transect](images/05_3D_PCoA_transect_name.png) | ![3D PCoA Vegetation](images/06_3D_PCoA_vegetation.png) |

---

### 5. Genus-Level Differential Abundance (ANCOM-BC)
To improve taxonomic interpretability, the ASV table was collapsed to the **Genus level (Level 6)** and analyzed with **ANCOM-BC** using `Baquedano` as the reference group. Several taxa belonging to *Chloroflexi*, *Actinobacteriota*, and *Proteobacteria* were significantly enriched (blue) or depleted (orange) in the hyper-arid `Yungay` transect.

![ANCOM-BC Genus Barplot](images/13_ANCOMBC_genus_plot.png)

---

### Hierarchical Community Composition & Phylogenetic Tree
To visualize multi-level taxonomic proportions and evolutionary relationships across all 865 ASVs, an interactive **Krona** chart and a rooted phylogenetic tree (visualized in **iTOL**) were generated:

| Interactive Krona Chart | Rooted Phylogenetic Tree (iTOL) |
| :---: | :---: |
| ![Krona Pie Chart](images/15_krona_pie_chart.jpg) | ![Phylogenetic Tree](images/14_phylogenetic_tree.jpg) |

## 🛠️ Environment & Dependencies
* **OS / Platform:** Windows Subsystem for Linux 2 (WSL2 — Ubuntu 22.04 LTS)
* **Bioinformatics Suite:** QIIME 2 (`qiime2-amplicon-2024.10`), DADA2, MAFFT, FastTree, ANCOM-BC
* **Reference Database:** SILVA 138 (99% full-length 16S rRNA classifier)

