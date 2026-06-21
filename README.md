# Infant Gut Microbiome Pipeline
## 16S rRNA + Shotgun Metagenomics | Hall Lab / THRIVE Discovery Lab Style

**Author**: Mishal Shaheen | University of Manitoba – THRIVE Discovery Lab  
**Training**: Hall Laboratory, University of Birmingham  
**Dataset**: DIABIMMUNE Cohort (PRJNA290729) — Vatanen et al. *Cell* 2016  

---

## Quick Start (Mac M4, 16 GB RAM)

```bash
# 1. Start Docker Desktop (set 12 GB RAM, 8 CPUs in Settings → Resources)

# 2. Clone / set up project
mkdir -p ~/microbiome_project && cd ~/microbiome_project
# Copy all files from this package here

# 3. Build environment (first run only – pulls ~20 GB images)
bash scripts/pipeline.sh setup

# 4. Download public dataset
bash scripts/pipeline.sh download

# 5. Run 16S pipeline
bash scripts/pipeline.sh 16s

# 6. Run Shotgun MGS pipeline
bash scripts/pipeline.sh mgs

# 7. Open RStudio for analysis
docker compose -f docker/docker-compose.yml up -d r_analysis
open http://localhost:8787      # RStudio Server
# Then open r_analysis/analysis.R
```

---

## Project Structure

```
microbiome_project/
├── data/
│   ├── raw/                    # Raw FASTQ.gz files
│   ├── trimmed/                # FastP trimmed reads
│   └── host_removed/           # Hostile cleaned reads
├── results/
│   ├── qc/                     # FastQC + FastP reports
│   ├── assembly/               # MEGAHIT contigs
│   ├── taxonomy/               # MetaPhlAn4, Kraken2, QIIME2 outputs
│   ├── humann/                 # HUMAnN3 pathway tables
│   ├── diversity/              # QIIME2 diversity outputs
│   └── r_outputs/              # R analysis figures and tables
├── r_analysis/
│   └── analysis.R              # Full R statistical analysis
├── docker/
│   ├── docker-compose.yml      # All container services
│   └── hostile_db/             # Human genome index (cached)
└── scripts/
    └── pipeline.sh             # Master pipeline script
```

---

## Public Dataset: DIABIMMUNE (PRJNA290729)

| Parameter | Detail |
|-----------|--------|
| **Study** | Vatanen et al. *Cell* 2016, DOI: 10.1016/j.cell.2016.04.037 |
| **SRA Accession** | PRJNA290729 |
| **Sequencing** | 16S rRNA V4 (Illumina, paired-end) |
| **Samples** | 222 infants, longitudinal 0–3 years |
| **Groups** | Finland (FIN), Russia (RUS), Estonia (EST) |
| **Clinical variables** | T1D autoimmunity, delivery mode, antibiotics, breastfeeding, age |
| **Why this dataset?** | Well-documented, high-impact, strong group differences, rich clinical metadata |

**Download**:
```bash
# Option A: SRA Tools
prefetch --option-file accessions.txt
fastq-dump --split-files --gzip SRR*

# Option B: ENA Browser (faster)
# https://www.ebi.ac.uk/ena/browser/view/PRJNA290729
# Download FASTQ directly via FTP
```

---

## Pipeline Overview

### 16S rRNA Pipeline

| Step | Tool | Docker Image | Output |
|------|------|-------------|--------|
| QC report | FastQC | staphb/fastqc | HTML reports |
| Adapter trim | FastP | biocontainers/fastp | Trimmed FASTQ |
| Denoising | DADA2 (QIIME2) | quay.io/qiime2/amplicon | ASV table (.qza) |
| Taxonomy | SILVA 138.1 classifier | quay.io/qiime2/amplicon | taxonomy.qza |
| Diversity | QIIME2 core-metrics | quay.io/qiime2/amplicon | alpha, beta metrics |

**SILVA V4 Classifier Download** (one-time, ~1.7 GB):
```bash
wget https://data.qiime2.org/2024.5/common/silva-138-99-515-806-classifier.qza \
     -P results/
```

### Shotgun MGS Pipeline

| Step | Tool | Docker Image | Output |
|------|------|-------------|--------|
| QC report | FastQC | staphb/fastqc | HTML reports |
| Adapter trim | FastP | biocontainers/fastp | Trimmed FASTQ |
| Host removal | Hostile | ghcr.io/bede/hostile | Human-free FASTQ |
| Co-assembly | MEGAHIT | vout/megahit | Contigs (FASTA) |
| Assembly stats | seqtk (N50) | staphb/seqtk | N50, stats |
| Taxonomic profiling | MetaPhlAn4 | biobakery/metaphlan | Abundance table |
| Taxonomic profiling | Kraken2 + Bracken | staphb/kraken2 | .kreport, species table |
| Functional profiling | HUMAnN3 | biobakery/humann | Pathway abundances |
| Binning | CONCOCT | biocontainers/concoct | MAG bins |

### Statistical Analysis (R)

| Analysis | Tool/Function | Output |
|----------|--------------|--------|
| Alpha diversity | `estimate_richness()` + Kruskal-Wallis | Shannon, Chao1 plots |
| Beta diversity | `vegan::metaMDS()` + Bray-Curtis | NMDS ordination plots |
| Group significance | `vegan::adonis2()` | PermANOVA table (R², p-value) |
| Dispersion test | `vegan::betadisper()` | Homogeneity check |
| Clinical correlations | `Hmisc::rcorr()` Spearman | Bubble plot, scatter plots |
| Differential abundance | `ALDEx2` (CLR-based) | Volcano plot, table |
| Visualization | `phyloseq`, `ggplot2`, `pheatmap` | Pub-quality figures |

---

## Mac M4 Specific Notes

- **Architecture**: All containers use `--platform linux/amd64` (Rosetta 2 on M4)
- **Performance**: Expect ~30–50% speed reduction vs native ARM; fine for datasets <100 samples
- **RAM**: Allocate 12 GB to Docker; MetaPhlAn4 needs ~8 GB during DB indexing
- **Disk**: Budget ~120 GB total (images + databases + data + results)
- **MetaPhlan DB**: ~25 GB | Kraken2 standard DB: ~70 GB (use MiniKraken2 ~8 GB for testing)

**Recommended VS Code setup:**
```
Extensions:
  - ms-vscode-remote.remote-containers   (Dev Containers)
  - ms-azuretools.vscode-docker          (Docker management)
  - REditorSupport.r                     (R syntax)

Open container: Ctrl+Shift+P → "Dev Containers: Open Folder in Container"
Select: docker/docker-compose.yml → choose r_analysis service
```

---

## HPC / SLURM Translation

Replace Docker commands with module loads for HPC:

```bash
#!/bin/bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --partition=compute

module load FastQC/0.12.1 fastp/0.23.4 hostile/1.1.0
module load MEGAHIT/1.2.9 MetaPhlAn/4.1.0 Kraken2/2.1.3 Bracken/2.8
module load HUMAnN/3.9 QIIME2/2024.5
module load R/4.4.0

# Commands are identical; just remove "docker run ... " wrapper
fastqc *.fastq.gz -o qc/ --threads 16
```

**University of Manitoba Compute Canada / DRAC:**
```bash
module spider metaphlan    # find available versions
salloc --cpus-per-task=8 --mem=32G --time=04:00:00  # interactive session
```

---

## Interpreting Key Results

### NMDS
- **Stress < 0.1**: Excellent fit
- **Stress 0.1–0.2**: Good fit (acceptable for microbiome data)
- **Stress > 0.2**: Poor fit – consider PCoA or increase dimensions
- **Ellipses**: 95% confidence ellipses; non-overlapping = community differences

### PermANOVA
- **R²**: Proportion of variance explained by the grouping variable
- **p-value**: Significance after permutation testing (9999 permutations default)
- **Betadispersion**: If significant, differences may reflect dispersion not location

### Spearman Correlations
- **Rho > 0.3** with **p < 0.05**: Biologically meaningful correlation
- Clinical parameters to test: age, breastfeeding duration, antibiotic exposure, delivery mode

### ALDEx2
- **Effect size > 1 or < -1**: Biologically meaningful difference
- **BH-adjusted p < 0.05**: Statistically significant after multiple testing correction

---

## References

1. Vatanen T et al. (2016) Variation in Microbiome LPS Immunogenicity Contributes to Autoimmunity in Humans. *Cell* 165(4):842-853.
2. Callahan BJ et al. (2016) DADA2: High-resolution sample inference from Illumina amplicon data. *Nat Methods* 13:581-583.
3. Truong DT et al. (2015) MetaPhlAn2 for enhanced metagenomic taxonomic profiling. *Nat Methods* 12:902-903.
4. Beghini F et al. (2021) Integrating taxonomic, functional, and strain-level profiling of diverse microbial communities with bioBakery 3. *eLife* 10:e65088.
5. Fernandes AD et al. (2014) Unifying the analysis of high-throughput sequencing datasets. *PLoS Comput Biol* 10(5):e1003531. (ALDEx2)
6. Oksanen J et al. (2022) vegan: Community Ecology Package. R package version 2.6.4.
