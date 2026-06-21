# From 16S Reads to an NMDS Ordination — A Walkthrough

This tutorial follows a single, reproducible journey through the infant-gut 16S
workflow in this repo: **raw amplicon reads → quality control → DADA2 denoising →
ASV feature table → Bray–Curtis NMDS → PermANOVA**, and then explains how to read
the result. Every number below comes from an actual run of the pipeline on 8
DIABIMMUNE samples.

> **TL;DR result.** Eight infant-gut 16S samples from three countries ordinate
> cleanly in 2-D (NMDS stress = **0.066**). Country explains ~30% of community
> variation (PermANOVA R² = 0.30) but the effect is **not significant** at this
> small sample size (p = 0.24); group dispersions are homogeneous (betadisper
> p = 0.92), so that non-significance is a real, power-limited finding rather
> than a statistical artifact.

---

## 0. The dataset

- **Cohort:** DIABIMMUNE (Vatanen *et al.*, *Cell* 2016) — infant gut microbiome.
- **16S amplicon project:** **PRJNA497734** (16S rRNA **V4**, paired-end, 2×175 bp).
- ⚠️ **Important correction:** the project `PRJNA290729` named in some earlier docs
  is the DIABIMMUNE **shotgun WGS** arm — it contains *no* 16S amplicon data and
  cannot feed a DADA2/NMDS workflow. The 16S path uses **PRJNA497734**.

We use 8 samples spanning three countries (a balanced-as-possible 3 / 3 / 2 design,
chosen so the grouping variable has replication for PermANOVA):

| Sample (SRR) | Country | Raw read pairs |
|---|---|---|
| SRR8115853 | Finland (FIN) | 3,314 |
| SRR8119313 | Finland (FIN) | 3,367 |
| SRR8116173 | Finland (FIN) | 3,490 |
| SRR8115938 | Russia (RUS)  | 3,655 |
| SRR8115879 | Russia (RUS)  | 4,159 |
| SRR8115952 | Russia (RUS)  | 4,388 |
| SRR8120881 | Estonia (EST) | 6,394 |
| SRR8120657 | Estonia (EST) | 6,436 |

These are small runs by design — the whole journey runs in minutes on a laptop.

---

## 1. The journey, step by step

```
 FASTQ (ENA)  ─▶  FastQC / FastP   ─▶  QIIME 2 import  ─▶  DADA2 denoise
   raw reads        quality check        (manifest)         (ASVs, 170/170)
                                                                  │
   metadata.tsv ◀──────────────────────────────────────────  feature-table.tsv
        │                                                     (128 ASVs × 8)
        ▼
   R: Bray–Curtis  ─▶  NMDS ordination  ─▶  PermANOVA + betadisper
                          (figures.pdf)        (statistical inference)
```

### Step 1 — Get the reads (ENA, no `sra-tools` needed)

FASTQs are pulled directly from ENA over HTTPS. The ENA path rule for a 7-digit
accession is `vol1/fastq/<first6>/00<last-digit>/<acc>/<acc>_{1,2}.fastq.gz`:

```bash
bash scripts/pipeline.sh download    # fetches the samples into data/raw/
```

### Step 2 — Quality control (FastQC + FastP)

FastQC summarises per-base quality; FastP produces trimming reports. These are
**QC reports only** — DADA2 works best on *raw* reads (see Step 4), so we do not
quality-trim before denoising.

### Step 3 — Import into QIIME 2

A tab-separated **manifest** maps each sample-id to its forward/reverse FASTQ.
Reads are imported as `SampleData[PairedEndSequencesWithQuality]`.

### Step 4 — DADA2 denoising (the key parameter choice)

DADA2 turns reads into **ASVs** (amplicon sequence variants — exact sequences,
not 97%-clustered OTUs). The one parameter that matters most here is the
**truncation length**:

- The reads are **2×175 bp**. The V4 amplicon is ~253 bp, so forward+reverse
  reads overlap generously.
- We truncate at **170 / 170** — trimming ~5 bp of low-quality tail while keeping
  ~87 bp of overlap for merging.
- A common textbook default of **250 / 200 would discard *every* read** (you
  cannot truncate a 175 bp read to 250 bp). Matching trunc-length to read-length
  is the single most common DADA2 failure mode.

Read survival through DADA2 (`results/exported/denoising-stats/stats.tsv`):

| Sample | input | filtered | merged | non-chimeric | % kept |
|---|---|---|---|---|---|
| SRR8115853 | 3,314 | 3,237 | 3,184 | 3,090 | 93.2% |
| SRR8115879 | 4,159 | 3,760 | 3,672 | 3,505 | 84.3% |
| SRR8115938 | 3,655 | 3,234 | 2,931 | 2,818 | 77.1% |
| SRR8115952 | 4,388 | 3,952 | 3,821 | 3,767 | 85.9% |
| SRR8116173 | 3,490 | 3,398 | 3,363 | 3,361 | 96.3% |
| SRR8119313 | 3,367 | 3,119 | 2,967 | 2,935 | 87.2% |
| SRR8120657 | 6,436 | 3,938 | 2,408 | 2,394 | 37.2% |
| SRR8120881 | 6,394 | 3,723 | 2,299 | 2,284 | 35.7% |

> Reading the table: most reads survive filtering; the biggest losses for the two
> Estonian samples happen at the **merge** step (lower read-pair overlap quality),
> which is normal and still leaves 2,200–2,400 high-confidence reads each — ample
> for ordination.

### Step 5 — Export the feature table

The ASV table is exported and converted to TSV:
`results/exported/feature-table.tsv` → **128 ASVs × 8 samples**. This single file
is everything the ordination needs.

### Step 6 — Bray–Curtis → NMDS → PermANOVA (in R)

```bash
docker compose -f docker/docker-compose.yml run --rm r_analysis \
  Rscript /home/rstudio/analysis/analysis.R
```

What happens inside:

1. **Rarefaction** to even depth (the smallest sample) so that differences in
   sequencing effort don't masquerade as biological differences.
2. **Bray–Curtis dissimilarity** between every pair of samples. Bray–Curtis is an
   abundance-weighted measure: 0 = identical communities, 1 = no shared taxa.
3. **NMDS** (non-metric multidimensional scaling) places the samples in 2-D so
   that the *rank order* of pairwise distances is preserved as faithfully as
   possible. Its quality is summarised by **stress**.
4. **PermANOVA** (`adonis2`) tests whether *country* explains a significant share
   of the between-sample distances, and **betadisper** checks the test's key
   assumption.

---

## 2. The result

![NMDS — Bray–Curtis, coloured by country](figures/nmds_bray_8samples.png)

*Circles/triangles/squares are samples; large diamonds are per-country centroids.*

### Reading the NMDS

- **Stress = 0.066.** Rule of thumb: <0.05 excellent, <0.1 great, <0.2 usable,
  >0.3 unreliable. At 0.066 the 2-D picture is a faithful representation of the
  real multi-dimensional distances — you can trust what you see.
- **Axes are unitless and have no inherent direction.** In NMDS, only *relative*
  positions matter; "NMDS1" is not a gradient of anything in particular. Rotating
  or flipping the plot would be equally valid.
- **What we see:** the Finnish samples sit toward the top, Russian samples toward
  the bottom, Estonian samples to the right — but the groups **overlap** and the
  centroids are close together. There is a hint of structure, not clean
  separation.

### Reading the statistics

**PermANOVA — does community composition differ by country?**

| Term | Df | R² | F | p (9,999 perm) |
|---|---|---|---|---|
| country  | 2 | 0.304 | 1.09 | **0.242** |
| residual | 5 | 0.696 | | |

- **R² = 0.30** → country is associated with ~30% of the total compositional
  variation. That sounds sizeable, but with only 8 samples R² is inflated and
  easily produced by chance.
- **p = 0.24** → not significant. We **cannot reject** the null hypothesis that
  the three countries share the same average community composition. The visual
  hint of clustering is within what random shuffling produces.

**Betadispersion — is the PermANOVA trustworthy here?**

| Term | Df | F | p |
|---|---|---|---|
| groups | 2 | 0.13 | **0.919** |

- PermANOVA can be fooled when groups differ in *spread* (dispersion) rather than
  *location* (centroid). Betadisper tests that. Here p = 0.92 → dispersions are
  statistically indistinguishable, so the assumption holds. The non-significant
  PermANOVA reflects a genuine absence of a detectable location shift, **not** a
  dispersion artifact.

### Honest interpretation & caveats

- **Biology:** in this small slice of DIABIMMUNE, infant gut communities do not
  separate significantly by country. That is plausible — early-life gut
  microbiota are highly individual and dominated by factors like age, delivery
  mode, feeding, and antibiotics, which are not modelled here.
- **Power:** n = 8 (3/3/2) is far too small to detect modest country effects. The
  published DIABIMMUNE country differences emerge across *hundreds* of infants.
  Expect to need ~8–10+ samples **per country** before a country signal becomes
  detectable.
- **Scope:** this run is taxonomy-free (no SILVA classifier) and uses no clinical
  covariates, so it produces the NMDS + country PermANOVA only. Adding a taxonomy
  classifier and a richer `metadata.tsv` unlocks the full `analysis.R`
  (alpha-diversity, phylum bars, genus heatmap, clinical correlations, ALDEx2).

---

## 3. Reproduce it

```bash
bash scripts/pipeline.sh setup       # pull the 16S images (qiime2 + bioconductor + QC)
bash scripts/pipeline.sh download    # 16S samples from PRJNA497734 into data/raw/
bash scripts/pipeline.sh 16s         # QIIME2 import -> DADA2 (170/170) -> feature-table.tsv
docker compose -f docker/docker-compose.yml run --rm r_analysis \
  Rscript /home/rstudio/analysis/analysis.R     # NMDS + PermANOVA -> results/r_outputs/
```

Outputs land in `results/r_outputs/`:
`figures.pdf` (the NMDS plot), `nmds_scores.csv` (sample coordinates), and
`permanova_results.txt` (the statistics above).

For a minimal, dependency-light NMDS (vegan only, no phyloseq stack), use the
focused driver instead: `r_analysis/nmds_analysis.R`.

---

## 4. Gotchas worth remembering

| Trap | Fix |
|---|---|
| Wrong dataset (`PRJNA290729` is WGS, not 16S) | Use **PRJNA497734** for 16S |
| `prefetch`/`fastq-dump` not installed | Download FASTQs directly from **ENA HTTPS** |
| DADA2 trunc-len 250/200 on 175 bp reads → 0 reads | Truncate at **170/170** |
| Script exported the table *after* steps that crash | **Export right after DADA2**, before optional taxonomy/diversity |
| `~/results` expands to `/root` in the container | Use **absolute** `/home/rstudio/results` paths |
| Native pipe `\|>` with a `.` placeholder | Use explicit calls (`.` is magrittr-only) |
| n = 3 ⇒ NMDS stress trivially 0, PermANOVA undefined | Use enough samples **per group** for real inference |
