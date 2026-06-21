#!/usr/bin/env bash
# =============================================================================
# Infant Gut Microbiome Pipeline
# 16S rRNA + Shotgun Metagenomics | Hall Lab / THRIVE style
# Mac Air M4 (16 GB RAM) | Docker + VS Code | Linux/HPC compatible
# =============================================================================
# Author: Mishal Shaheen | University of Manitoba – THRIVE Discovery Lab
# Trained at: Hall Laboratory, University of Birmingham
# Dataset: DIABIMMUNE cohort (PRJNA290729) – infant gut 16S rRNA V4
# =============================================================================
# USAGE:
#   bash 01_setup_mac.sh              # First-time Mac M4 Docker setup
#   bash 02_download_dataset.sh       # Download public dataset
#   bash 03_16s_pipeline.sh           # Run 16S rRNA pipeline
#   bash 04_mgs_pipeline.sh           # Run Shotgun MGS pipeline
#
# Run on HPC (SLURM) by replacing docker run ... with:
#   module load FastQC fastp metaphlan2 kraken2
# =============================================================================

set -euo pipefail

# ─── USER CONFIGURATION ──────────────────────────────────────────────────────
BASE_DIR="$(cd "$(dirname "$0")/.." && pwd)"
DATA_DIR="${BASE_DIR}/data/raw"
RESULTS_DIR="${BASE_DIR}/results"
THREADS=8          # M4 has 10 cores; use 8 for pipeline, 2 for system
RAM_GB=12          # Leave 4 GB for macOS (16 GB total)

# ─── COLOUR CODES ────────────────────────────────────────────────────────────
GREEN='\033[0;32m'; YELLOW='\033[1;33m'; RED='\033[0;31m'; NC='\033[0m'
info()    { echo -e "${GREEN}[INFO]${NC}  $1"; }
warning() { echo -e "${YELLOW}[WARN]${NC}  $1"; }
error()   { echo -e "${RED}[ERROR]${NC} $1"; exit 1; }

# =============================================================================
# SCRIPT 01: MAC M4 DOCKER SETUP
# Save as: scripts/01_setup_mac.sh
# =============================================================================

setup_mac_docker() {
    info "Setting up bioinformatics environment on Mac M4..."

    # ── Check Docker is running ───────────────────────────────────────────────
    docker info > /dev/null 2>&1 || error "Docker Desktop is not running. Start it first."
    info "Docker is running ✓"

    # ── Increase Docker Desktop resources (do this in Docker Desktop UI) ─────
    # Settings → Resources → CPUs: 8, Memory: 12 GB, Swap: 2 GB, Disk: 100 GB
    warning "Ensure Docker Desktop has ≥12 GB RAM and ≥8 CPUs assigned."
    warning "Go to: Docker Desktop → Settings → Resources"

    # ── VS Code Extensions to install ────────────────────────────────────────
    info "Recommended VS Code extensions:"
    echo "  code --install-extension ms-vscode-remote.remote-containers"
    echo "  code --install-extension ms-azuretools.vscode-docker"
    echo "  code --install-extension REditorSupport.r"
    echo "  code --install-extension nickdemayo.vscode-json-editor"

    # ── Create project structure ──────────────────────────────────────────────
    mkdir -p "${BASE_DIR}"/{data/{raw,qc_trimmed,host_removed},results/{qc,assembly,taxonomy,humann,bins,diversity},r_analysis,docker,scripts}
    info "Project directory structure created at: ${BASE_DIR}"

    # ── Pull Docker images (one-time, large downloads) ────────────────────────
    info "Pulling bioinformatics Docker images (this takes time on first run)..."
    docker pull --platform linux/amd64 staphb/fastqc:latest
    docker pull --platform linux/amd64 biocontainers/fastp:v0.20.1_cv1
    docker pull --platform linux/amd64 ghcr.io/bede/hostile:latest
    docker pull --platform linux/amd64 vout/megahit:latest
    docker pull --platform linux/amd64 biobakery/metaphlan:4.1.0
    docker pull --platform linux/amd64 staphb/kraken2:latest
    docker pull --platform linux/amd64 biobakery/humann:3.9
    docker pull --platform linux/amd64 quay.io/qiime2/amplicon:2024.5
    docker pull --platform linux/amd64 bioconductor/bioconductor_docker:RELEASE_3_19

    # ── Download Hostile human reference (for host removal) ───────────────────
    info "Downloading Hostile human-t2t-hla reference index (~4 GB)..."
    docker run --platform linux/amd64 --rm \
        -v "${BASE_DIR}/docker/hostile_db:/cache" \
        -e HOSTILE_CACHE=/cache \
        ghcr.io/bede/hostile:latest \
        hostile fetch --name human-t2t-hla

    info "Setup complete ✓  Run scripts/02_download_dataset.sh next."
}

# =============================================================================
# SCRIPT 02: DOWNLOAD PUBLIC DATASET
# Dataset: DIABIMMUNE 16S amplicon – combined microbiome studies (Vatanen 2016)
# ENA/SRA accession: PRJNA497734  |  16S rRNA V4, paired ~2x175 bp
# 3 countries: Finland (FIN), Russia (RUS), Estonia (EST)
# NOTE: PRJNA290729 (named in earlier drafts) is the DIABIMMUNE *shotgun WGS*
#       arm – it contains NO 16S amplicon data. Use it only for the mgs
#       workflow; the 16S/NMDS path must use PRJNA497734.
# Downloaded directly from ENA over HTTPS (no sra-tools dependency).
# =============================================================================

download_dataset() {
    info "Downloading DIABIMMUNE 16S rRNA dataset (PRJNA497734) from ENA..."

    # ── Sample list: 3 smallest paired AMPLICON runs, 1 per country ───────────
    # Verified 16S V4 (2x175 bp). This is a fast end-to-end TEST set; for a
    # meaningful NMDS/PermANOVA use more samples per country (e.g. 8–10).
    # Browse the cohort: https://www.ebi.ac.uk/ena/browser/view/PRJNA497734
    declare -a SAMPLES=(
        "SRR8115853"   # Finland (FIN)
        "SRR8115938"   # Russia  (RUS)
        "SRR8120881"   # Estonia (EST)
    )

    mkdir -p "${DATA_DIR}"
    # Direct ENA HTTPS download (no sra-tools). ENA path rule for a 7-digit
    # accession: vol1/fastq/<first6>/00<last-digit>/<acc>/<acc>_{1,2}.fastq.gz
    for SRR in "${SAMPLES[@]}"; do
        info "Downloading ${SRR} from ENA..."
        SUBDIR="00${SRR: -1}"
        BASEURL="https://ftp.sra.ebi.ac.uk/vol1/fastq/${SRR:0:6}/${SUBDIR}/${SRR}"
        curl -fsSL -o "${DATA_DIR}/${SRR}_1.fastq.gz" "${BASEURL}/${SRR}_1.fastq.gz"
        curl -fsSL -o "${DATA_DIR}/${SRR}_2.fastq.gz" "${BASEURL}/${SRR}_2.fastq.gz"
    done

    # ── Sample metadata ───────────────────────────────────────────────────────
    # analysis.R needs results/metadata.tsv (sample-id + a grouping column such
    # as country) for NMDS/PermANOVA. Build it from the ENA/SRA run table.
    info "Sample/clinical metadata (country, T1D, antibiotics, delivery mode):"
    echo "  ENA: https://www.ebi.ac.uk/ena/browser/view/PRJNA497734"
    echo "  SRA Run Selector: SraRunTable.txt (geo_loc_name -> country)"
    echo "  Paper: Vatanen et al. (2016) Cell 165(4):842-853"
    echo "  DOI:   https://doi.org/10.1016/j.cell.2016.04.037"
}

# =============================================================================
# SCRIPT 03: 16S rRNA PIPELINE
# FASTQ → QC → DADA2/QIIME2 → Taxonomy → Diversity
# =============================================================================

run_16s_pipeline() {
    info "=== 16S rRNA PIPELINE START ==="

    # ─── STEP 1: Quality Control with FastQC ─────────────────────────────────
    info "Step 1: FastQC quality report..."
    mkdir -p "${RESULTS_DIR}/qc/fastqc_raw"
    docker run --platform linux/amd64 --rm \
        -v "${DATA_DIR}:/data" \
        -v "${RESULTS_DIR}/qc/fastqc_raw:/output" \
        staphb/fastqc:latest \
        fastqc /data/*.fastq.gz -o /output --threads "${THREADS}"
    info "FastQC complete. Check ${RESULTS_DIR}/qc/fastqc_raw/*.html"

    # ─── STEP 2: Adapter Trimming with FastP ─────────────────────────────────
    info "Step 2: FastP adapter trimming and quality filtering..."
    mkdir -p "${DATA_DIR}/trimmed" "${RESULTS_DIR}/qc/fastp"
    for R1 in "${DATA_DIR}"/*_1.fastq.gz; do
        SAMPLE=$(basename "$R1" _1.fastq.gz)
        R2="${DATA_DIR}/${SAMPLE}_2.fastq.gz"
        docker run --platform linux/amd64 --rm \
            -v "${DATA_DIR}:/data" \
            -v "${RESULTS_DIR}/qc/fastp:/qc" \
            biocontainers/fastp:v0.20.1_cv1 \
            fastp \
                -i "/data/${SAMPLE}_1.fastq.gz" \
                -I "/data/${SAMPLE}_2.fastq.gz" \
                -o "/data/trimmed/${SAMPLE}_1_trimmed.fastq.gz" \
                -O "/data/trimmed/${SAMPLE}_2_trimmed.fastq.gz" \
                --html "/qc/${SAMPLE}_fastp.html" \
                --json "/qc/${SAMPLE}_fastp.json" \
                --thread "${THREADS}" \
                --detect_adapter_for_pe \
                --cut_tail --cut_mean_quality 20 \
                --length_required 100
    done

    # ─── STEP 3: Import into QIIME2 ──────────────────────────────────────────
    # DADA2 best practice: import RAW reads and let DADA2 do quality truncation
    # (do NOT quality-trim with fastp first). FastQC/FastP above are QC-only.
    info "Step 3: Importing raw reads into QIIME2..."
    MANIFEST="${RESULTS_DIR}/manifest.tsv"
    echo -e "sample-id\tforward-absolute-filepath\treverse-absolute-filepath" > "${MANIFEST}"
    for R1 in "${DATA_DIR}"/*_1.fastq.gz; do
        SAMPLE=$(basename "$R1" _1.fastq.gz)
        echo -e "${SAMPLE}\t/data/raw/${SAMPLE}_1.fastq.gz\t/data/raw/${SAMPLE}_2.fastq.gz" >> "${MANIFEST}"
    done

    docker run --platform linux/amd64 --rm \
        -v "${BASE_DIR}/data:/data" \
        -v "${RESULTS_DIR}:/results" \
        quay.io/qiime2/amplicon:2024.5 \
        qiime tools import \
            --type 'SampleData[PairedEndSequencesWithQuality]' \
            --input-path /results/manifest.tsv \
            --input-format PairedEndFastqManifestPhred33V2 \
            --output-path /results/demux-paired-end.qza

    # ─── STEP 4: DADA2 Denoising (ASV generation) ────────────────────────────
    # PRJNA497734 reads are 2x175 bp -> truncate at 170/170 (trims low-quality
    # tail, keeps ~87 bp overlap for merging). 250/200 would discard ALL reads.
    # Adjust per the FastQC quality plots if your reads differ.
    info "Step 4: DADA2 denoising – ASV generation..."
    docker run --platform linux/amd64 --rm \
        -v "${RESULTS_DIR}:/results" \
        quay.io/qiime2/amplicon:2024.5 \
        qiime dada2 denoise-paired \
            --i-demultiplexed-seqs /results/demux-paired-end.qza \
            --p-trunc-len-f 170 \
            --p-trunc-len-r 170 \
            --p-n-threads "${THREADS}" \
            --o-table /results/table.qza \
            --o-representative-sequences /results/rep-seqs.qza \
            --o-denoising-stats /results/denoising-stats.qza \
            --verbose

    # ─── STEP 5: Export feature table for R / NMDS (the key NMDS output) ──────
    # Done immediately after DADA2 so the ASV table is ALWAYS produced,
    # independent of the optional taxonomy/diversity steps below. (Previously
    # the export sat after those steps and never ran when they failed.)
    info "Step 5: Exporting ASV feature table + denoising stats..."
    docker run --platform linux/amd64 --rm \
        -v "${RESULTS_DIR}:/results" \
        quay.io/qiime2/amplicon:2024.5 \
        bash -c "
        qiime tools export --input-path /results/table.qza --output-path /results/exported
        qiime tools export --input-path /results/denoising-stats.qza --output-path /results/exported/denoising-stats
        biom convert -i /results/exported/feature-table.biom -o /results/exported/feature-table.tsv --to-tsv
        "
    info "Feature table ready: ${RESULTS_DIR}/exported/feature-table.tsv"

    # ─── STEP 6 (optional): Taxonomy (SILVA) – NOT needed for Bray-Curtis NMDS
    SILVA_CLASSIFIER="${RESULTS_DIR}/silva-138-99-515-806-classifier.qza"
    if [ -f "${SILVA_CLASSIFIER}" ]; then
        info "Step 6: Taxonomic classification with SILVA 138.1..."
        docker run --platform linux/amd64 --rm \
            -v "${RESULTS_DIR}:/results" \
            quay.io/qiime2/amplicon:2024.5 \
            qiime feature-classifier classify-sklearn \
                --i-classifier /results/silva-138-99-515-806-classifier.qza \
                --i-reads /results/rep-seqs.qza \
                --p-n-jobs "${THREADS}" \
                --o-classification /results/taxonomy.qza
        docker run --platform linux/amd64 --rm \
            -v "${RESULTS_DIR}:/results" \
            quay.io/qiime2/amplicon:2024.5 \
            qiime tools export --input-path /results/taxonomy.qza \
                --output-path /results/exported/taxonomy
    else
        warning "Step 6 skipped: SILVA classifier not found (not needed for NMDS)."
        echo "  To enable taxonomy, download into ${RESULTS_DIR}:"
        echo "    https://data.qiime2.org/2024.5/common/silva-138-99-515-806-classifier.qza"
    fi

    # ─── STEP 7 (optional): Phylogenetic diversity – needs a tree + metadata ──
    if [ -f "${RESULTS_DIR}/rooted-tree.qza" ] && [ -f "${RESULTS_DIR}/metadata.tsv" ]; then
        info "Step 7: Phylogenetic core-metrics diversity..."
        docker run --platform linux/amd64 --rm \
            -v "${RESULTS_DIR}:/results" \
            quay.io/qiime2/amplicon:2024.5 \
            qiime diversity core-metrics-phylogenetic \
                --i-table /results/table.qza \
                --i-phylogeny /results/rooted-tree.qza \
                --p-sampling-depth 5000 \
                --m-metadata-file /results/metadata.tsv \
                --output-dir /results/diversity/core-metrics
    else
        warning "Step 7 skipped: rooted-tree.qza / metadata.tsv not present."
        echo "  (Bray-Curtis NMDS in analysis.R does NOT require a phylogenetic tree.)"
    fi

    info "=== 16S PIPELINE COMPLETE ==="
    info "Results in: ${RESULTS_DIR}/exported/"
    info "Next: run r_analysis/analysis.R (full) or nmds_analysis.R (focused) for NMDS"
}

# =============================================================================
# SCRIPT 04: SHOTGUN METAGENOMICS PIPELINE
# FASTQ → QC → Host removal → Assembly → Taxonomy → Function
# =============================================================================

run_mgs_pipeline() {
    info "=== SHOTGUN MGS PIPELINE START ==="

    # ─── STEP 1-2: FastQC + FastP (same as 16S) ──────────────────────────────
    info "Step 1-2: FastQC + FastP QC (same as 16S pipeline above)"
    # … (reuse Step 1-2 commands from run_16s_pipeline)

    # ─── STEP 3: Host Read Removal with Hostile ───────────────────────────────
    info "Step 3: Removing human host reads with Hostile..."
    mkdir -p "${DATA_DIR}/host_removed"
    for R1 in "${DATA_DIR}/trimmed"/*_1_trimmed.fastq.gz; do
        SAMPLE=$(basename "$R1" _1_trimmed.fastq.gz)
        docker run --platform linux/amd64 --rm \
            -v "${DATA_DIR}:/data" \
            -v "${BASE_DIR}/docker/hostile_db:/cache" \
            -e HOSTILE_CACHE=/cache \
            ghcr.io/bede/hostile:latest \
            hostile clean \
                --fastq1 "/data/trimmed/${SAMPLE}_1_trimmed.fastq.gz" \
                --fastq2 "/data/trimmed/${SAMPLE}_2_trimmed.fastq.gz" \
                --out-dir "/data/host_removed" \
                --threads "${THREADS}" \
                --index human-t2t-hla
        info "Host removal complete for ${SAMPLE}"
    done

    # ─── STEP 4: Metagenome Assembly with MEGAHIT ─────────────────────────────
    info "Step 4: Metagenome co-assembly with MEGAHIT..."
    # Collect all host-removed reads for co-assembly
    R1_FILES=$(ls "${DATA_DIR}/host_removed/"*_1*.fastq.gz | tr '\n' ',' | sed 's/,$//')
    R2_FILES=$(ls "${DATA_DIR}/host_removed/"*_2*.fastq.gz | tr '\n' ',' | sed 's/,$//')

    docker run --platform linux/amd64 --rm \
        -v "${DATA_DIR}:/data" \
        -v "${RESULTS_DIR}/assembly:/assembly" \
        vout/megahit:latest \
        megahit \
            -1 "${R1_FILES}" \
            -2 "${R2_FILES}" \
            -o /assembly/megahit_output \
            --num-cpu-threads "${THREADS}" \
            --memory 0.75 \
            --min-contig-len 500 \
            --verbose

    # Calculate assembly stats with seqtk (as learned at Hall Lab)
    info "Assembly stats (N50 calculation)..."
    docker run --platform linux/amd64 --rm \
        -v "${RESULTS_DIR}/assembly:/assembly" \
        biocontainers/seqtk:1.3--hed695b0_2 \
        bash -c "
        seqtk seq -a /assembly/megahit_output/final.contigs.fa | \
            awk 'NR%2==0{print length(\$0)}' > /assembly/lens.txt
        sort -nr /assembly/lens.txt > /assembly/sorted.txt
        awk '{lens[NR]=\$1; sum+=\$1} END{target=sum/2; cum=0;
             for(i=1;i<=NR;i++){cum+=lens[i];
             if(cum>=target){print \"N50: \"lens[i]; exit}}}' /assembly/sorted.txt
        "

    # ─── STEP 5a: Taxonomic Profiling with MetaPhlAn4 ────────────────────────
    info "Step 5a: MetaPhlAn4 taxonomic profiling..."
    mkdir -p "${RESULTS_DIR}/taxonomy/metaphlan"
    for R1 in "${DATA_DIR}/host_removed/"*_1*.fastq.gz; do
        SAMPLE=$(basename "$R1" | sed 's/_1.*//g')
        docker run --platform linux/amd64 --rm \
            -v "${DATA_DIR}:/data" \
            -v "${RESULTS_DIR}/taxonomy/metaphlan:/output" \
            -v "${BASE_DIR}/docker/metaphlan_db:/metaphlan_db" \
            biobakery/metaphlan:4.1.0 \
            metaphlan \
                "/data/host_removed/${SAMPLE}_1.fastq.gz,/data/host_removed/${SAMPLE}_2.fastq.gz" \
                --bowtie2db /metaphlan_db \
                --index mpa_vOct22_CHOCOPhlAnSGB_202212 \
                --input_type fastq \
                --nproc "${THREADS}" \
                -o "/output/${SAMPLE}_profile.txt"
    done

    # Merge all MetaPhlAn4 profiles into a single table
    docker run --platform linux/amd64 --rm \
        -v "${RESULTS_DIR}/taxonomy/metaphlan:/output" \
        biobakery/metaphlan:4.1.0 \
        merge_metaphlan_tables.py /output/*_profile.txt > \
            "${RESULTS_DIR}/taxonomy/metaphlan/merged_abundance_table.txt"

    # ─── STEP 5b: Taxonomic Profiling with Kraken2 + Bracken ─────────────────
    info "Step 5b: Kraken2 + Bracken classification..."
    # NOTE: For M4, use MiniKraken2 DB (~8 GB) for testing
    # Full standard DB ~70 GB – use on HPC
    mkdir -p "${RESULTS_DIR}/taxonomy/kraken2"
    for R1 in "${DATA_DIR}/host_removed/"*_1*.fastq.gz; do
        SAMPLE=$(basename "$R1" | sed 's/_1.*//g')
        docker run --platform linux/amd64 --rm \
            -v "${DATA_DIR}:/data" \
            -v "${RESULTS_DIR}/taxonomy/kraken2:/output" \
            -v "${BASE_DIR}/docker/kraken2_db:/kraken2_db" \
            staphb/kraken2:latest \
            kraken2 \
                --db /kraken2_db \
                --paired \
                --threads "${THREADS}" \
                --gzip-compressed \
                --report "/output/${SAMPLE}.kreport" \
                --output "/output/${SAMPLE}.kraken" \
                "/data/host_removed/${SAMPLE}_1.fastq.gz" \
                "/data/host_removed/${SAMPLE}_2.fastq.gz"

        # Bracken abundance re-estimation at species level
        docker run --platform linux/amd64 --rm \
            -v "${RESULTS_DIR}/taxonomy/kraken2:/output" \
            -v "${BASE_DIR}/docker/kraken2_db:/kraken2_db" \
            staphb/kraken2:latest \
            bracken \
                -d /kraken2_db \
                -i "/output/${SAMPLE}.kreport" \
                -o "/output/${SAMPLE}_bracken_species.txt" \
                -w "/output/${SAMPLE}_bracken_species.kreport" \
                -r 150 -l S -t 10
    done

    # ─── STEP 6: Functional Profiling with HUMAnN3 ────────────────────────────
    info "Step 6: Functional profiling with HUMAnN3..."
    mkdir -p "${RESULTS_DIR}/humann"
    for R1 in "${DATA_DIR}/host_removed/"*_1*.fastq.gz; do
        SAMPLE=$(basename "$R1" | sed 's/_1.*//g')
        # Concatenate paired-end reads for HUMAnN3
        cat "${DATA_DIR}/host_removed/${SAMPLE}_1.fastq.gz" \
            "${DATA_DIR}/host_removed/${SAMPLE}_2.fastq.gz" > \
            "${DATA_DIR}/host_removed/${SAMPLE}_cat.fastq.gz"

        docker run --platform linux/amd64 --rm \
            -v "${DATA_DIR}:/data" \
            -v "${RESULTS_DIR}/humann:/output" \
            -v "${BASE_DIR}/docker/humann_db:/humann_dbs" \
            biobakery/humann:3.9 \
            humann \
                --input "/data/host_removed/${SAMPLE}_cat.fastq.gz" \
                --output "/output/${SAMPLE}" \
                --threads "${THREADS}" \
                --bypass-nucleotide-index
    done

    # Join and normalise HUMAnN3 tables
    docker run --platform linux/amd64 --rm \
        -v "${RESULTS_DIR}/humann:/output" \
        biobakery/humann:3.9 \
        bash -c "
        humann_join_tables -i /output -o /output/merged_pathabundance.tsv \
            --file_name pathabundance
        humann_renorm_table -i /output/merged_pathabundance.tsv \
            -o /output/merged_pathabundance_relab.tsv --units relab
        "

    # ─── STEP 7: Binning with CONCOCT ─────────────────────────────────────────
    info "Step 7: Metagenome-assembled genome binning with CONCOCT..."
    # (Optional – memory intensive, best on HPC)
    info "CONCOCT binning is memory-intensive – recommended for HPC use"
    info "Run: docker compose -f docker/docker-compose.yml run --rm concoct bash"

    info "=== SHOTGUN MGS PIPELINE COMPLETE ==="
    info "Results in: ${RESULTS_DIR}/"
    info "Taxonomy: ${RESULTS_DIR}/taxonomy/"
    info "Function: ${RESULTS_DIR}/humann/"
    info "Next: Run r_analysis/analysis.R for NMDS and statistics"
}

# =============================================================================
# HPC / SLURM EQUIVALENTS
# Replace Docker run commands with module loads:
# =============================================================================
# module load FastQC/0.12.1
# module load fastp/0.23.4
# module load hostile/1.1.0
# module load MEGAHIT/1.2.9
# module load MetaPhlAn/4.1.0
# module load Kraken2/2.1.3
# module load Bracken/2.8
# module load HUMAnN/3.9
# module load R/4.4.0 Bioconductor/3.19
#
# Submit each step as a SLURM job array:
#   sbatch --cpus-per-task=8 --mem=32G --time=12:00:00 step3_host_removal.sh
# =============================================================================

# ─── MAIN MENU ───────────────────────────────────────────────────────────────
case "${1:-}" in
    setup)    setup_mac_docker ;;
    download) download_dataset ;;
    16s)      run_16s_pipeline ;;
    mgs)      run_mgs_pipeline ;;
    all)      setup_mac_docker && download_dataset && run_16s_pipeline && run_mgs_pipeline ;;
    *)
        echo ""
        echo "  Infant Gut Microbiome Pipeline"
        echo "  Usage: $0 {setup|download|16s|mgs|all}"
        echo ""
        echo "  setup     – Configure Mac M4 Docker environment"
        echo "  download  – Download DIABIMMUNE dataset (PRJNA290729)"
        echo "  16s       – Run 16S rRNA pipeline (QIIME2 + DADA2)"
        echo "  mgs       – Run Shotgun MGS pipeline (MEGAHIT + MetaPhlAn4)"
        echo "  all       – Run everything in sequence"
        echo ""
        ;;
esac
