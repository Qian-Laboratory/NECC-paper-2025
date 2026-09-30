
#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# 1. CONFIG
# ============================================================

WORKDIR="/bak/groups/qlab/qlab_zyd/1_Project/NECC/revision/CIN_ichorCNA"
cd "$WORKDIR"

# Reference genome: GRCh38 / hg38
REF="${WORKDIR}/REF/genome.fa"

# ichorCNA repository
# According to your current script, it is located in WORKDIR
ICHOR="${WORKDIR}"

THREADS=12

# Output directories
QC_DIR="${WORKDIR}/results/01_fastq_qc"
BAM_DIR="${WORKDIR}/results/02_bam"
COV_DIR="${WORKDIR}/results/03_coverage"
WIG_DIR="${WORKDIR}/results/04_wig"
ICHOR_DIR="${WORKDIR}/results/05_ichorCNA"

# Separate logs for the entire pipeline
LOG_DIR="${WORKDIR}/results/00_pipeline_logs"

mkdir -p \
    "$QC_DIR" \
    "$BAM_DIR" \
    "$COV_DIR" \
    "$WIG_DIR" \
    "$ICHOR_DIR" \
    "$LOG_DIR"


# ============================================================
# 2. PROCESS ONE SAMPLE
# ============================================================

run_one_sample() {

    SAMPLE="$1"

    echo "=============================================="
    echo "Starting sample: $SAMPLE"
    echo "Time: $(date)"
    echo "=============================================="

    # --------------------------------------------------------
    # 2.1 INPUT FASTQ
    # --------------------------------------------------------

    SAMPLE_DIR="${WORKDIR}/CRA028360/${SAMPLE}"

    RAW_R1="${SAMPLE_DIR}/${SAMPLE}_paired_1.fastq"
    RAW_R2="${SAMPLE_DIR}/${SAMPLE}_paired_2.fastq"

    R1="${RAW_R1}.gz"
    R2="${RAW_R2}.gz"

    # Compress only if .fastq.gz does not already exist

    if [[ ! -f "$R1" ]]; then

        if [[ ! -f "$RAW_R1" ]]; then
            echo "ERROR: Missing R1: $RAW_R1" >&2
            return 1
        fi

        gzip "$RAW_R1"

    fi

    if [[ ! -f "$R2" ]]; then

        if [[ ! -f "$RAW_R2" ]]; then
            echo "ERROR: Missing R2: $RAW_R2" >&2
            return 1
        fi

        gzip "$RAW_R2"

    fi

    echo "R1: $R1"
    echo "R2: $R2"


    # --------------------------------------------------------
    # 2.2 FASTP
    # --------------------------------------------------------

    echo "Step 1: FASTQ quality control..."

    fastp \
        -i "$R1" \
        -I "$R2" \
        -o "${QC_DIR}/${SAMPLE}.clean.R1.fastq.gz" \
        -O "${QC_DIR}/${SAMPLE}.clean.R2.fastq.gz" \
        -w "$THREADS" \
        -h "${QC_DIR}/${SAMPLE}.fastp.html" \
        -j "${QC_DIR}/${SAMPLE}.fastp.json"


    # --------------------------------------------------------
    # 2.3 FASTQC
    # --------------------------------------------------------

    fastqc \
        -t "$THREADS" \
        -o "$QC_DIR" \
        "${QC_DIR}/${SAMPLE}.clean.R1.fastq.gz" \
        "${QC_DIR}/${SAMPLE}.clean.R2.fastq.gz"


    # --------------------------------------------------------
    # 2.4 BWA-MEM ALIGNMENT
    # --------------------------------------------------------

    echo "Step 2: Aligning to GRCh38..."

    bwa mem \
        -t "$THREADS" \
        -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
        "$REF" \
        "${QC_DIR}/${SAMPLE}.clean.R1.fastq.gz" \
        "${QC_DIR}/${SAMPLE}.clean.R2.fastq.gz" \
        2> "${BAM_DIR}/${SAMPLE}.bwa.log" \
        | samtools sort \
            -n \
            -@ "$THREADS" \
            -o "${BAM_DIR}/${SAMPLE}.name_sorted.bam" \
            -


    # --------------------------------------------------------
    # 2.5 FIXMATE AND DUPLICATE REMOVAL
    # --------------------------------------------------------

    echo "Step 3: Removing PCR duplicates..."

    samtools fixmate \
        -m \
        "${BAM_DIR}/${SAMPLE}.name_sorted.bam" \
        "${BAM_DIR}/${SAMPLE}.fixmate.bam"

    samtools sort \
        -@ "$THREADS" \
        -o "${BAM_DIR}/${SAMPLE}.coordinate_sorted.bam" \
        "${BAM_DIR}/${SAMPLE}.fixmate.bam"

    samtools flagstat \
        "${BAM_DIR}/${SAMPLE}.coordinate_sorted.bam" \
        > "${COV_DIR}/${SAMPLE}.before_dedup.flagstat.txt"

    samtools markdup \
        -s \
        -r \
        "${BAM_DIR}/${SAMPLE}.coordinate_sorted.bam" \
        "${BAM_DIR}/${SAMPLE}.dedup.bam" \
        2> "${COV_DIR}/${SAMPLE}.markdup.log"


    # --------------------------------------------------------
    # 2.6 FILTER HUMAN ALIGNMENTS
    # --------------------------------------------------------

    echo "Step 4: Filtering human alignments..."

    BAM="${BAM_DIR}/${SAMPLE}.human.filtered.bam"

    samtools view \
        -b \
        -q 20 \
        -F 0xF04 \
        -o "$BAM" \
        "${BAM_DIR}/${SAMPLE}.dedup.bam"

    samtools index "$BAM"


    # --------------------------------------------------------
    # 2.7 HUMAN ALIGNMENT QC
    # --------------------------------------------------------

    echo "Step 5: Calculating human alignment statistics..."

    samtools flagstat \
        "$BAM" \
        > "${COV_DIR}/${SAMPLE}.human.flagstat.txt"

    samtools idxstats \
        "$BAM" \
        > "${COV_DIR}/${SAMPLE}.idxstats.txt"

    samtools stats \
        "$BAM" \
        > "${COV_DIR}/${SAMPLE}.samtools.stats.txt"

    samtools coverage \
        "$BAM" \
        > "${COV_DIR}/${SAMPLE}.chromosome_coverage.txt"


    # --------------------------------------------------------
    # 2.8 AUTOSOMAL MEAN DEPTH
    # --------------------------------------------------------

    awk '
    BEGIN {
        sum_depth = 0;
        sum_length = 0;
    }

    $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {

        chr_length = $3 - $2 + 1;

        sum_depth += chr_length * $7;

        sum_length += chr_length;
    }

    END {

        if (sum_length > 0) {

            printf "Autosomal mean depth: %.6f X\n",
                sum_depth / sum_length;

        } else {

            print "ERROR: No autosomal coverage found.";

            exit 1;
        }
    }
    ' "${COV_DIR}/${SAMPLE}.chromosome_coverage.txt" \
        > "${COV_DIR}/${SAMPLE}.mean_depth.txt"

    cat "${COV_DIR}/${SAMPLE}.mean_depth.txt"


    # --------------------------------------------------------
    # 2.9 GENERATE READ-DEPTH WIG
    # --------------------------------------------------------

    echo "Step 6: Generating 1 Mb WIG..."

    AUTOSOMES="chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22"

    readCounter \
        --window 1000000 \
        --quality 20 \
        --chromosome "$AUTOSOMES" \
        "$BAM" \
        > "${WIG_DIR}/${SAMPLE}.bin1000000.wig"


    # --------------------------------------------------------
    # 2.10 RUN ICHORCNA
    # --------------------------------------------------------

    echo "Step 7: Running ichorCNA..."

    # Important: create the output directory before Rscript
    mkdir -p "${ICHOR_DIR}/${SAMPLE}"


  Rscript "${ICHOR}/scripts/runIchorCNA.R" \
    --libdir "$ICHOR" \
    --id "$SAMPLE" \
    --WIG "${WIG_DIR}/${SAMPLE}.bin1000000.wig" \
    --ploidy "c(2)" \
    --normal "c(0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.95,0.99)" \
    --maxCN 5 \
    --gcWig "${ICHOR}/inst/extdata/gc_hg38_1000kb.wig" \
    --mapWig "${ICHOR}/inst/extdata/map_hg38_1000kb.wig" \
    --centromere "${ICHOR}/inst/extdata/GRCh38.GCA_000001405.2_centromere_acen.txt" \
    --genomeBuild hg38 \
    --genomeStyle UCSC \
    --includeHOMD FALSE \
    --chrs "c(1:22)" \
    --chrTrain "c(1:22)" \
    --chrNormalize "c(1:22)" \
    --estimateNormal TRUE \
    --estimatePloidy FALSE \
    --estimateScPrevalence FALSE \
    --scStates "c()" \
    --minTumFracToCorrect 0.1 \
    --txnE 0.9999 \
    --txnStrength 10000 \
    --plotFileType png \
    --outDir "${ICHOR_DIR}/${SAMPLE}" \
    > "${ICHOR_DIR}/${SAMPLE}.log" 2>&1

    echo "=============================================="
    echo "Analysis completed: $SAMPLE"
    echo "Time: $(date)"
    echo "=============================================="
}


# ============================================================
# 3. CHILD MODE: PROCESS ONE SAMPLE
# ============================================================

# Each sample runs in a separate Bash process.
# Therefore one failed sample does not terminate the batch.

if [[ "${1:-}" == "--sample" ]]; then

    SAMPLE="${2:?Missing sample ID}"

    run_one_sample "$SAMPLE"

    exit 0

fi


# ============================================================
# 4. GENERATE ALL SAMPLE IDS
# ============================================================

SAMPLES=()


# CIN: 001-037
for i in {1..37}; do

    printf -v SAMPLE "CIN_Patient%03d" "$i"

    SAMPLES+=("$SAMPLE")

done


# ============================================================
# 5. BATCH RUN
# ============================================================

echo "Total samples: ${#SAMPLES[@]}"

SUCCESS=0
SKIPPED=0
FAILED=()

for SAMPLE in "${SAMPLES[@]}"; do

    echo "=============================================="
    echo "Processing: $SAMPLE"
    echo "=============================================="

    DONE_FILE="${LOG_DIR}/${SAMPLE}.pipeline.done"

    # Skip samples that completed successfully previously
    if [[ -f "$DONE_FILE" ]]; then

        echo "Already completed. Skipping: $SAMPLE"

        SKIPPED=$((SKIPPED + 1))

        continue

    fi

    # Run sample in a separate Bash process
    if bash "$0" --sample "$SAMPLE" \
        > "${LOG_DIR}/${SAMPLE}.pipeline.log" 2>&1; then

        touch "$DONE_FILE"

        SUCCESS=$((SUCCESS + 1))

        echo "SUCCESS: $SAMPLE"

    else

        FAILED+=("$SAMPLE")

        echo "FAILED: $SAMPLE"

        echo "Check log:"
        echo "${LOG_DIR}/${SAMPLE}.pipeline.log"

    fi

done


# ============================================================
# 6. FINAL SUMMARY
# ============================================================

echo
echo "=============================================="
echo "BATCH ANALYSIS FINISHED"
echo "=============================================="

echo "Total:   ${#SAMPLES[@]}"
echo "Success: $SUCCESS"
echo "Skipped: $SKIPPED"
echo "Failed:  ${#FAILED[@]}"

if [[ "${#FAILED[@]}" -gt 0 ]]; then

    echo
    echo "Failed samples:"

    printf '%s\n' "${FAILED[@]}"

fi

echo "=============================================="
