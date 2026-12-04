#!/usr/bin/env bash
set -euo pipefail

: "${ROOT:?Set ROOT to the CUT&Tag working directory}"
: "${FASTQ_DIR:?Set FASTQ_DIR to the paired FASTQ directory}"
: "${REFERENCE_DIR:?Set REFERENCE_DIR to the GENCODE v46 and GRCh38 reference directory}"
THREADS=${THREADS:-8}
SCRIPT_DIR="$ROOT/08_scripts"
ALIGN_DIR="$ROOT/03_alignment"
SIGNAL_DIR="$ROOT/04_signal"
MATRIX_DIR="$ROOT/05_matrix"
REF_OUT="$ROOT/02_reference"
LOG_DIR="$ROOT/09_logs"

mkdir -p "$ALIGN_DIR/fastp" "$ALIGN_DIR/bam" "$SIGNAL_DIR" "$MATRIX_DIR" "$REF_OUT/bowtie2_index" "$LOG_DIR"
exec > >(tee -a "$LOG_DIR/FIG2A_pipeline.log") 2>&1
echo "FIG2A pipeline start: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "Threads: $THREADS"
echo "Bowtie2: $(bowtie2 --version | head -n 1)"
echo "fastp: $(fastp --version)"
echo "samtools: $(samtools --version | head -n 1)"
echo "deepTools: $(bamCoverage --version)"

check_fastq() {
    local file="$1" expected_bytes="$2" expected_md5="$3"
    [[ -f "$file" ]] || { echo "Missing FASTQ: $file" >&2; exit 20; }
    local actual_bytes actual_md5
    actual_bytes=$(stat -c '%s' "$file")
    [[ "$actual_bytes" == "$expected_bytes" ]] || {
        echo "Wrong byte count for $file: $actual_bytes != $expected_bytes" >&2; exit 21;
    }
    actual_md5=$(md5sum "$file" | awk '{print $1}')
    [[ "$actual_md5" == "$expected_md5" ]] || {
        echo "MD5 mismatch for $file: $actual_md5 != $expected_md5" >&2; exit 22;
    }
    local reads
    reads=$(gzip -cd -- "$file" | awk '
        NR % 4 == 1 { if (substr($0, 1, 1) != "@") exit 2 }
        NR % 4 == 2 { sequence_length = length($0) }
        NR % 4 == 3 { if (substr($0, 1, 1) != "+") exit 3 }
        NR % 4 == 0 { if (length($0) != sequence_length) exit 4 }
        END {
            if (NR == 0 || NR % 4 != 0) exit 5
            printf "%.0f\n", NR / 4
        }')
    [[ "$reads" -gt 0 ]] || { echo "No FASTQ reads in $file" >&2; exit 23; }
    printf '%s\t%s\t%s\n' "$file" "$actual_bytes" "$reads"
}

R1_1="$FASTQ_DIR/SRR33214081_1.fastq.gz"
R2_1="$FASTQ_DIR/SRR33214081_2.fastq.gz"
R1_2="$FASTQ_DIR/SRR33214080_1.fastq.gz"
R2_2="$FASTQ_DIR/SRR33214080_2.fastq.gz"
echo -e "file\tbytes\treads" > "$LOG_DIR/FASTQ_VALIDATION.tsv"
check_fastq "$R1_1" 877321755 dbb1ec70d6b1cb61b8a27faeb110b4ae | tee -a "$LOG_DIR/FASTQ_VALIDATION.tsv"
check_fastq "$R2_1" 838046576 4fe26db1537b752e4490f97816ce8d32 | tee -a "$LOG_DIR/FASTQ_VALIDATION.tsv"
check_fastq "$R1_2" 1015093655 6335c3f38aed86c3ee044728acde5431 | tee -a "$LOG_DIR/FASTQ_VALIDATION.tsv"
check_fastq "$R2_2" 1014560974 943967a13bef472cbfe9a0538fd047f1 | tee -a "$LOG_DIR/FASTQ_VALIDATION.tsv"
[[ "$(awk 'NR==2{print $3}' "$LOG_DIR/FASTQ_VALIDATION.tsv")" == "$(awk 'NR==3{print $3}' "$LOG_DIR/FASTQ_VALIDATION.tsv")" ]] || {
    echo "Rep1 paired FASTQ read counts differ" >&2; exit 24;
}
[[ "$(awk 'NR==4{print $3}' "$LOG_DIR/FASTQ_VALIDATION.tsv")" == "$(awk 'NR==5{print $3}' "$LOG_DIR/FASTQ_VALIDATION.tsv")" ]] || {
    echo "Rep2 paired FASTQ read counts differ" >&2; exit 25;
}

GTF="$REFERENCE_DIR/gencode.v46.annotation.gtf.gz"
FASTA="$REFERENCE_DIR/GRCh38.primary_assembly.genome.fa.gz"
[[ -s "$GTF" && -s "$FASTA" ]] || { echo "Missing GENCODE v46 reference files." >&2; exit 26; }
sha256sum "$GTF" "$FASTA" > "$LOG_DIR/REFERENCE_SHA256SUMS.txt"

INDEX="$REF_OUT/bowtie2_index/GRCh38_gencode46"
if [[ ! -s "$INDEX.1.bt2" && ! -s "$INDEX.1.bt2l" ]]; then
    bowtie2-build --threads "$THREADS" "$FASTA" "$INDEX" 2>&1 | tee "$LOG_DIR/bowtie2_build.log"
fi

process_replicate() {
    local label="$1" r1="$2" r2="$3"
    local clean1="$ALIGN_DIR/fastp/$label"_R1.fastq.gz
    local clean2="$ALIGN_DIR/fastp/$label"_R2.fastq.gz
    local prefix="$ALIGN_DIR/bam/$label"

    fastp -i "$r1" -I "$r2" -o "$clean1" -O "$clean2" \
        --detect_adapter_for_pe --thread "$THREADS" \
        --html "$ALIGN_DIR/fastp/$label"_fastp.html \
        --json "$ALIGN_DIR/fastp/$label"_fastp.json \
        2> "$LOG_DIR/$label"_fastp.log

    bowtie2 --very-sensitive -X 2000 --no-mixed --no-discordant \
        --threads "$THREADS" -x "$INDEX" -1 "$clean1" -2 "$clean2" \
        2> "$LOG_DIR/$label"_bowtie2.log \
        | samtools view -b -f 2 -F 0x904 -o "$prefix"_primary_mapped.bam -

    samtools sort -n -@ "$THREADS" -o "$prefix"_name_sorted.bam "$prefix"_primary_mapped.bam
    samtools view -h "$prefix"_name_sorted.bam \
        | awk -f "$SCRIPT_DIR/filter_pairs_mapq.awk" \
        | samtools view -b -o "$prefix"_paired_MAPQ30.bam -
    samtools fixmate -m "$prefix"_paired_MAPQ30.bam "$prefix"_fixmate.bam
    samtools sort -@ "$THREADS" -o "$prefix"_coordinate_sorted.bam "$prefix"_fixmate.bam
    samtools markdup -r -s -@ "$THREADS" "$prefix"_coordinate_sorted.bam "$prefix"_deduplicated.bam \
        2> "$LOG_DIR/$label"_markdup.log
    samtools index -@ "$THREADS" "$prefix"_deduplicated.bam
    samtools flagstat -@ "$THREADS" "$prefix"_deduplicated.bam > "$LOG_DIR/$label"_flagstat.txt

    bamCoverage --bam "$prefix"_deduplicated.bam \
        --outFileName "$SIGNAL_DIR/$label"_CPM_bin25.bw \
        --binSize 25 --normalizeUsing CPM --extendReads --samFlagInclude 64 \
        --minMappingQuality 30 --numberOfProcessors "$THREADS" \
        2> "$LOG_DIR/$label"_bamCoverage.log
}

process_replicate "Rep1" "$R1_1" "$R2_1"
process_replicate "Rep2" "$R1_2" "$R2_2"

TSS_POINT_BED="$REF_OUT/one_TSS_point_for_computeMatrix.bed"
[[ -s "$TSS_POINT_BED" ]] || { echo "Missing 1-bp TSS anchor BED: $TSS_POINT_BED" >&2; exit 27; }
awk 'BEGIN{ok=1} $3-$2!=1{ok=0; exit 1} END{if(NR==0 || !ok) exit 1}' "$TSS_POINT_BED" || {
    echo "computeMatrix input must contain 1-bp TSS anchors; refusing expanded-window BED." >&2; exit 28;
}

computeMatrix reference-point --referencePoint TSS \
    -b 3000 -a 3000 --binSize 50 \
    --missingDataAsZero --numberOfProcessors "$THREADS" \
    --regionsFileName "$TSS_POINT_BED" \
    --scoreFileName "$SIGNAL_DIR/Rep1_CPM_bin25.bw" "$SIGNAL_DIR/Rep2_CPM_bin25.bw" \
    --samplesLabel Rep1 Rep2 \
    --outFileName "$MATRIX_DIR/FIG2A_TSS_pm3kb_bin50.computeMatrix.gz" \
    --outFileNameMatrix "$MATRIX_DIR/FIG2A_TSS_pm3kb_bin50.matrix.tab" \
    --outFileSortedRegions "$MATRIX_DIR/FIG2A_TSS_pm3kb_bin50.sorted_regions.bed" \
    2> "$LOG_DIR/computeMatrix.log"

echo "FIG2A mapping and matrix generation complete: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
