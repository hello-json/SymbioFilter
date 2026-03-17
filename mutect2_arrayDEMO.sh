#!/bin/bash
#SBATCH -J mutect2_array
#SBATCH -N 1
#SBATCH --ntasks-per-node=28      # 每个节点最多同时运行 28 个任务
#SBATCH --partition=normal4
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --array=1-2               # 只跑两个任务：1->0VAF，2->0.5VAF

# ----------------------------------------
# 固定的输入/输出根目录（不用再传参）
# ----------------------------------------
CTDNA_PARENT="/data/home/std_12/Chip_ctmb/cfdna"
OUTPUT_PARENT="/data/home/std_12/Chip_ctmb/vcf_output"
mkdir -p "$OUTPUT_PARENT"

GATK_JAR="/data/home/std_12/gatk-4.5.0.0/gatk-package-4.5.0.0-local.jar"
REF_FA="/data/home/std_12/GRCH38ICGC/GRCh38_hla_decoy_ebv.fa"

echo "[$(date '+%F %T')] Starting array job $SLURM_ARRAY_JOB_ID task $SLURM_ARRAY_TASK_ID"
echo "CTDNA parent directory: $CTDNA_PARENT"
echo "VCF output root dir:   $OUTPUT_PARENT"

# ----------------------------------------
# 只处理这两个子目录
# ----------------------------------------
SUBDIR_NAMES=("0VAF" "0.5VAF")
NUM_SUBDIRS=${#SUBDIR_NAMES[@]}

if [ "$SLURM_ARRAY_TASK_ID" -lt 1 ] || [ "$SLURM_ARRAY_TASK_ID" -gt "$NUM_SUBDIRS" ]; then
  echo "Error: SLURM_ARRAY_TASK_ID ($SLURM_ARRAY_TASK_ID) out of range"
  exit 1
fi

SUBDIR_NAME="${SUBDIR_NAMES[$SLURM_ARRAY_TASK_ID-1]}"
INPUT_SUBDIR="$CTDNA_PARENT/$SUBDIR_NAME"
OUTPUT_DIR="$OUTPUT_PARENT/$SUBDIR_NAME"

echo "[$(date '+%F %T')] Task $SLURM_ARRAY_TASK_ID -> $SUBDIR_NAME"
mkdir -p "$OUTPUT_DIR"

OUT_LOG="$OUTPUT_DIR/completed_samples.out"
BAM_LIST="$OUTPUT_DIR/bam_list.txt"
> "$OUT_LOG"

# 列出 BAM
find "$INPUT_SUBDIR" -type f -name "*.bam" > "$BAM_LIST"
TOTAL=$(wc -l < "$BAM_LIST")
echo "[$(date '+%F %T')] Found $TOTAL BAM files in $INPUT_SUBDIR"

PARALLEL_JOBS=5
export GATK_JAR REF_FA OUTPUT_DIR OUT_LOG TOTAL

echo "[$(date '+%F %T')] Starting parallel Mutect2..."
echo 0 > "$OUTPUT_DIR/progress.lock"

parallel -j "$PARALLEL_JOBS" -a "$BAM_LIST" --env GATK_JAR --env REF_FA --env OUTPUT_DIR --env OUT_LOG --env TOTAL '
  bam="{}"
  base=$(basename "$bam" .bam)
  echo "  [$$] Sample $base"

  # 索引
  [[ -f "${bam}.bai" ]] || samtools index "$bam"

  # Mutect2
  uf="$OUTPUT_DIR/${base}_unfiltered.vcf"
  java -jar "$GATK_JAR" Mutect2 -R "$REF_FA" -I "$bam" -tumor "$base" -O "$uf"

  # FilterMutectCalls
  f="$OUTPUT_DIR/${base}_filtered.vcf"
  java -jar "$GATK_JAR" FilterMutectCalls -R "$REF_FA" -V "$uf" -O "$f"

  if [ $? -eq 0 ]; then
    echo "$base" >> "$OUT_LOG"
    {
      flock 200
      c=$(<"$OUTPUT_DIR/progress.lock")
      c=$((c+1))
      echo "$c" > "$OUTPUT_DIR/progress.lock"
      echo "  [$$] [$c/$TOTAL] done"
    } 200<>"$OUTPUT_DIR/progress.lock"
  else
    echo "  [$$] ERROR $base" >&2
  fi
'

echo "[$(date '+%F %T')] Finished $SUBDIR_NAME, log: $OUT_LOG"
