#!/bin/bash
#SBATCH -J mutect2_array
#SBATCH -N 1
#SBATCH --ntasks-per-node=28      # 每个节点最多同时运行 28 个任务
#SBATCH --partition=normal4
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --array=1-6               # 根据子目录数量调整

# ----------------------------------------
# 参数检查
# ----------------------------------------
if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <ctdna_parent_dir> <output_parent_dir>"
  exit 1
fi

CTDNA_PARENT="$1"     # e.g. /data/home/std_12/Chip_ctmb/ctdna
OUTPUT_PARENT="$2"    # e.g. /data/home/std_12/Chip_ctmb/vcf_output
mkdir -p "$OUTPUT_PARENT"
GATK_JAR="/data/home/std_12/gatk-4.5.0.0/gatk-package-4.5.0.0-local.jar"
REF_FA="/data/home/std_12/GRCH38ICGC/GRCh38_hla_decoy_ebv.fa"

echo "[$(date '+%F %T')] Starting array job $SLURM_ARRAY_JOB_ID task $SLURM_ARRAY_TASK_ID"
echo "CTDNA parent directory: $CTDNA_PARENT"
echo "VCF  output root dir:   $OUTPUT_PARENT"

# ----------------------------------------
# 收集一级子目录
# ----------------------------------------
mapfile -t SUBDIRS < <(find "$CTDNA_PARENT" -mindepth 1 -maxdepth 1 -type d | sort)
NUM_SUBDIRS=${#SUBDIRS[@]}
echo "Found $NUM_SUBDIRS subdirectories under $CTDNA_PARENT"

if [ "$SLURM_ARRAY_TASK_ID" -lt 1 ] || [ "$SLURM_ARRAY_TASK_ID" -gt "$NUM_SUBDIRS" ]; then
  echo "Error: SLURM_ARRAY_TASK_ID ($SLURM_ARRAY_TASK_ID) out of range (1..$NUM_SUBDIRS)"
  exit 1
fi

INPUT_SUBDIR="${SUBDIRS[$SLURM_ARRAY_TASK_ID-1]}"
SUBDIR_NAME="$(basename "$INPUT_SUBDIR")"
OUTPUT_DIR="$OUTPUT_PARENT/$SUBDIR_NAME"

echo "[$(date '+%F %T')] Task $SLURM_ARRAY_TASK_ID will process folder: $INPUT_SUBDIR"
echo "Creating output directory: $OUTPUT_DIR"
mkdir -p "$OUTPUT_DIR"

OUT_LOG="$OUTPUT_DIR/completed_samples.out"
BAM_LIST="$OUTPUT_DIR/bam_list.txt"
> "$OUT_LOG"

# ----------------------------------------
# 列出 BAM 文件
# ----------------------------------------
find "$INPUT_SUBDIR" -type f -name "*.bam" > "$BAM_LIST"
TOTAL=$(wc -l < "$BAM_LIST")
echo "[$(date '+%F %T')] Found $TOTAL BAM files in $INPUT_SUBDIR"

# 固定并行任务数为 5
PARALLEL_JOBS=5

export GATK_JAR REF_FA OUTPUT_DIR OUT_LOG TOTAL

# 初始化进度锁
echo 0 > "$OUTPUT_DIR/progress.lock"

# ----------------------------------------
# 并行执行 Mutect2
# ----------------------------------------
echo "[$(date '+%F %T')] Starting parallel Mutect2 on $TOTAL samples (jobs=$PARALLEL_JOBS)..."
parallel -j "$PARALLEL_JOBS" -a "$BAM_LIST" --env GATK_JAR --env REF_FA --env OUTPUT_DIR --env OUT_LOG --env TOTAL '
  bam="{}"
  base=$(basename "$bam" .bam)
  echo "  [$$] Starting sample $base"

  # 索引 BAM（有则跳过）
  if [ -f "${bam}.bai" ]; then
    echo "  [$$] Index for $bam exists, skipping"
  else
    echo "  [$$] Index for $bam not found, creating..."
    samtools index "$bam"
  fi

  # 1) Mutect2
  unfiltered="$OUTPUT_DIR/${base}_unfiltered.vcf"
  java -jar "$GATK_JAR" Mutect2 \
       -R "$REF_FA" \
       -I "$bam" \
       -tumor "$base" \
       -O "$unfiltered"

  # 2) FilterMutectCalls
  filtered="$OUTPUT_DIR/${base}_filtered.vcf"
  java -jar "$GATK_JAR" FilterMutectCalls \
       -R "$REF_FA" \
       -V "$unfiltered" \
       -O "$filtered"

  if [ $? -eq 0 ]; then
    echo "$base" >> "$OUT_LOG"
    {
      flock 200
      c=$(<"$OUTPUT_DIR/progress.lock")
      c=$((c+1))
      echo "$c" > "$OUTPUT_DIR/progress.lock"
      echo "  [$$] [$c/$TOTAL] $base done"
    } 200<>"$OUTPUT_DIR/progress.lock"
  else
    echo "  [$$] ERROR on sample $base" >&2
  fi
'

echo "[$(date '+%F %T')] Finished processing folder $SUBDIR_NAME"
echo "Completed samples log: $OUT_LOG"
