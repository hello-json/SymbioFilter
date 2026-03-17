#!/usr/bin/env bash
#SBATCH -J bamsurgeon
#SBATCH -N 1
#SBATCH --ntasks-per-node=28
#SBATCH --partition=normal4
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --array=0-31

set -euo pipefail

# --------- 配置区 ----------
REF=/data/home/std_12/GRCH38ICGC/GRCh38_hla_decoy_ebv.fa
NORMAL_BAM=/data/home/std_12/Chip_ctmb/normal_cp_hd_gene.bam
PICARD_JAR=/data/home/std_12/gatk-4.5.0.0/gatk-package-4.5.0.0-local.jar

TXT_DIR=${1:-/data/home/std_12/Chip_ctmb/cfdna/txt_output/0.5vaf}
OUT_DIR=${2:-/data/home/std_12/Chip_ctmb/cfdna/CP-HD}

PROCS=7
ALIGN_THREADS=4

# --------- 准备输出目录 ---------
OUTPUT_FOLDER_NAME=$(basename "$TXT_DIR")
OUTPUT_BAM_DIR="$OUT_DIR/output_bams/$OUTPUT_FOLDER_NAME"
mkdir -p "$OUTPUT_BAM_DIR" "$OUT_DIR"

# --------- 生成并随机抽取样本列表 ---------
samples_list="$OUT_DIR/samples.list"
SAMPLES_TO_SELECT=100

# 提取所有 *_snv.txt 的样本名前缀，排除隐藏文件
mapfile -t all_samples < <(
  for f in "$TXT_DIR"/*_snv.txt; do
    [[ -f "$f" ]] || continue
    name=${f##*/}                 # e.g. sample_10_1.0_snv.txt
    sample=${name%_snv.txt}       # e.g. sample_10_1.0
    [[ $sample == .* ]] && continue
    echo "$sample"
  done
)

# 排序、打乱并取前 N 写入 samples.list
printf '%s\n' "${all_samples[@]}" \
  | sort -V \
  | shuf \
  | head -n "$SAMPLES_TO_SELECT" \
  > "$samples_list"

echo "随机选取了 $(wc -l < "$samples_list") 个样本（最多 $SAMPLES_TO_SELECT）用于处理。"

# --------- 拆分样本列表到 32 组 ---------
split_prefix="$OUT_DIR/samples_group_"
split -d -l $(( (SAMPLES_TO_SELECT + 31) / 32 )) "$samples_list" "$split_prefix"

# --------- Array 任务主体 ---------
GROUP_ID=$(printf "%02d" "$SLURM_ARRAY_TASK_ID")  # 00~31
group_file="${split_prefix}${GROUP_ID}"

if [[ ! -s "$group_file" ]]; then
  echo "[$GROUP_ID] 本组没有样本，退出。"
  exit 0
fi

while read -r SAMPLE; do
  SNV_TXT="$TXT_DIR/${SAMPLE}_snv.txt"
  INDEL_TXT="$TXT_DIR/${SAMPLE}_indel.txt"

  # 文件存在性检查
  if [[ ! -f "$SNV_TXT" ]]; then
    echo "⚠️  未找到 SNV 文件: $SNV_TXT，跳过 $SAMPLE"
    continue
  fi
  if [[ ! -f "$INDEL_TXT" ]]; then
    echo "⚠️  未找到 Indel 文件: $INDEL_TXT，跳过 $SAMPLE"
    continue
  fi

  # 中间输出路径
  SNV_BAM="$OUTPUT_BAM_DIR/${SAMPLE}_snv.bam"
  SNV_SORTED="$OUTPUT_BAM_DIR/${SAMPLE}_snv.sorted.bam"
  FINAL_BAM="$OUTPUT_BAM_DIR/${SAMPLE}_snv_indel.bam"
  FINAL_SORTED="$OUTPUT_BAM_DIR/${SAMPLE}_snv_indel.sorted.bam"

  echo "[$SAMPLE] 添加 SNVs..."
  addsnv.py \
    -v "$SNV_TXT" \
    -f "$NORMAL_BAM" \
    -r "$REF" \
    -o "$SNV_BAM" \
    -p "$PROCS" \
    --aligner mem \
    --alignerthreads "$ALIGN_THREADS" \
    --picardjar "$PICARD_JAR"

  samtools sort -@24 -o "$SNV_SORTED" "$SNV_BAM"
  samtools index "$SNV_SORTED"
  rm -f "$SNV_BAM"

  echo "[$SAMPLE] 添加 Indels..."
  addindel.py \
    -v "$INDEL_TXT" \
    -f "$SNV_SORTED" \
    -r "$REF" \
    -o "$FINAL_BAM" \
    -p "$PROCS" \
    --aligner mem \
    --alignerthreads "$ALIGN_THREADS" \
    --picardjar "$PICARD_JAR"

  samtools sort -@24 -o "$FINAL_SORTED" "$FINAL_BAM"
  samtools index "$FINAL_SORTED"
  rm -f "$FINAL_BAM"

  # 重命名最终 BAM
  mv "$FINAL_SORTED"     "$OUTPUT_BAM_DIR/${SAMPLE}.bam"
  mv "${FINAL_SORTED}.bai" "$OUTPUT_BAM_DIR/${SAMPLE}.bam.bai"

  echo "[$SAMPLE] 完成 -> $OUTPUT_BAM_DIR/${SAMPLE}.bam"
done < "$group_file"

