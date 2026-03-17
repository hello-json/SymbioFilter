#!/usr/bin/env bash
#SBATCH -J calc_tmb_array
#SBATCH -N 1
#SBATCH --cpus-per-task=28
#SBATCH --ntasks=1
#SBATCH --partition=normal4
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --array=1-2                # 5 个子任务，对应 1,8,15,25,35VAF

# ----------------------------------------
# 参数（如果你想改目录，只需改下面三行）
# ----------------------------------------
CF_DIR=/data/home/std_12/Chip_ctmb/cfdna
VCF_DIR=/data/home/std_12/Chip_ctmb/cfdna/vcf_output
OUT_DIR=/data/home/std_12/Chip_ctmb/tmb

mkdir -p "$OUT_DIR"

# ----------------------------------------
# 子任务映射
# ----------------------------------------
# 索引 1->"1VAF", 2->"8VAF", 3->"15VAF", 4->"25VAF", 5->"35VAF"
VAFS=(0 0.5)
IDX=$((SLURM_ARRAY_TASK_ID - 1))
VAF=${VAFS[$IDX]}VAF

# 组装路径
INPUT_DIR="$CF_DIR/$VAF"
VCF_SUBDIR="$VCF_DIR/$VAF"
OUT_FILE="$OUT_DIR/tmb_results${VAF%.VAF}.csv"

echo "[$(date '+%F %T')] Task $SLURM_ARRAY_TASK_ID: processing $VAF"
echo "  input:  $INPUT_DIR"
echo "  vcf:    $VCF_SUBDIR"
echo "  output: $OUT_FILE"

# ----------------------------------------
# 运行 calc_tmb.py
# ----------------------------------------
python calc_tmb.py \
    "$INPUT_DIR" \
    "$VCF_SUBDIR" \
    -o "$OUT_FILE" \
    -d 1

exit_code=$?
if [ $exit_code -ne 0 ]; then
  echo "[ERROR] calc_tmb.py on $VAF failed with exit code $exit_code" >&2
  exit $exit_code
else
  echo "[OK]    calc_tmb.py on $VAF finished"
fi
