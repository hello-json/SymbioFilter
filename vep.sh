#!/bin/bash
#SBATCH -N 1                        # Request 1 node
#SBATCH -n 1                        # 1 task
#SBATCH --cpus-per-task=40         # 40 cores for the task
#SBATCH --partition=9242           # Job partition
#SBATCH --output=%j.out            # STDOUT → JOBID.out
#SBATCH --error=%j.err            # STDERR → JOBID.err

# Activate conda environment
source /data/home/std_12/anaconda3/bin/activate mutect2env

# Paths
PYTHON_SCRIPT=/data/home/std_12/Chip_ctmb/vep_annotate.py
VEP=/data/home/std_12/anaconda3/envs/mutect2env/bin/vep
INPUT=/data/home/std_12/Chip_ctmb/merged_vcf_files/merged_DO27_variants_AFge0.5.sorted.vcf.gz
CACHE_DIR=/data/home/std_12/vep_cache
FASTA=/data/home/std_12/GRCH38ICGC/GRCh38_hla_decoy_ebv.fa
OUT=/data/home/std_12/Chip_ctmb/merged_vcf_files/merged_DO27_variants_AFge0.5.vep_short.tsv

# Run the Python pipeline
python $PYTHON_SCRIPT \
  --vep $VEP \
  --input $INPUT \
  --cache $CACHE_DIR \
  --fasta $FASTA \
  --assembly GRCh38 \
  --forks 40 \
  --output $OUT