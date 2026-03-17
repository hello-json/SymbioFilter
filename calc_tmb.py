#!/usr/bin/env python3
import os
import sys
import argparse
import subprocess
import csv
import re
from tqdm import tqdm

def get_callable_bp(bam_path, depth_threshold):
    """
    调用 bedtools genomecov，筛选出 depth >= depth_threshold 的区域，
    并合并后统计全基因组可测碱基数。
    返回 callable_bp(int)
    """
    p1 = subprocess.Popen(
        ['bedtools', 'genomecov', '-ibam', bam_path, '-bga'],
        stdout=subprocess.PIPE, text=True
    )
    p2 = subprocess.Popen(
        ['awk', f'$4>={depth_threshold} {{print $1"\t"$2"\t"$3}}'],
        stdin=p1.stdout, stdout=subprocess.PIPE, text=True
    )
    p1.stdout.close()
    p3 = subprocess.Popen(
        ['bedtools', 'sort'], stdin=p2.stdout, stdout=subprocess.PIPE, text=True
    )
    p2.stdout.close()
    p4 = subprocess.Popen(
        ['bedtools', 'merge', '-i', 'stdin'], stdin=p3.stdout, stdout=subprocess.PIPE, text=True
    )
    p3.stdout.close()
    p5 = subprocess.Popen(
        ['awk', '{sum += $3 - $2} END {print sum}'], stdin=p4.stdout, stdout=subprocess.PIPE, text=True
    )
    p4.stdout.close()
    out, _ = p5.communicate()
    try:
        return int(out.strip())
    except ValueError:
        return 0


def get_input_vcf(raw_vcf):
    """
    检查 .vcf.gz 是否已存在：
    - 若 raw_vcf.gz 存在且索引文件 (.tbi/.csi) 完整，直接返回路径
    - 否则，用 bcftools sort 压缩并索引，删除原始 raw_vcf，返回新生成的 .vcf.gz
    若失败返回 None。
    """
    gz_vcf = raw_vcf + '.gz'
    # 检查已存在的压缩文件及索引
    if os.path.exists(gz_vcf) and (os.path.exists(gz_vcf + '.tbi') or os.path.exists(gz_vcf + '.csi')):
        return gz_vcf
    # 否则压缩并索引
    try:
        subprocess.run(['bcftools', 'sort', raw_vcf, '-Oz', '-o', gz_vcf], check=True)
        subprocess.run(['bcftools', 'index', gz_vcf], check=True)
        os.remove(raw_vcf)
        return gz_vcf
    except subprocess.CalledProcessError as e:
        tqdm.write(f"Error preparing VCF {raw_vcf}: {e}")
        return None


def run_vep_annotation(input_vcf, output_vcf, fork, species, assembly, cache_dir):
    """
    调用 VEP 注释压缩索引的 VCF，关闭统计并覆盖旧文件，
    并使用固定的参考 FASTA。
    返回 True/False。
    """
    # 如果更喜欢在运行前删除已有输出，也可打开：
    # if os.path.exists(output_vcf):
    #     os.remove(output_vcf)

    cmd = [
        'vep', '--vcf',
        '--species', species,
        '--assembly', assembly,
        '--cache', '--offline', '--everything',
        '--fork', str(fork),
        '--no_stats',             # 关闭统计
        '--force_overwrite',      # 强制覆盖已有输出
        '--fasta', '/data/home/std_12/GRCH38ICGC/GRCh38_hla_decoy_ebv.fa',
        '-i', input_vcf,
        '-o', output_vcf,
        '--dir_cache', cache_dir
    ]

    try:
        subprocess.run(cmd, check=True)
        return True
    except subprocess.CalledProcessError as e:
        tqdm.write(f"[VEP ERROR] {input_vcf} 注释失败，退出码 {e.returncode}")
        return False


def count_coding_variants(vcf_path, consequences):
    """
    统计 VEP 注释 VCF 中的指定后果类型变异数。
    """
    csq_idx = None
    count = 0
    with open(vcf_path) as f:
        for line in f:
            if line.startswith('##INFO=<ID=CSQ'):
                desc = line.split('Format:')[-1].split('"')[0]
                fields = [x.strip() for x in desc.split('|')]
                if 'Consequence' in fields:
                    csq_idx = fields.index('Consequence')
                continue
            if line.startswith('#') or csq_idx is None:
                continue
            info = line.split('\t')[7]
            m = re.search(r'CSQ=([^;]+)', info)
            if not m:
                continue
            for annot in m.group(1).split(','):
                parts = annot.split('|')
                if len(parts) <= csq_idx:
                    continue
                if any(c in consequences for c in parts[csq_idx].split('&')):
                    count += 1
                    break
    return count


def main():
    parser = argparse.ArgumentParser(description='批量计算仅编码区变异 TMB（使用全基因组 callable）')
    parser.add_argument('bam_dir', help='BAM 文件目录')
    parser.add_argument('vcf_dir', help='VCF 目录，包含 *_filtered.vcf 或 .vcf.gz')
    parser.add_argument('-o', '--output', default='tmb_results.csv', help='输出 CSV 文件')
    parser.add_argument('-d', '--depth', type=int, default=1, help='深度阈值，默认10')
    parser.add_argument('-f', '--fork', type=int, default=20, help='VEP 并行线程数')
    parser.add_argument('-s', '--species', default='homo_sapiens', help='VEP 物种')
    parser.add_argument('-a', '--assembly', default='GRCh38', help='参考组装版本')
    parser.add_argument('-c', '--cache_dir', default='/data/home/std_12/vep_cache', help='VEP 缓存目录')
    args = parser.parse_args()

    consequences = {
        'missense_variant', 'frameshift_variant', 'stop_gained',
        'stop_lost', 'splice_acceptor_variant', 'splice_donor_variant',
        'start_lost', 'protein_altering_variant'
    }

    bams = sorted(f for f in os.listdir(args.bam_dir) if f.endswith('.bam'))
    with open(args.output, 'w', newline='') as out:
        writer = csv.writer(out)
        writer.writerow(['sample', 'callable_bp', 'num_mut', 'TMB'])

        for bam_fn in tqdm(bams, desc='Processing samples'):
            sample = os.path.splitext(bam_fn)[0]
            bam_path = os.path.join(args.bam_dir, bam_fn)
            raw_vcf = os.path.join(args.vcf_dir, f"{sample}_filtered.vcf")
            # 如果 raw_vcf 不存在，尝试 raw_vcf.gz
            if not os.path.exists(raw_vcf):
                raw_vcf_gz = raw_vcf + '.gz'
                if os.path.exists(raw_vcf_gz):
                    input_vcf = raw_vcf_gz
                else:
                    tqdm.write(f"Warning: {raw_vcf}(.gz) 不存在，跳过")
                    continue
            else:
                input_vcf = raw_vcf

            # 获取可直接用于 VEP 的压缩索引 VCF
            sorted_vcf = get_input_vcf(input_vcf)
            if not sorted_vcf:
                continue
            ann_vcf = os.path.join(args.vcf_dir, f"{sample}_annotated.vcf")
            # 调用 VEP 注释
            if not run_vep_annotation(sorted_vcf, ann_vcf,
                                       args.fork, args.species,
                                       args.assembly, args.cache_dir):
                continue

            callable_bp = get_callable_bp(bam_path, args.depth)
            num_mut = count_coding_variants(ann_vcf, consequences)
            tmb = num_mut / (callable_bp / 1e6) if callable_bp else 0.0

            writer.writerow([sample, callable_bp, num_mut, f"{tmb:.2f}"])
            tqdm.write(f"{sample}: callable_bp={callable_bp}, num_mut={num_mut}, TMB={tmb:.2f}")

if __name__ == '__main__':
    main()
