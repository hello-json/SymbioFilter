#!/usr/bin/env python3
"""
convert_csv_to_vcf.py

将高频变异 CSV 转换为 VCF 格式，以便后续使用 VEP 注释。
如果未提供输入/输出路径，则使用默认目录:
  输入: /data/home/std_12/Chip_ctmb/merged_vcf_files/merged_DO27_variants_AFge0.5.csv
  输出: /data/home/std_12/Chip_ctmb/merged_vcf_files/merged_DO27_variants_AFge0.5.vcf.gz
用法：
    python convert_csv_to_vcf.py  # 使用默认路径
    python convert_csv_to_vcf.py -i in.csv -o out.vcf.gz  # 自定义路径
"""
import csv
import argparse
import os
import pysam
from tqdm import tqdm

# 默认路径
DEFAULT_BASE = '/data/home/std_12/Chip_ctmb/merged_vcf_files'
DEFAULT_INPUT_CSV = os.path.join(DEFAULT_BASE, 'merged_DO27_variants_AFge0.5.csv')
DEFAULT_OUTPUT_VCF = os.path.join(DEFAULT_BASE, 'merged_DO27_variants_AFge0.5.vcf.gz')

# 参数解析
def parse_args():
    p = argparse.ArgumentParser(description="Convert AF-filtered CSV to VCF for VEP")
    p.add_argument('-i', '--input', default=DEFAULT_INPUT_CSV,
                   help=f'输入 CSV 文件，带表头 (default: {DEFAULT_INPUT_CSV})')
    p.add_argument('-o', '--output', default=DEFAULT_OUTPUT_VCF,
                   help=f'输出 VCF GZ 文件路径 (default: {DEFAULT_OUTPUT_VCF})')
    return p.parse_args()


def main():
    args = parse_args()

    # 检查输入文件
    if not os.path.isfile(args.input):
        raise SystemExit(f"输入文件不存在: {args.input}")

    # 预扫描 CSV 收集所有染色体（保留 'chr' 前缀）
    contigs = set()
    with open(args.input, newline='') as fin:
        reader = csv.DictReader(fin)
        for row in reader:
            contigs.add(row['Chromosome'])

    # 构建 VCF header
    header = pysam.VariantHeader()
    header.add_meta('fileformat', 'VCFv4.2')
    # 添加 contig 信息，保留 chr 前缀
    for c in sorted(contigs):
        header.contigs.add(c)
    # INFO 字段定义
    header.add_meta('INFO', items=[('ID','AF'),('Number','1'),('Type','Float'),
                                    ('Description','Allele frequency')])
    header.add_meta('INFO', items=[('ID','TC'),('Number','1'),('Type','Integer'),
                                    ('Description','Alt allele count')])
    header.add_meta('INFO', items=[('ID','RC'),('Number','1'),('Type','Integer'),
                                    ('Description','Ref allele count')])

    # 统计行数用于进度条
    with open(args.input, 'r', newline='') as fin:
        total_lines = sum(1 for _ in fin) - 1
    if total_lines < 0:
        total_lines = 0

    # 打开输出 VCF（bgzip 压缩）
    vcf_out = pysam.VariantFile(args.output, 'wz', header=header)

    total_written = 0
    # 读取 CSV 并写入 VCF，带进度条
    with open(args.input, newline='') as fin:
        reader = csv.DictReader(fin)
        for row in tqdm(reader, desc='Converting CSV to VCF', total=total_lines, unit='rows'):
            chrom = row['Chromosome']  # 保持 chr 前缀

            rec = vcf_out.new_record()
            rec.chrom = chrom
            rec.pos = int(row['Start_Position'])
            rec.id = '.'
            rec.ref = row['Reference_Allele']
            rec.alts = (row['Alternate_Allele'],)

            # INFO 字段赋值
            af_val = row.get('AF')
            if af_val:
                rec.info['AF'] = float(af_val)
            tc_val = row.get('t_alt_count')
            if tc_val:
                try:
                    rec.info['TC'] = int(tc_val)
                except ValueError:
                    pass
            rc_val = row.get('t_ref_count')
            if rc_val:
                try:
                    rec.info['RC'] = int(rc_val)
                except ValueError:
                    pass

            vcf_out.write(rec)
            total_written += 1

    vcf_out.close()
    print(f"已生成 VCF (bgzip): {args.output} [{total_written} 条记录]")

        # 写入完成后先关闭原始 VCF
    vcf_out.close()
    print(f"已生成原始 VCF (bgzip): {args.output} [{total_written} 条记录]")

    # 使用 bcftools 排序并生成索引，解决 contig 不连续问题
    sorted_vcf = args.output.replace('.vcf.gz', '.sorted.vcf.gz')
    print(f"正在排序 VCF -> {sorted_vcf} ...")
    import subprocess
    subprocess.run([
        'bcftools', 'sort',
        args.output,
        '-Oz', '-o', sorted_vcf
    ], check=True)
    print("排序完成。")

    print("正在为排序后的 VCF 建立索引...")
    subprocess.run([
        'bcftools', 'index',
        '-t', sorted_vcf
    ], check=True)
    print(f"已生成排序并索引的 VCF: {sorted_vcf} and {sorted_vcf}.tbi")

if __name__ == '__main__':
    main()
