#!/usr/bin/env python3
"""元件级"存在性"核对 —— 28-mer 探针法，替代错误的 `samtools depth` 判断。

为什么需要它（坑 129）：
    `samtools depth` 在嵌合/旁系比对处会给出稳定的假覆盖。实测 TSM<batch-id> 的
    PGK1 终止子(271 bp) 显示 22-23x 深度，但 mpileup 逐位全是错配+indel、28-mer 探针命中 0 条
    reads —— 该段根本不在分子里。凡"深度有值但比对质量崩"的区间，depth 一律不可作为存在性证据。

用法：
    from elem_probe_cov import probe_cov, load_reads_from_zip, read_fastq_zip
    reads = load_reads_from_zip(zip_path, 'E02')          # 原始 reads
    pool  = reads + [revcomp(r) for r in reads]           # 正反链都要
    probe_cov(design_seq, a0, b0, pool)                    # a0,b0 = 0-based 半开

口径：
    - 长元件 (>=60 bp): 每 step(默认40) bp 抽一个 28-mer；某探针在池中命中 >=thr(默认3) 条算"存在"
      返回 hit_probes / total_probes * 100
    - 短元件 (20-59 bp): 整段当探针，成立返回 100.0，否则 0.0
    - <20 bp: 返回 None —— 不要给结论（3 bp 的 ATG、5 bp 的 MCS 单独测没有意义）

CLI：
    python3 elem_probe_cov.py --design X.dna --zip batch.zip --sample-tag E02 [--name clone-A]
    输出 TSV(元件 / 类型 / 坐标 / 链 / 长度 / 存在率%)，可直接贴进 元件核对.tsv
"""
import argparse
import sys
import zipfile

from Bio import SeqIO
from Bio.Seq import Seq

K = 28
STEP = 40
THR = 3


def revcomp(s):
    return str(Seq(s).reverse_complement())


def probe_cov(seq, a, b, pool, k=K, step=STEP, thr=THR):
    """a,b = 0-based 半开。返回存在率百分比，或 None(元件过短不给结论)。"""
    n = b - a
    if n < 20:
        return None
    if n < 60:
        pr = seq[a:b]
        return 100.0 if sum(1 for x in pool if pr in x) >= thr else 0.0
    positions = list(range(a, max(a, b - k), step)) or [a]
    hit = sum(1 for p in positions if sum(1 for x in pool if seq[p:p + k] in x) >= thr)
    return hit / len(positions) * 100


def read_fastq_zip(zip_path, tag):
    """按文件名后缀 tag 取 zip 内某个 fastq（tag 如 'E02'），返回 reads 列表(大写)。"""
    z = zipfile.ZipFile(zip_path)
    cands = [n for n in z.namelist() if n.endswith(tag + '.fastq')]
    if not cands:
        raise SystemExit(f'zip 内找不到以 {tag}.fastq 结尾的文件')
    name = cands[0]
    out = []
    with z.open(name) as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            out.append(fh.readline().strip().upper().decode())
            fh.readline()
            fh.readline()
    return out


def load_reads_from_zip(zip_path, tag):
    """reads + 全量反向互补，用于 probe_cov 的 pool（两条链都要查，否则漏反向 reads）。"""
    r = read_fastq_zip(zip_path, tag)
    return r + [revcomp(x) for x in r]


def load_seq(path):
    """支持 SnapGene .dna / GenBank .gb / FASTA。.dna 扩展名不等于 SnapGene 格式（坑 117）。"""
    head = open(path, 'rb').read(16)
    if head[:1] == b'\x09' and b'SnapGene' in head:
        r = SeqIO.read(path, 'snapgene')
    elif path.endswith(('.gb', '.gbk')):
        r = SeqIO.read(path, 'genbank')
    else:
        r = SeqIO.read(path, 'fasta')
    s = str(r.seq).upper()          # 注意: 必须是 .seq，str(record) 是摘要串(坑 118)
    assert len(s) > 200, (path, len(s))
    return r, s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--design', required=True)
    ap.add_argument('--zip', required=True, help='批次压缩包')
    ap.add_argument('--sample-tag', required=True, help='fastq 文件名后缀, 如 E02')
    ap.add_argument('--name', default='sample')
    ap.add_argument('--min-len', type=int, default=20, help='短于此长度不给结论')
    a = ap.parse_args()

    rec, des = load_seq(a.design)
    pool = load_reads_from_zip(a.zip, a.sample_tag)
    print(f'# {a.name}: {len(pool) // 2} reads (x2 链)', file=sys.stderr)

    rows = [['元件', '类型', '坐标(1-based)', '链', '长度bp', f'{a.name}存在率%']]
    for f in rec.features:
        q = f.qualifiers
        nm = q.get('label') or q.get('gene') or q.get('note') or [f.type]
        nm = nm[0] if isinstance(nm, list) else nm
        parts = [(p.start, p.end) for p in f.location.parts]
        st = f.location.strand
        total = sum(b - x for x, b in parts)
        vals = [probe_cov(des, x, b, pool) for x, b in parts]
        vals = [v for v in vals if v is not None]
        short = total < a.min_len
        cell = '过短,需看上下位' if (not vals or short) else f'{sum(vals) / len(vals):.0f}'
        rows.append([nm, f.type, ','.join(f'{x + 1}-{b}' for x, b in parts),
                     '+' if st == 1 else '-' if st == -1 else '.', str(total), cell])

    w = [max(len(r[i]) for r in rows) for i in range(len(rows[0]))]
    for r in rows:
        print('\t'.join(c.ljust(w[i]) for i, c in enumerate(r)))


if __name__ == '__main__':
    main()
