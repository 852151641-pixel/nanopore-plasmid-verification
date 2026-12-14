#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""capture-then-assemble —— 三代 reads 从头拼接环状质粒（专治脏文库）

为什么需要：公司三代质粒测序的文库常常只有 15–30% 的 reads 是纯质粒，最长 read 可能
比质粒周长还长（建库嵌合体 + 宿主背景 DNA）。直接把原始 fastq 丢给 flye 会塌缩/断裂
（实测：3 管全部拼不对，长度短 20–440 bp 且 circ=N）。

流程：
 1. 30-mer 纯度分类（纯质粒 / 嵌合 / 非质粒）—— 只统计，不丢 read
 2. 把每条 read 剪到"属于质粒的那一段"。参考必须写成 **C+C 双倍串联**，
    否则跨原点的 read 两端会被剪掉，于是没有 read 跨"切口"，flye 一定拼不闭环
 3. flye 独立拼接 -> 期望 circ=Y 且长度 == 公司 @SQ LN
 4. 长度 ≈ 2L 且周期自相似 >0.85 -> 头尾二聚体，折叠成单拷贝
 5. bcftools 两轮打磨
 6. 旋转到参考坐标系（第 1 位对齐），便于和 .gb / 公司注释对位
 7. 校验：变异 / 深度 / 零覆盖 / N

用法:
  python3 capture_assemble.py --fastq S.fastq --ref-circle circle.fa --expect-len 4676 \
      --outdir work/ [--threads 4] [--genome-size 5k] [--no-polish]

  --ref-circle 只用来"认出哪段属于质粒"，不参与拼接本身。可以来自
  recon_from_company_bam.py / 设计图 / 上一次组装结果。
  剪裁只决定用哪几段碱基，不改变碱基本身。

依赖: minimap2 samtools bcftools flye(可用 FLYE 环境变量指定) + biopython
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

K = 30
FLYE = os.environ.get("FLYE", "flye")


def sh(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True)


def load_fa(path):
    return str(next(SeqIO.parse(path, "fasta")).seq).upper()


def kmers(s, k=K):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def classify(reads, circle):
    """30-mer 抽样，正反链都试 -> (纯质粒, 嵌合, 非质粒)"""
    kh = kmers(circle)
    rkh = {str(Seq(x).reverse_complement()) for x in kh}

    def frac(s):
        idx = range(0, max(1, len(s) - K + 1), 10)
        f = sum(1 for i in idx if s[i:i + K] in kh) / len(idx)
        r = sum(1 for i in idx if s[i:i + K] in rkh) / len(idx)
        return max(f, r)

    pure, chim, foreign = [], [], []
    for rec in reads:
        s = str(rec.seq).upper()
        v = frac(s)
        (pure if v > 0.95 else chim if v > 0.30 else foreign).append(rec)
    return pure, chim, foreign


def capture(fastq, circle, outdir, threads, min_aln=300, min_id=0.90):
    """双倍参考剪裁：把每条 read 的质粒段剪出来写成新 fastq"""
    L = len(circle)
    dbl = os.path.join(outdir, "ref_2x.fa")
    with open(dbl, "w") as fh:
        fh.write(">ref_2x\n%s%s\n" % (circle, circle))
    reads = {r.id: str(r.seq) for r in SeqIO.parse(fastq, "fastq")}
    p = sh("minimap2 -c -x map-ont --secondary=no -t %d %s %s" % (threads, dbl, fastq))
    out, dropped = [], 0
    for line in p.stdout.strip().split("\n"):
        if not line:
            continue
        f = line.split("\t")
        # PAF: 0 qname 1 qlen 2 qstart 3 qend 4 strand ... 9 nmatch 10 alnlen
        rid, strand = f[0], f[4]
        qs, qe = int(f[2]), int(f[3])
        nmatch, aln = int(f[9]), int(f[10])   # 第10列是"匹配碱基数"，不是编辑距离
        if aln < min_aln or nmatch / aln < min_id:
            dropped += 1
            continue
        s = reads[rid][qs:qe]
        if strand == "-":
            s = str(Seq(s).reverse_complement())
        # 注意：这里不要截断比周长更长的段，否则 flye 会少拼几百 bp
        out.append(SeqRecord(Seq(s), id="%s_%d" % (rid, qs), description="",
                             letter_annotations={"phred_quality": [30] * len(s)}))
    cap = os.path.join(outdir, "captured.fastq")
    SeqIO.write(out, cap, "fastq")
    return cap, len(out), dropped


def period_identity(s, period):
    n = len(s) - period
    if n < 300:
        return 0.0
    same = sum(1 for i in range(0, n, 5) if s[i] == s[i + period])
    return same / (n / 5)


def fold_dimer(asm, expect_len):
    """长度 ≈ 2*expect 且前 L 与后 L 高度相似 -> 折叠成单拷贝"""
    if len(asm) < 1.5 * expect_len:
        return asm, False, 0.0
    ident = period_identity(asm, expect_len)
    for d in range(-8, 9):
        p = expect_len + d
        if 0 < p < len(asm):
            ident = max(ident, period_identity(asm, p))
            if period_identity(asm, p) > 0.85:
                return asm[:p], True, period_identity(asm, p)
    return asm, False, ident


def polish(fa, reads, rounds=2, threads=4):
    for r in range(rounds):
        bam = "%s.r%d.bam" % (fa, r)
        sh("minimap2 -ax map-ont -t %d %s %s 2>/dev/null | samtools sort -o %s - 2>/dev/null; "
           "samtools index %s" % (threads, fa, reads, bam, bam))
        vcf = bam + ".vcf.gz"
        sh("bcftools mpileup -Ou -f %s -d 5000 -q 8 -Q 8 %s 2>/dev/null | "
           "bcftools call -mv -Oz -o %s 2>/dev/null; bcftools index -f %s" % (fa, bam, vcf, vcf))
        nvar = sh("bcftools view -H %s | wc -l" % vcf).stdout.strip()
        cand = "%s.p%d.fa" % (fa, r)
        sh("bcftools consensus -f %s %s -o %s 2>/dev/null" % (fa, vcf, cand))
        seq = load_fa(cand)
        with open(fa, "w") as fh:
            fh.write(">c\n%s\n" % seq.replace("N", ""))
        print("    打磨第%d轮: 变异 %s 条 -> %d bp" % (r + 1, nvar, len(seq)))
    return load_fa(fa)


def rotate_to(seq, ref):
    """把 seq 旋转成 ref 的第 1 位在位置 1"""
    if seq == ref:
        return seq, 0, "+"
    i = seq.find(ref[:40])
    if i >= 0:
        return seq[i:] + seq[:i], i, "+"
    rc = str(Seq(seq).reverse_complement())
    i = rc.find(ref[:40])
    if i >= 0:
        return rc[i:] + rc[:i], i, "-"
    return seq, -1, "?"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--ref-circle", required=True, help="初始环 fa（只用于识别质粒段）")
    ap.add_argument("--expect-len", type=int, required=True, help="公司 @SQ LN 或已知周长")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--genome-size", default=None, help="默认按 expect-len 估")
    ap.add_argument("--no-polish", action="store_true")
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    circle = load_fa(a.ref_circle)
    reads = list(SeqIO.parse(a.fastq, "fastq"))
    n = len(reads)
    pure, chim, foreign = classify(reads, circle)
    print("文库: %d 条 reads  纯质粒 %d (%.0f%%) / 嵌合 %d (%.0f%%) / 非质粒 %d (%.0f%%)"
          % (n, len(pure), 100 * len(pure) / n, len(chim), 100 * len(chim) / n,
             len(foreign), 100 * len(foreign) / n))
    if len(foreign) > 0.20 * n:
        print("  注意: 非质粒占比 >20%%，这就是直接 flye 拼不闭环的原因（见 SKILL 坑 58–60）")

    cap, kept, dropped = capture(a.fastq, circle, a.outdir, a.threads)
    print("剪出质粒段 %d 条（丢 %d 条低质量比对），共 %.2f Mb ≈ %.0fx"
          % (kept, dropped, sum(len(r.seq) for r in SeqIO.parse(cap, "fastq")) / 1e6,
             sum(len(r.seq) for r in SeqIO.parse(cap, "fastq")) / a.expect_len))

    gs = a.genome_size or "%dk" % (int(a.expect_len * 0.001) + 2)
    adir = os.path.join(a.outdir, "flye")
    r = sh("%s --nano-hq %s --genome-size %s --threads %d -o %s" % (FLYE, cap, gs, a.threads, adir))
    info = os.path.join(adir, "assembly_info.txt")
    if not os.path.exists(info):
        print("flye 失败:\n" + (r.stderr or "")[-800:])
        return 1
    rows = [l.split("\t") for l in open(info).read().strip().split("\n")[1:] if l.strip()]
    rows.sort(key=lambda x: -int(x[1]))
    for row in rows:
        print("  %-12s len %6s cov %6s circ %s repeat %s" % tuple(row[:5]))
    asm = None
    for rec in SeqIO.parse(os.path.join(adir, "assembly.fasta"), "fasta"):
        if rec.id == rows[0][0]:
            asm = str(rec.seq).upper()
    circ = rows[0][3]

    asm2, folded, ident = fold_dimer(asm, a.expect_len)
    if folded:
        print("  flye 输出 %d bp = 头尾二聚体（周期自相似 %.0f%%）-> 折叠成单拷贝 %d bp"
              % (len(asm), 100 * ident, len(asm2)))
        asm = asm2

    fa = os.path.join(a.outdir, "draft.fa")
    with open(fa, "w") as fh:
        fh.write(">c\n%s\n" % asm)
    seq = asm if a.no_polish else polish(fa, a.fastq, threads=a.threads)
    print("  打磨后 %d bp（期望 %d，差 %+d）" % (len(seq), a.expect_len, len(seq) - a.expect_len))

    # 校验
    bam = fa + ".fin.bam"
    sh("minimap2 -ax map-ont -t %d %s %s 2>/dev/null | samtools sort -o %s - 2>/dev/null; "
       "samtools index %s" % (a.threads, fa, a.fastq, bam, bam))
    vcf = bam + ".vcf.gz"
    sh("bcftools mpileup -Ou -f %s -d 5000 -q 8 -Q 8 %s 2>/dev/null | bcftools call -mv -Oz -o %s 2>/dev/null; "
       "bcftools index -f %s" % (fa, bam, vcf, vcf))
    nvar = sh("bcftools view -H %s | wc -l" % vcf).stdout.strip()
    depth = {}
    for line in sh("samtools depth -a %s" % bam).stdout.strip().split("\n"):
        f = line.split("\t")
        if len(f) >= 3:
            depth[int(f[1])] = int(f[2])
    mn = min(depth.values()) if depth else 0
    mx = max(depth.values()) if depth else 0
    zero = sum(1 for v in depth.values() if v == 0)

    rot, off, strand = rotate_to(seq, circle)
    out = os.path.join(a.outdir, "%s.final.fa" % os.path.basename(a.fastq).split("_")[0])
    with open(out, "w") as fh:
        fh.write(">final\n%s\n" % rot)

    print("\n=== 校验")
    print("  circ=%s | 长度 %d (期望 %d) | 打磨后变异 %s" % (circ, len(rot), a.expect_len, nvar))
    print("  深度 min %dx / max %dx | 零覆盖 %d bp | N 碱基 %d" % (mn, mx, zero, rot.count("N")))
    print("  与初始环: 长度 %s | 方向 %s | 旋转量 %s"
          % ("一致" if len(rot) == len(circle) else "不一致", strand, off))
    print("  逐碱基差异: %s"
          % ("%d bp" % sum(1 for x, y in zip(rot, circle) if x != y) if len(rot) == len(circle) else "长度不等"))
    print("  -> %s" % out)
    print("\n判读: 长度 == 公司 @SQ LN、circ=Y、0 变异、无零覆盖/无 N、与独立路线逐碱基相同 -> 拼接可信")
    return 0


if __name__ == "__main__":
    sys.exit(main())
