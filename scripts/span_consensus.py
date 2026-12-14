#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""span_consensus —— 只用「跨过整个窗口」的 reads 重建一段共识（对抗游离短片段污染）

为什么需要它（2026-12 TSM<batch-id> 实证）：
  公司 BAM 的参考序列是按逐位多数碱基投出来的。若管子里除质粒外还游离着一段同源短片段
  （本案：551 bp 的 p15A 复制子区变体，以 ~540 bp 的 reads 形式存在、深度是质粒的 4 倍），
  投票时短片段那一层更厚 → 参考序列在这一段被写成短片段的版本，且长度完全正确、看不出异常。
  表现：`bcftools call -mv` 在一个连续窗口里给出成片 AF≈0.50 的位点 + `samtools depth` 分箱
  出现 ~4x 平台。修法：只留 min(depth_pos) <= lo 且 max(depth_pos) >= hi 的 reads 再投票。

用法：
  python3 span_consensus.py --bam x.bam --ref ref.fa --lo 700 --hi 1450
  python3 span_consensus.py --bam a.bam --bam b.bam --ref ref.fa --lo 700 --hi 1450 --out span.fa

输出：stdout 报表（用了多少条跨窗口 reads / 深度 min-med-max / 双峰位点数 / 与参考的差异数）
      可选 --out 写 FASTA（可直接喂 gb_from_assembly.py 或再比对）

依赖：只要 `samtools`（手工解析 CIGAR，不依赖 pysam）。
"""
import argparse
import collections
import re
import subprocess
import sys

CIG = re.compile(r'(\d+)([MIDNSHP=X])')


def read_positions(seq, cig, pos):
    """-> {1-based ref pos: base}（只取 M/=/X 消耗的参考位点）"""
    r = 0
    d = {}
    for nn, op in CIG.findall(cig):
        k = int(nn)
        if op in "M=X":
            for j in range(k):
                if r + j < len(seq):
                    d[pos + j] = seq[r + j]
            pos += k
            r += k
        elif op in "IS":
            r += k
        elif op in "DN":
            pos += k
    return d


def spanning_reads(bam, lo, hi):
    """只产出覆盖区间同时跨过 lo..hi 两端（严格）的 reads"""
    p = subprocess.Popen(["samtools", "view", "-F", "0x904", bam],
                         stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t")
        if len(f) < 11:
            continue
        d = read_positions(f[9].upper(), f[5], int(f[3]))
        if not d:
            continue
        if min(d) > lo or max(d) < hi:      # 短片段/只碰到一端的 read 直接丢
            continue
        yield d


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", action="append", required=True)
    ap.add_argument("--ref", required=True, help="recon / 参考 FASTA（决定长度与坐标）")
    ap.add_argument("--lo", type=int, required=True, help="窗口起点（1-based）")
    ap.add_argument("--hi", type=int, required=True, help="窗口终点（1-based）")
    ap.add_argument("--min-depth", type=int, default=3)
    ap.add_argument("--minority", type=float, default=0.25,
                    help="次等位基因占比超过它就报双峰（默认 25%%）")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)

    # 读参考（不要用 str(SeqRecord)，那是摘要串 —— 见 SKILL 坑 118）
    ref = ""
    with open(a.ref) as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            ref += line.strip().upper()
    L = len(ref)

    acc = [collections.Counter() for _ in range(L)]
    n = 0
    total = 0
    for bam in a.bam:
        for d in spanning_reads(bam, a.lo, a.hi):
            n += 1
            for p, b in d.items():
                if 1 <= p <= L and b in "ACGT":
                    acc[p - 1][b] += 1
    depth_all = [sum(c.values()) for c in acc]
    ds = sorted(depth_all)
    print("spanning reads used: %d (window %d-%d, ref %d bp)" % (n, a.lo, a.hi, L))
    print("depth min/med/max: %d/%d/%d   positions<min_depth: %d"
          % (ds[0], ds[len(ds) // 2], ds[-1],
             sum(1 for x in ds if x < a.min_depth)))

    out = []
    mixed = 0
    for c in acc:
        mc = c.most_common(2)
        if not mc:
            out.append("N")
            continue
        b, k = mc[0]
        if len(mc) > 1 and mc[1][1] / float(k + mc[1][1]) > a.minority:
            mixed += 1
        out.append(b if k >= a.min_depth else "N")
    hap = "".join(out)
    print("N=%d   positions with minority allele > %d%%: %d"
          % (hap.count("N"), int(a.minority * 100), mixed))

    # 只看窗口内与参考的差异
    diffs = [i + 1 for i in range(a.lo - 1, min(a.hi, L)) if hap[i] != ref[i]]
    print("differences vs reference inside window: %d %s"
          % (len(diffs), diffs[:20]))
    if mixed == 0 and diffs:
        print("-> 窗口内无双峰但和参考不同：参考那一层是别的分子（游离片段/共提质粒），"
              "本文件用到的就是这一版；把它写进 .gb 的 COMMENT 并说明来源。")

    if a.out:
        with open(a.out, "w") as fh:
            fh.write(">span_consensus_%d_%d\n%s\n" % (a.lo, a.hi, hap))
        print("written", a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
