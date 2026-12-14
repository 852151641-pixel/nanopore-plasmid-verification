#!/usr/bin/env python3
"""split_reads_by_signature.py -- 一条 bam/fastq 里有两个分子时，按「特征签名」把 reads 分开。

场景：文库是两个载体的混合（本 skill 坑 138 是互不相关的两个环；坑 158 是一个是另一个的缺失型）。
      覆盖度判归属会错（坑 3），必须用**只属于某一个分子的短序列**当签名。

signature spec（JSON）：
{
  "mol1": ["<28-mer 跨 mol1 独有接点>", "<另一个只属于 mol1 的 28-mer>"],
  "mol2": ["<55 bp 含 mol2 独有插入的接点>", "<落在 mol1 缺失区间内部的 28-mer>"],
  "shared": ["<骨架 28-mer>"]            # 可选，仅用于统计
}
正反链都会被扫（Nanopore 方向随机）。

输出
  <outdir>/<mol>.fastq          每个分子的 reads
  <outdir>/summary.tsv          分类计数 + 每条 read 的归属
  stdout 打印一张计数表，**"both" 必须为 0** ——
  同时含两个分子签名的 read = 嵌合体或污染；不为 0 说明签名选得不对或文库不纯。

用法
  python3 split_reads_by_signature.py --fastq reads.fastq --spec spec.json --outdir split/
  python3 split_reads_by_signature.py --bam x.1.sort.bam --spec spec.json --outdir split/
      （--bam 模式会自动去重：同一 read 名因 supplementary 出现多次时取最长 SEQ）

坑
  · reads 必须**先按 read 名去重**再写 fastq（bam 里 supplementary 会让同一分子出现多次）：
    flye 看到重复会拼出二聚体假长度（坑 54/62/96/132/166）。
  · 签名长度 28 nt 起步、44–55 bp 的接点签名更稳；太短会在同源区误命中。
  · 分类完必须让每个分子的 reads 各自回比、**两边都是 0 变异**才算拆对。
"""
import argparse
import json
import os
import re
import subprocess
import sys
from collections import Counter

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1].upper()


def read_fastq(p):
    recs, name, seq, plus, qual, i = [], None, [], None, [], 0
    with open(p) as f:
        for line in f:
            line = line.rstrip("\n")
            i += 1
            if i % 4 == 1:
                name, seq, qual = line[1:], [], []
            elif i % 4 == 2:
                seq.append(line)
            elif i % 4 == 0:
                recs.append((name, "".join(seq), line))
    return recs


def read_bam(p):
    out = subprocess.run(["samtools", "view", p], capture_output=True, text=True)
    if out.returncode != 0:
        sys.exit("[fatal] samtools view 失败（--bam 需要 samtools 在 PATH）")
    best = {}
    for line in out.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 11 or f[9] == "*":
            continue
        n, s, q = f[0], f[9], f[10]
        if n not in best or len(best[n][0]) < len(s):
            best[n] = (s, q)
    return [(n, s, q) for n, (s, q) in best.items()]


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--fastq")
    g.add_argument("--bam")
    ap.add_argument("--spec", required=True, help="signature JSON")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    spec = json.load(open(a.spec))
    mols = [k for k in spec if k != "shared"]
    sigs = {m: [(x.upper(), rc(x)) for x in spec[m]] for m in mols}
    shared = [(x.upper(), rc(x)) for x in spec.get("shared", [])]

    recs = read_bam(a.bam) if a.bam else read_fastq(a.fastq)
    os.makedirs(a.outdir, exist_ok=True)
    print("reads: %d  (已按 read 名去重)" % len(recs))

    buckets = {m: [] for m in mols}
    buckets["shared_only"] = []
    counts = Counter()
    rows = []
    for name, seq, qual in recs:
        s = seq.upper()
        hit = {}
        for m in mols:
            hit[m] = any(f in s or r in s for f, r in sigs[m])
        hits = [m for m in mols if hit[m]]
        if len(hits) > 1:
            counts["both"] += 1
            rows.append((name, "BOTH", len(s)))
        elif len(hits) == 1:
            buckets[hits[0]].append((name, seq, qual))
            counts[hits[0]] += 1
            rows.append((name, hits[0], len(s)))
        else:
            sh = any(f in s or r in s for f, r in shared) if shared else True
            buckets["shared_only"].append((name, seq, qual))
            counts["shared_only" if sh else "unassigned"] += 1
            rows.append((name, "shared" if sh else "unassigned", len(s)))

    print("\n%-14s %6s %10s" % ("class", "reads", "bp"))
    for k in list(mols) + ["shared_only", "both", "unassigned"]:
        if k in buckets:
            v = buckets[k]
            print("%-14s %6d %10d" % (k, len(v), sum(len(x[1]) for x in v)))
        else:
            print("%-14s %6d %10s" % (k, counts.get(k, 0), "-"))

    if counts.get("both", 0):
        print("\n!! both = %d ≠ 0：签名不互斥，或文库里有嵌合分子。"
              "先换更特异的签名重试，别直接往下拆。" % counts["both"])

    for m in mols:
        p = os.path.join(a.outdir, "%s.fastq" % m)
        with open(p, "w") as f:
            for n, s, q in buckets[m]:
                f.write("@%s\n%s\n+\n%s\n" % (n, s, q))
        print("wrote", p)
    if shared:
        p = os.path.join(a.outdir, "shared_only.fastq")
        with open(p, "w") as f:
            for n, s, q in buckets["shared_only"]:
                f.write("@%s\n%s\n+\n%s\n" % (n, s, q))
        print("wrote", p, "（纯骨架，两个分子共用，拼装时按需加回）")

    with open(os.path.join(a.outdir, "summary.tsv"), "w") as f:
        f.write("read\tclass\tlength\n")
        for r in rows:
            f.write("%s\t%s\t%d\n" % r)
    print("\n下一步：每个分子的 fastq 各自 flye / 各自回比，两边都 0 变异才算拆对。")


if __name__ == "__main__":
    main()
