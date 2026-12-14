#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""homopolymer_deviation_scan —— 逐位统计纳米孔 reads 在同聚物上的长度偏离，
给出"每个位点的偏离率" + "全库基线偏离率"。

为什么需要它（SKILL.md 坑 152）：
  公司 *.变异统计表.xlsx 报一条 "Indel: AC->A 15.6%" 时，光看这个百分比判不了是
  (1) 纳米孔在同聚物上少读/多读一个碱基的误读，还是
  (2) 这一管里真的有不纯亚群 / 混合克隆。
  唯一可靠的定量口径是「单点偏离率 vs 本库同聚物基线偏离率」：
      单点 ≈ 基线            -> 误读
      单点 >= 3-5x 基线       -> 真亚群
  再加一条几乎决定性的证据：**姊妹克隆在同一位置的偏离率**。
  同一构建、两个独立克隆同幅度出现 = 误读；本管 12x 姊妹管 = 真亚群。

用法：
  # 单管
  python3 homopolymer_deviation_scan.py --ref recon/pGEX-GeneB-1.fa \
      --fastq 成功/pGEX-GeneB-1_xxx.fastq
  # 多管并列（推荐：一次给出姊妹克隆对照）
  python3 homopolymer_deviation_scan.py --ref recon/ref.fa \
      --fastq a.fastq --fastq b.fastq --label GeneB-1 --label GeneB-2
  # 只看某几个位点（--focus 1-based，逗号分隔）
  python3 homopolymer_deviation_scan.py --ref x.fa --fastq y.fastq --focus 527,559

输出：
  * 每个 (样本 x 位点) 的偏离率表（按偏离率降序）
  * 表尾「全库基线」= 所有位点合并后的 偏离数 / 覆盖数
  * --focus 时额外打印该位点的游程长度分布（{3: 8, 4: 39} 这种）

注意：
  * 锚点法要求 up-anchor 在参考里唯一（脚本自己过滤 ref.count(up) != 1 的位点）；
    跨环状原点的同聚物会因为锚点被截断而跳过 —— 对这类位点用 --focus 手工指定。
  * 只统计「锚点 + 下游 down_anchor 都完整匹配」的 reads，避免嵌合 read 污染游程计数。
  * 正反链都扫（很多 reads 在质粒的另一条链上），否则覆盖数会少一半。
"""
import argparse
import collections
import glob
import os
import sys

from Bio import SeqIO
from Bio.Seq import Seq

UP = 20
DOWN = 20


def load_fa(p):
    s = str(SeqIO.read(p, 'fasta').seq).upper()
    assert len(s) > 1000, '参考序列太短，检查文件: %s' % p
    return s


def homopolymers(ref, min_run):
    out = []
    i, L = 0, len(ref)
    while i < L:
        j = i
        while j < L and ref[j] == ref[i]:
            j += 1
        if j - i >= min_run:
            out.append((i + 1, j - i, ref[i]))     # 1-based start, run length, base
        i = j
    return out


def build_anchors(ref, runs):
    """只保留 up/down 锚点在参考里唯一的位点。"""
    anchors = {}
    for pos, ln, b in runs:
        i0 = pos - 1
        up = ref[i0 - UP:i0]
        down = ref[i0 + ln:i0 + ln + DOWN]
        if len(up) < UP or len(down) < DOWN:
            continue                            # 贴着环状原点，跳过
        if ref.count(up) != 1:
            continue                            # 锚点不唯一，跳过
        anchors[(pos, ln, b)] = (up, down)
    return anchors


def scan(fastq, anchors, min_reads):
    res = {k: collections.Counter() for k in anchors}
    ntot = 0
    for rec in SeqIO.parse(fastq, 'fastq'):
        ntot += 1
        s = str(rec.seq).upper()
        for q in (s, str(Seq(s).reverse_complement())):
            for k, (up, down) in anchors.items():
                st = q.find(up)
                if st < 0:
                    continue
                pos, ln, b = k
                j = st + UP
                n = 0
                while j + n < len(q) and q[j + n] == b:
                    n += 1
                if q[j + n:j + n + DOWN] == down:
                    res[k][n] += 1
    rows = []
    ok = bad = 0
    for k, c in res.items():
        n = sum(c.values())
        if n < min_reads:
            continue
        pos, ln, b = k
        right = c.get(ln, 0)
        wrong = n - right
        ok += right
        bad += wrong
        rows.append({'pos': pos, 'len': ln, 'base': b, 'reads': n,
                     'dev': wrong, 'rate': wrong / n, 'dist': dict(sorted(c.items()))})
    rows.sort(key=lambda r: -r['rate'])
    base = bad / (ok + bad) if (ok + bad) else 0.0
    return rows, base, ntot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', required=True, help='recon_from_company_bam.py 输出的参考 FASTA')
    ap.add_argument('--fastq', action='append', default=[], help='可重复；按 --label 顺序对应')
    ap.add_argument('--label', action='append', default=[], help='可重复；缺省用 fastq 文件名')
    ap.add_argument('--min-run', type=int, default=4, help='同聚物最短长度（默认 4）')
    ap.add_argument('--min-reads', type=int, default=10, help='位点最少覆盖 reads 数（默认 10）')
    ap.add_argument('--focus', default='', help='只看这些 1-based 位点，逗号分隔')
    ap.add_argument('--top', type=int, default=12, help='每管打印前 N 个高偏离位点')
    a = ap.parse_args()

    ref = load_fa(a.ref)
    runs = homopolymers(ref, a.min_run)
    anchors = build_anchors(ref, runs)
    labels = a.label or [os.path.basename(f).split('_')[0] for f in a.fastq]
    while len(labels) < len(a.fastq):
        labels.append(os.path.basename(a.fastq[len(labels)]).split('_')[0])

    print('参考 %d bp ; 同聚物(>=%d bp) %d 个 ; 可用唯一锚点 %d 个'
          % (len(ref), a.min_run, len(runs), len(anchors)))

    focus = set(int(x) for x in a.focus.split(',') if x.strip())
    for fq, lab in zip(a.fastq, labels):
        rows, base, ntot = scan(fq, anchors, a.min_reads)
        print('\n' + '=' * 78)
        print('%s   reads=%d   可用位点=%d   全库基线偏离率=%.1f%%'
              % (lab, ntot, len(rows), 100 * base))
        if focus:
            for r in rows:
                # 同聚物内任一被点名的位点都算命中
                if any(r['pos'] <= p < r['pos'] + r['len'] for p in focus):
                    print('  FOCUS pos %-5d (run %dx%s)  n=%-3d 偏离 %5.1f%%  dist=%s'
                          % (r['pos'], r['len'], r['base'], r['reads'], 100 * r['rate'], r['dist']))
                    ratio = r['rate'] / base if base else float('inf')
                    print('        -> %.1fx 基线 ; %s'
                          % (ratio, '疑为真亚群/混合克隆（对比姊妹克隆同位置）'
                             if ratio >= 3 else '与基线同量级，判同聚物误读'))
        print('  --- 偏离率最高的 %d 个位点 ---' % a.top)
        for r in rows[:a.top]:
            print('  pos %-5d len %-2d %s  n=%-3d 偏离 %5.1f%%  (%4.1fx 基线)  dist=%s'
                  % (r['pos'], r['len'], r['base'], r['reads'], 100 * r['rate'],
                     (r['rate'] / base if base else 0), r['dist']))


if __name__ == '__main__':
    main()
