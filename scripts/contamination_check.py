#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""contamination_check —— 判定"质粒里多出来的这段是真实转座，还是测序/建库污染"

用户必问的一句话是"三代测序会不会把转座子之类的东西污染进来？"。
只答"深度均匀"是不够的。这里把六条独立判据一次跑完，输出可写进报告的硬证据。

判据（任一不满足都要在报告里降级成"推断"）:
 1. **靶位点重复 (target-site duplication)** —— 真实转座会在插入片段两端留下
    相同长度的正向重复。污染只是"多出 DNA"，不会在两端造出重复。
 2. **分区深度**（--bam 可选）—— 插入内部 vs 骨架的深度应一致（同一分子同一拷贝数）。
    注意：要用"纯质粒 reads"的比对表，否则嵌合体把两端深度抬高 1.5x 会误导。
 3. **"空接点"探针命中必须为 0** —— 把插入挖掉拼出"未插入版"接点，扫全部 reads。
    命中 0 = 群体里不存在不含该片段的分子 -> 克隆内固定插入。
 4. **单条 read 打通整个元件** —— 同时含左右接点、且延伸到接点外骨架的 read 有多少条。
 5. **兄弟样本对照**（--sibling 可选）—— 同一批另外几管里命中该片段的 reads 应为 0。
 6. **插入位点两侧是质粒骨架**（由接点上下文打印出来人工确认）。

用法:
  python3 contamination_check.py --fa plasmid.fa --fastq reads.fastq --ins 1297-2634 \
      [--bam pure.bam] [--sibling other1.fastq other2.fastq]

  --ins 用 1-based 闭区间，覆盖"插入片段 + 其靶位点重复"整体
  （不知道该区间的边界时：先和已知母本/设计图比对，找 offset 跳变处）
"""
import argparse
import collections
import subprocess
import sys

from Bio import SeqIO
from Bio.Seq import Seq


def load(p):
    return str(next(SeqIO.parse(p, "fasta")).seq).upper()


def win(s, o, n):
    return s[o:o + n] if o + n <= len(s) else s[o:] + s[:o + n - len(s)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fa", required=True, help="拼接好的环状质粒序列")
    ap.add_argument("--fastq", required=True, help="该样本的 reads")
    ap.add_argument("--ins", required=True, help="插入区间，1-based 闭区间，如 1297-2634")
    ap.add_argument("--bam", default=None, help="该 reads 比对到 --fa 的 bam（做分区深度）")
    ap.add_argument("--sibling", nargs="*", default=[], help="同批次其他样本 fastq")
    ap.add_argument("--probe", type=int, nargs="*", default=[20, 30, 40],
                    help="接点探针的半长（bp）")
    a = ap.parse_args()

    seq = load(a.fa)
    L = len(seq)
    A1, B1 = [int(x) for x in a.ins.split("-")]
    A, B = A1 - 1, B1                      # 0-based 半开 [A,B)
    ins = seq[A:B]
    print("# 质粒 %d bp；插入区间 %d-%d（%d bp）" % (L, A1, B1, B - A))

    raw = [str(r.seq).upper() for r in SeqIO.parse(a.fastq, "fastq")]
    reads = raw + [str(Seq(s).reverse_complement()) for s in raw]
    print("# reads %d 条（正反链展开 %d）" % (len(raw), len(reads)))

    verdict = []

    # ---------- 1. 靶位点重复 ----------
    print("\n== 1. 靶位点重复 (target-site duplication)")
    left9 = seq[A - 30:A]
    right30 = seq[B:B + 30]
    print("  插入前 30 : %s" % left9)
    print("  插入后 30 : %s" % right30)
    dr = 0
    for k in range(6, 15):
        if ins[:k] == right30[:k]:
            dr = k
            print("  长度 %2d bp: 片段首=%s  片段后=%s  ★完全相同" % (k, ins[:k], right30[:k]))
        else:
            break
    if dr:
        print("  -> 靶位点重复 %d bp；元件本体 = %d - %d = %d bp" % (dr, B - A, dr, B - A - dr))
        verdict.append("DR%d: 存在 %d bp 正向重复（随机概率 4^-%d），支持真实转座" % (dr, dr, dr))
    else:
        print("  -> 未检出靶位点重复")
        verdict.append("DR: 无靶位点重复 —— 不能断言真实转座，需其它判据")

    # ---------- 2. 分区深度 ----------
    if a.bam:
        print("\n== 2. 分区深度（务必用纯质粒 reads 的 bam）")
        cov = {}
        for line in subprocess.run(["samtools", "depth", "-a", a.bam],
                                   capture_output=True, text=True).stdout.strip().split("\n"):
            f = line.split("\t")
            if len(f) >= 3:
                cov[int(f[1])] = int(f[2])

        def region(x, y):
            v = [cov.get(i, 0) for i in range(x, y + 1)]
            return sum(v) / len(v), min(v)
        mu_ins, mn_ins = region(A1, B1)
        print("  插入内部       %5d-%-5d mean %6.1fx min %dx" % (A1, B1, mu_ins, mn_ins))
        ok = True
        for name, (x, y) in [("骨架 35S/MCS", (max(1, A1 - 800), A1 - 100)),
                             ("骨架 KanR", (min(L, B1 + 100), min(L, B1 + 800)))]:
            mu, mn = region(x, y)
            ratio = mu_ins / mu if mu else 0
            print("  %-14s %5d-%-5d mean %6.1fx min %dx  比值 %.2f"
                  % (name, x, y, mu, mn, ratio))
            if not 0.7 < ratio < 1.4:
                ok = False
        if ok:
            verdict.append("深度: 插入与骨架深度一致 -> 同一分子同一拷贝数")
        else:
            verdict.append("深度: 插入与骨架深度不一致 -> 可能是独立 DNA 分子（污染/混合群体），需追查")

    # ---------- 3 & 4. 接点 ----------
    print("\n== 3/4. 接点探针")
    empty = seq[:A] + seq[B:]
    for k in a.probe:
        p_no = empty[A - k:A] + empty[A:A + k]
        p_yes = seq[A - k:A] + seq[A:A + k]
        print("  %2d+%2d bp: 空接点命中 %-4d | 带插入接点命中 %d"
              % (k, k, sum(1 for s in reads if p_no in s), sum(1 for s in reads if p_yes in s)))
    k = max(a.probe)
    n_no = sum(1 for s in reads if (empty[A - k:A] + empty[A:A + k]) in s)
    n_yes = sum(1 for s in reads if (seq[A - k:A] + seq[A:A + k]) in s)
    verdict.append("空接点: 命中 %d 条（0 = 群体里不存在不含该片段的分子）" % n_no)

    left_j = seq[A - k:A] + ins[:k]
    right_j = ins[-k:] + seq[B:B + k]
    both = [s for s in reads if left_j in s and right_j in s]
    print("  跨左接点 %d 条 | 跨右接点 %d 条 | 同时含两个接点 %d 条"
          % (sum(1 for s in reads if left_j in s), sum(1 for s in reads if right_j in s), len(both)))
    if both:
        ln = sorted(len(s) for s in both)
        far_l = sum(1 for s in both if seq[max(0, A - 430):A - 400] in s)
        far_r = sum(1 for s in both if seq[B + 400:B + 430] in s)
        print("  这些 read 长度 min %d / median %d / max %d" % (ln[0], ln[len(ln) // 2], ln[-1]))
        print("  其中延伸到接点外 400bp 骨架的: 左 %d 条 / 右 %d 条" % (far_l, far_r))
        verdict.append("单分子: %d 条 read 打通两个接点（%d/%d 条延伸到接点外骨架）"
                       % (len(both), far_l, far_r))

    # 接点序列一致性
    print("  跨接点 reads 的接点序列是否一致:")
    for nm, probe, st in [("LJ", seq[A - 15:A], A - 15), ("RJ", ins[-15:], B - 15)]:
        cnt = collections.Counter()
        for s in reads:
            i = s.find(probe)
            while i >= 0:
                cnt[s[i:i + 40]] += 1
                i = s.find(probe, i + 1)
        ref = seq[st:st + 40] if st >= 0 else ""
        top = cnt.most_common(2)
        if top:
            print("    %s 参考 %s | 最常见 %s x%d %s"
                  % (nm, ref, top[0][0], top[0][1], "== 参考" if top[0][0] == ref else "!= 参考"))

    # ---------- 5. 兄弟样本 ----------
    if a.sibling:
        print("\n== 5. 兄弟样本对照（排除试剂/barcode 共同污染）")
        probes = [seq[A: B - 30][i:i + K_] for i in range(0, max(1, B - A - 30), 60)
                  for K_ in (30,)]
        for fq in a.sibling:
            other = [str(r.seq).upper() for r in SeqIO.parse(fq, "fastq")]
            other += [str(Seq(s).reverse_complement()) for s in other]
            hit = sum(1 for s in other if any(p in s for p in probes))
            print("  %-40s reads %4d 条，命中该片段 %d 条" % (fq.split("/")[-1][:40], len(other) // 2, hit))
            verdict.append("兄弟对照 %s: 命中 %d" % (fq.split("/")[-1][:28], hit))

    # ---------- 6. 接点上下文 ----------
    print("\n== 6. 插入位点上下文（两侧应是质粒骨架，不是宿主基因组）")
    print("  左接点 ...%s | %s..." % (seq[A - 40:A], ins[:40]))
    print("  右接点 ...%s | %s..." % (ins[-40:], seq[B:B + 40]))

    print("\n=== 汇总结论（写报告直接引用）")
    for v in verdict:
        print("  - " + v)
    print("""
判读口径: 判据 1（靶位点重复）+ 3（空接点命中 0）+ 4（单条 read 打通）+ 5（兄弟样本 0）
同时成立 -> "克隆内真实转座，不是测序污染"，可以写进报告；
只有深度均匀、或只有长度对得上 -> 只能写"疑似/推断"，不能下结论。""")
    return 0


if __name__ == "__main__":
    sys.exit(main())
