#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Decide the structural model between a design plasmid and an observed plasmid.

Answers the two questions minimap2 PAF blocks CANNOT answer reliably
(see SKILL.md pitfall 101 / references/foreign-plasmid-and-deletion-model.md):

  A. "observed == design with ONE contiguous deletion, possibly reverse-complemented
      and/or rotated?"  -> enumerates all single-deletion models and asserts pure rotation.
      A deletion whose junction crosses the linearisation origin is split into two PAF
      blocks and *looks* like "a segment moved / got inverted". It is not.

  B. "observed shares nothing with design -- is it one of our lab's existing vectors?"
      -> 25-mer containment rate against a plasmid library directory.

Rotation test is `len(x)==len(y) and x in (y+y)` (O(n)); never `for k in range(len(y))`.

Usage
-----
# single-deletion model check
python3 deletion_model_check.py --design design.fa --observed observed.fa
# also look for "observed == rotated design" when lengths are equal
python3 deletion_model_check.py --design design.fa --observed observed.fa --identity-too
# which of our stock vectors does this unknown plasmid resemble?
python3 deletion_model_check.py --design /tmp/recon/M1.fa --probes "/data/plasmid_db"

Exit codes: 0 = exact model found (or probes ran), 1 = no exact single-deletion model,
            2 = bad input.
"""
import argparse
import glob
import os
import sys

try:
    from Bio import SeqIO
except ImportError:
    sys.exit("need biopython (use the base conda env python3, not the asm env)")


TRANS = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(TRANS)[::-1]


def load_first(path):
    """Read the first record of a fasta/fasta.gz/genbank/snapgene file, uppercased."""
    for fmt in ("fasta", "genbank", "snapgene"):
        try:
            recs = list(SeqIO.parse(path, fmt))
            if recs:
                return str(recs[0].seq).upper()
        except Exception:
            continue
    raise SystemExit("cannot read sequence from %s" % path)


def is_rot(x, y):
    """True if x is a pure rotation of y (same length, same circular content)."""
    return len(x) == len(y) and len(x) > 0 and x in (y + y)


def rot_offset(x, y):
    """Offset k such that y[k:] + y[:k] == x, else -1."""
    if not is_rot(x, y):
        return -1
    return (y + y).find(x)


def kmers(s, k, step):
    return [s[i:i + k] for i in range(0, max(1, len(s) - k + 1), step)]


def containment(query, target, k=25, step=5):
    """Fraction of query k-mers (either strand) present in target."""
    qs = kmers(query, k, step)
    if not qs:
        return 0.0
    tset = set(kmers(target, k, step)) | set(kmers(rc(target), k, step))
    hit = sum(1 for x in qs if x in tset)
    return 100.0 * hit / len(qs)


def probes_mode(design, probe_dir, k=25, step=5):
    paths = []
    for pat in ("*.dna", "*.gb", "*.gbk", "*.fa", "*.fasta", "*.fna"):
        paths += glob.glob(os.path.join(probe_dir, pat))
    if not paths:
        print("!! %s 里没找到质粒文件（*.dna/*.gb/*.fa）" % probe_dir)
        return 1
    rows = []
    for p in sorted(paths):
        try:
            s = load_first(p)
        except SystemExit:
            continue
        rows.append((containment(design, s, k, step), os.path.basename(p), len(s)))
    print("\n=== %s 的 %d-mer 包含率（对 %d 支库质粒）" % (
        os.path.basename(getattr(probes_mode, "_design_path", "query")), k, len(rows)))
    print("   %-30s %8s %9s" % ("库质粒", "长度", "包含率"))
    for pct, name, L in sorted(rows, reverse=True):
        flag = ""
        if pct >= 60:
            flag = "   <== 强同源（同一骨架/同一载体）"
        elif pct >= 20:
            flag = "   <== 部分同源（共享骨架段）"
        print("   %-30s %8d %8.1f%%%s" % (name, L, pct, flag))
    top = max(r[0] for r in rows)
    if top < 5:
        print("\n   结论：最高 %.1f%% ≈ 随机噪声 → 不是库里的任何一支现成载体。" % top)
    return 0


def model_check(design, observed, identity_too=False, max_models=5):
    D, O = len(design), len(observed)
    print("\n设计 %d bp   实测 %d bp   差 %+d bp" % (D, O, O - D))

    if D == O:
        for label, base in (("与设计同向", design), ("与设计反向互补", rc(design))):
            if is_rot(observed, base):
                off = rot_offset(observed, base)
                print("命中：实测是「%s」的纯旋转（offset=%d bp），无缺失无插入。" % (label, off))
                return 0
        if not identity_too:
            print("长度相等但不是纯旋转 → 有替换/indel，本脚本只判结构（缺失/旋转/反向）。")
            return 1
        return 1

    if O > D:
        print("实测比设计长 → 本脚本只处理「实测更短（缺失型）」。"
              "插入型请用 minimap2 -cx asm10 + cs 统计 + references/assembly-artifact-triage.md")
        return 1

    delta = D - O
    # 预筛指纹：取实测中的一个 30-mer（避开首尾，降低落在接点上的概率）
    finger = None
    for frac in (1 / 3, 1 / 2, 2 / 3, 1 / 4, 3 / 4):
        cand = observed[int(O * frac):int(O * frac) + 30]
        if len(cand) == 30:
            finger = cand
            break

    hits = []
    for a in range(0, delta * 0 + D - delta + 1):
        b = a + delta
        model = design[:a] + design[b:]
        if finger is not None:
            # 正确模型里该指纹必然出现（正向或反向互补的 model 中）
            if finger not in model and rc(finger) not in model:
                continue
        for label, base in (("同向", model), ("反向互补", rc(model))):
            if is_rot(observed, base):
                hits.append((a + 1, b, b - a + 1, label, rot_offset(observed, base)))
                if len(hits) >= max_models:
                    break
        if len(hits) >= max_models:
            break

    if not hits:
        print("未找到精确的单缺失模型（枚举了 %d 个候选）。" % (D - delta + 1))
        print("→ 可能有多处 indel / 外源插入 / 重复区歧义；改用 minimap2 --cs=long 统计净 indel，"
              "或 references/assembly-artifact-triage.md 的读级三分法。")
        return 1

    print("\n命中 %d 个精确单缺失模型（实测与模型逐碱基相同，仅起点不同）：" % len(hits))
    for d0, d1, n, label, off in hits:
        print("   缺失 设计 %d-%d（%d bp）  模型方向=%s  实测=模型旋转 %d bp"
              % (d0, d1, n, label, off))
    if len(hits) > 1:
        print("   注意：多个模型都精确匹配 → 设计图里有重复单元，坐标不唯一；"
              "用读级接点计数（接点两侧各 28-mer 双锚定）挑出真实那一个。")
    d0, d1, n, label, off = hits[0]
    print("\n建议结论口径：")
    print("   实测 %d bp = 设计 %d bp − %d bp（设计 %d-%d），只有这一处结构变化，"
          % (O, D, n, d0, d1))
    print("   无倒位 / 无重复 / 无外源插入（模型级逐碱基比对已验证：%s，差 0 个碱基）。" % label)
    print("   仍要补两道独立证据：① 跨接点的读级 28-mer 双锚定计数 vs 同管内部对照位点；")
    print("   ② 公司 @SQ LN == %d。" % O)
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--design", required=True,
                    help="design/reference sequence (fasta/gb/dna/fa)")
    ap.add_argument("--observed", help="observed (recon or assembled) sequence; triggers model check")
    ap.add_argument("--probes", help="directory of stock plasmids for 25-mer containment")
    ap.add_argument("--identity-too", action="store_true",
                    help="when lengths are equal, also report plain rotation/revcomp match")
    ap.add_argument("--max-models", type=int, default=5)
    ap.add_argument("--k", type=int, default=25)
    ap.add_argument("--step", type=int, default=5)
    a = ap.parse_args()

    design = load_first(a.design)
    rc_code = 0

    if a.probes:
        probes_mode._design_path = a.design
        rc_code = probes_mode(design, a.probes, a.k, a.step)

    if a.observed:
        observed = load_first(a.observed)
        rc_code = model_check(design, observed, a.identity_too, a.max_models)

    if not a.probes and not a.observed:
        ap.error("至少给 --observed 或 --probes 之一")
    return rc_code


if __name__ == "__main__":
    sys.exit(main())
