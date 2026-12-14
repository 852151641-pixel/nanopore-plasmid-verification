#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""check_cds_integrity —— CDS 类质粒样本的 ORF 完整性检查(补核苷酸一致率的盲区)。

背景(踩坑 13)：核苷酸一致率对 indel 极不敏感。一个**非 3 倍数**的 indel 会造成移码，
其后整条蛋白全错，但一致率仍可能 > 99% 阈值 -> 机器误判"可以使用"。
本脚本把判读口径从"一致率过线"升级为"**一致率过线 且 ORF 完整**"。

用法：
  python3 check_cds_integrity.py --design <design.dna|.gb|.fa> \
      --consensus <分析目录/<样本>/consensus.txt> --insert 2004-3481

  # 批量: 对每个样本各跑一次即可
  for s in SAMPLE1 SAMPLE2; do
    python3 check_cds_integrity.py --design D.dna --insert 2004-3481 \
        --consensus ".../analysis/$s/consensus.txt"
  done

坐标约定：consensus.txt 的坐标须与设计一致(即 CONFIG 里 start_coord=1、未旋转)。
若用了 start_motif 旋转线性化，需先把 consensus 转回设计坐标再比对。

退出码：0=ORF 完整(仅替换) ; 1=★ ORF 异常(移码/提前终止/长度不一致)。
"""
import argparse
import sys

from Bio import SeqIO
from Bio.Seq import Seq


def load_design(path):
    """按 snapgene / genbank / fasta 依次尝试读取设计序列。"""
    last = None
    for fmt in ("snapgene", "genbank", "fasta"):
        try:
            return str(SeqIO.read(path, fmt).seq).upper()
        except Exception as e:  # noqa: BLE001
            last = e
    raise SystemExit(f"无法读取设计文件 {path}: {last}")


def load_consensus(path):
    """拼接 consensus.txt 中所有非 '>' 行(忽略空行)。"""
    return "".join(
        l.strip() for l in open(path) if l.strip() and not l.startswith(">")
    ).upper()


def translate(nt):
    nt = nt[: len(nt) // 3 * 3]
    return str(Seq(nt).translate())


def main():
    ap = argparse.ArgumentParser(description="CDS 质粒样本 ORF 完整性检查")
    ap.add_argument("--design", required=True, help="设计文件 .dna/.gb/.fa")
    ap.add_argument("--consensus", required=True, help="样本 consensus.txt")
    ap.add_argument("--insert", required=True, help='插入区 1-based 含端点, 如 "2004-3481"')
    a = ap.parse_args()

    try:
        s, e = (int(x) for x in a.insert.split("-"))
    except ValueError:
        raise SystemExit('--insert 格式应为 "start-end"，如 "2004-3481"')

    design = load_design(a.design)
    cons = load_consensus(a.consensus)
    if e > len(design):
        raise SystemExit(f"插入区 {a.insert} 超出设计长度 {len(design)} bp")

    dnt = design[s - 1 : e]
    cnt = cons[s - 1 : e]
    dp, cp = translate(dnt), translate(cnt)

    n = min(len(dp), len(cp))
    diffs = [(i + 1, dp[i - 1], cp[i - 1]) for i in range(1, n + 1) if dp[i - 1] != cp[i - 1]]
    internal_stop = cp[:-1].find("*") if cp else -1

    print(f"设计   {a.design.split('/')[-1]}   插入区 {a.insert}")
    print(f"  {len(dnt):>5} bp / {len(dp):>4} aa")
    print(f"实测共识 {a.consensus.split('/')[-1]}")
    print(f"  {len(cnt):>5} bp / {len(cp):>4} aa")
    print(f"长度差: {len(cnt) - len(dnt):+d} bp  (%3 = {len(cnt) % 3})")
    print(f"氨基酸差异: {len(diffs)} 处")
    for aa, x, y in diffs[:25]:
        print(f"   aa#{aa}: 设计 {x} -> 实测 {y}")
    if len(diffs) > 25:
        print(f"   ... 其余 {len(diffs) - 25} 处省略")

    verdict = []
    if len(cnt) != len(dnt):
        verdict.append(f"插入长度不一致(设计 {len(dnt)} vs 实测 {len(cnt)} bp)")
    if (len(cnt) - len(dnt)) % 3 != 0:
        verdict.append("长度差非 3 的倍数 -> 移码")
    if internal_stop >= 0:
        verdict.append(f"实测提前终止于 aa#{internal_stop + 1}")
    if n and len(diffs) > 5 and len(diffs) > 0.3 * n:
        verdict.append(f"下游 {len(diffs)}/{n} 个氨基酸改变 -> 疑似移码")

    print()
    if verdict:
        print("结论: ★ ORF 异常 -> " + "; ".join(verdict))
        return 1
    print("结论: ORF 完整(仅碱基替换，无移码/提前终止)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
