#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""homopolymer_noise_profile —— 判定"某同聚物位点的 indel 是测序噪声还是质粒真亚群"

背景（SKILL.md 坑 152–156 / references/homopolymer-indel-triage.md）：
公司变异表常报某个同聚物位点有 X% 的 reads 少一个碱基。X% 本身不能定性 ——
纳米孔 basecaller 对同聚物是**系统性收缩偏置**，不同位点错读率天然不同（实测同一质粒
4-mer 同聚物的位点间错读率 0–33%，中位数 7.5%）。所以必须拿"本管自己的全库同聚物分布"
当零假设，而不是拿一个固定阈值（如 15% / 20%）判。

做四件事：
  1. 全库同聚物（>= --min-len）逐位点统计"read 里观测长度 != 参考长度"的比例 → 分布/排名；
  2. 目标位点在 同碱基数位点 里的排名 + 二项检验 P(X>=k | n, p=全库基线)；
  3. 按观测长度分组，给每组的碱基质量均值与 read 长度（差读 vs 真亚群的辅助判据，可能不一致，要如实报）；
  4. 给了 --sibling 就并列跑一遍姊妹克隆 —— 同一位置姊妹管只有几个百分点、本管几十个百分点，
     才是"真亚群/混克隆"最强的一票（实测 50.7% vs 6.2%，p=9.6e-19）。

用法:
  python3 homopolymer_noise_profile.py --ref recon/A.fa --fastq 成功/A.fastq \
      --site 527 --site-len 4 --site-base C \
      [--sibling-ref recon/B.fa --sibling-fastq 成功/B.fastq] \
      [--min-len 4] [--flank 20] [--min-support 10]

判读口径（实测阈值，见 reference）:
  * 目标位点排名在 同碱基数位点 的前 10%、p<0.01、且姊妹管同位置低于基线 → 真亚群
  * 排名在中段、p>0.05                                    → 测序噪声
  * 只能拿到单一管时，第二档结论最多写"怀疑"，并给出 Sanger 复核建议
依赖: biopython（用 base 的 python3 跑，见坑 74/113）
"""
import argparse
import collections
import glob
import math
import os
import re

from Bio import SeqIO
from Bio.Seq import Seq


def load_fa(path):
    s = str(SeqIO.read(path, 'fasta').seq).upper()
    assert len(s) > 1000, 'FASTA 读出来只有 %d bp，检查路径/格式（坑 118）' % len(s)
    return s


def find_runs(ref, min_len):
    out, i, L = [], 0, len(ref)
    while i < L:
        j = i
        while j < L and ref[j] == ref[i]:
            j += 1
        if j - i >= min_len:
            out.append((i + 1, j - i, ref[i]))     # 1-based start, run length, base
        i = j
    return out


def build_anchors(ref, runs, flank):
    """每个同聚物取上游 flank bp 唯一锚点 + 下游 flank bp 校验段。锚点不唯一就跳过。"""
    anchors = {}
    for pos, ln, b in runs:
        i0 = pos - 1
        up = ref[i0 - flank:i0]
        dn = ref[i0 + ln:i0 + ln + flank]
        if len(up) < flank or len(dn) < flank:
            continue
        if ref.count(up) != 1:
            continue
        anchors[(pos, ln, b)] = (up, dn)
    return anchors


def scan_reads(fastq, anchors, flank, keep_reads=False):
    """返回 (tot, dev, per_read) ; per_read = [(read_id, {site:(obs_len, meanQ, read_len)})]"""
    tot = collections.Counter()
    dev = collections.Counter()
    per_read = []
    for rec in SeqIO.parse(fastq, 'fastq'):
        s = str(rec.seq).upper()
        qual = rec.letter_annotations['phred_quality']
        obs = {}
        for site, (up, dn) in anchors.items():
            pos, ln, b = site
            for rev, q in ((False, s), (True, str(Seq(s).reverse_complement()))):
                st = q.find(up)
                if st < 0:
                    continue
                k = st + flank
                n = 0
                while k + n < len(q) and q[k + n] == b:
                    n += 1
                if q[k + n:k + n + flank] == dn:
                    qq = list(reversed(qual)) if rev else list(qual)
                    win = qq[max(0, k - 10):min(len(qq), k + n + 10)]
                    mq = sum(win) / len(win) if win else 0.0
                    obs[site] = (n, mq, len(s))
                    tot[site] += 1
                    if n != ln:
                        dev[site] += 1
                break
        if keep_reads and obs:
            per_read.append((rec.id, obs))
    return tot, dev, per_read


def binom_sf(k, n, p):
    """P(X >= k) for Binom(n, p)"""
    if n <= 0:
        return float('nan')
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


def profile(label, ref, fq, site, site_len, site_base, min_len, flank, min_support):
    runs = find_runs(ref, min_len)
    anchors = build_anchors(ref, runs, flank)
    tot, dev, per_read = scan_reads(fq, anchors, flank, keep_reads=True)
    all_obs = sum(tot.values())
    all_dev = sum(dev.values())
    base = all_dev / all_obs if all_obs else 0.0
    key = (site, site_len, site_base)
    T, D = tot.get(key, 0), dev.get(key, 0)
    af = D / T if T else float('nan')

    # 同一碱基数（如都是 4-mer）的位点分布
    peers = sorted(((dev[k] / tot[k], k) for k in tot
                    if k[1] == site_len and tot[k] >= min_support), reverse=True)
    rank = next((i + 1 for i, (_, k) in enumerate(peers) if k[0] == site), None)
    ratios = sorted(a for a, _ in peers)

    print('=' * 78)
    print('%s：位点 %d（%d x %s）' % (label, site, site_len, site_base))
    if not T:
        print('  !! 该位点深度不足（%d 条 reads 跨过），不下结论' % T)
        return None
    print('  本管：%d/%d = %.1f%% 的跨位点 reads 长度偏离' % (D, T, 100 * af))
    print('  全库基线：%d/%d = %.2f%%（%d 个同聚物位点，%d 条 read-位点观察）'
          % (all_dev, all_obs, 100 * base, len(tot), all_obs))
    p = binom_sf(D, T, base)
    print('  二项检验 P(X>=%d | n=%d, p=%.3f) = %.3g' % (D, T, base, p))
    if rank:
        print('  %d-mer 位点共 %d 个（reads>=%d）；本管排名 %d/%d'
              % (site_len, len(peers), min_support, rank, len(peers)))
        print('  同碱基数位点偏离率：中位 %.1f%% / 均值 %.1f%% / 最高 %.1f%%'
              % (100 * ratios[len(ratios) // 2], 100 * sum(ratios) / len(ratios), 100 * ratios[-1]))
        print('  前 6 名：%s' % [(k[0], round(100 * a, 1)) for a, k in peers[:6]])

    # 按观测长度分组（质量/读长辅助判据）
    groups = collections.defaultdict(list)
    for rid, obs in per_read:
        if key in obs:
            n, mq, rl = obs[key]
            groups[n].append((mq, rl))
    print('  按观测长度分组：')
    for n in sorted(groups):
        v = groups[n]
        tag = '  <-- 与参考一致' if n == site_len else ''
        print('    %d x %s : %3d 条  meanQ=%.1f  平均 read 长度=%d%s'
              % (n, site_base, len(v), sum(x for x, _ in v) / len(v),
                 sum(y for _, y in v) / len(v), tag))
    return dict(T=T, D=D, af=af, base=base, p=p, rank=rank, n_peers=len(peers), groups=groups)


def verdict(d, sib):
    if d is None:
        return '深度不足，无法判读'
    if sib and sib.get('T'):
        sb = sib['af']
        if d['af'] >= 0.30 and d['af'] >= 5 * max(sb, 1e-9):
            return ('疑似质粒真亚群/混克隆（本管 %.0f%% vs 姊妹管 %.0f%%）→ 换管或用 Sanger 复核该段'
                    % (100 * d['af'], 100 * sb))
        if d['af'] <= max(2.5 * d['base'], sb + 0.10):
            return ('与全库同聚物噪声同量级（本管 %.0f%% vs 姊妹管 %.0f%%，基线 %.1f%%）→ 判为测序噪声'
                    % (100 * d['af'], 100 * sb, 100 * d['base']))
    if d['p'] is not None and d['p'] > 0.05 and d['rank'] and d['rank'] > 0.25 * d['n_peers']:
        return ('落在同聚物噪声分布中段（排名 %d/%d, p=%.2f）→ 判为测序噪声'
                % (d['rank'], d['n_peers'], d['p']))
    if d['p'] is not None and d['p'] < 0.01 and d['rank'] and d['rank'] <= max(3, 0.1 * d['n_peers']):
        return ('超过本管噪声分布（排名 %d/%d, p=%.2g）→ 疑似真亚群，建议 Sanger 复核'
                % (d['rank'], d['n_peers'], d['p']))
    return '证据不足以下结论：只报数字，标"未能定性"，并建议对该段送 Sanger'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', required=True, help='本管测序重建/共识 FASTA')
    ap.add_argument('--fastq', required=True, help='本管原始 fastq（不要用公司 bam 里的被裁剪 reads）')
    ap.add_argument('--site', type=int, required=True, help='目标同聚物起始坐标（1-based）')
    ap.add_argument('--site-len', type=int, default=4, help='目标同聚物在参考里的长度')
    ap.add_argument('--site-base', required=True, help='同聚物碱基，如 C / T')
    ap.add_argument('--sibling-ref')
    ap.add_argument('--sibling-fastq')
    ap.add_argument('--min-len', type=int, default=4, help='参与基线统计的最短同聚物长度')
    ap.add_argument('--flank', type=int, default=20, help='锚点/校验段长度')
    ap.add_argument('--min-support', type=int, default=10, help='某位点至少多少 read 才进分布')
    a = ap.parse_args()

    d = profile('本管', load_fa(a.ref), a.fastq, a.site, a.site_len,
                a.site_base.upper(), a.min_len, a.flank, a.min_support)
    sib = None
    if a.sibling_ref and a.sibling_fastq:
        sib = profile('姊妹管', load_fa(a.sibling_ref), a.sibling_fastq, a.site,
                      a.site_len, a.site_base.upper(), a.min_len, a.flank, a.min_support)
    print('=' * 78)
    print('判定：%s' % verdict(d, sib))
    print('提醒：报告里要写"有 X%% 的 reads 在该同聚物少一个碱基，共识为完整 %s"，'
          '不要写成"质粒在此处缺失"（坑 153）。' % (a.site_base.upper() * a.site_len))


if __name__ == '__main__':
    main()
