#!/usr/bin/env python3
# -*- coding: utf-8 -*-
""".gb 交付前自检 —— 把本 skill 交付环节踩过的坑做成一次跑的检查。

背景（2026-12 TSM<batch-id> 实证）：交付 4 个 .gb 时同时中招了
  ① 模板默认值在 DEFINITION/COMMENT 里写死了 "de novo assembly with Flye"，
     而实际走的是公司 BAM 多数碱基反推（假溯源，坑 128）；
  ② `ascii_clean` 漏了 `™`，`capTEV™` 把非 ASCII 带进了 .gb（坑 127）；
  ③ 用正则改 source `/note` 命中了错的特征、还把长度字段吞成 "4 bp"（坑 127）；
  ④ 有一管 637 bp 零覆盖（N），报告里必须写明"未覆盖、未从任何样本补入"（坑 126）。
这四条都能程序化查，别再靠肉眼回读。

用法：
  python3 gb_delivery_check.py <a.gb> [b.gb ...]
  python3 gb_delivery_check.py *.gb --allow-flye      # 真跑过 flye 时才加

退出码 0 = 全部通过；1 = 有问题（逐条打印）。
"""
import argparse
import os
import re
import sys

try:
    from Bio import SeqIO
    from Bio.Seq import Seq
except ImportError:
    sys.exit('需要 biopython：用 base 的 python3 跑（坑 74/113）')

# 只有真的跑过 flye 才允许出现这些词
FLYE_WORDS = ('Flye', 'de novo assembly', 'de novo assembled')
# 只要有 N，报告/注释里必须出现其中至少一个，才算做了披露
N_DISCLOSURE = ('no read support', 'not filled', 'undetermined',
                'no coverage', 'zero coverage', 'N stretch')


def n_runs(seq, min_len=10):
    runs, st = [], None
    for i, c in enumerate(seq):
        if c == 'N' and st is None:
            st = i
        elif c != 'N' and st is not None:
            if i - st >= min_len:
                runs.append((st + 1, i, i - st))
            st = None
    if st is not None and len(seq) - st >= min_len:
        runs.append((st + 1, len(seq), len(seq) - st))
    return runs


def check(path, allow_flye):
    problems, info = [], []
    raw = open(path, encoding='utf-8', errors='replace').read()

    # 1) 非 ASCII（坑 66 ④ / 122 / 127）
    bad = sorted({c for c in raw if ord(c) > 127})
    if bad:
        problems.append('非 ASCII 字符 %s（跑 ascii_clean / 手工替换后回读复验）' % bad)

    # 2) 假溯源（坑 128）
    if not allow_flye:
        hit = [w for w in FLYE_WORDS if w.lower() in raw.lower()]
        if hit:
            problems.append('文本里出现 %s，但没跑 flye -> 假溯源。'
                            '用 gb_from_assembly.py --provenance bam-recon 或手工改写' % hit)

    # 3) 能不能被解析（改了文本之后最容易坏在这）
    try:
        rec = SeqIO.read(path, 'genbank')
    except Exception as e:
        return ['SeqIO.parse 失败: %s' % e], info
    seq = str(rec.seq).upper()
    L = len(seq)

    # 4) 拓扑 / 长度自洽
    if rec.annotations.get('topology') != 'circular':
        problems.append('topology=%s（质粒应为 circular）' % rec.annotations.get('topology'))
    locus_len = None
    m = re.match(r'^LOCUS\s+\S+\s+(\d+)\s+bp', raw)
    if m:
        locus_len = int(m.group(1))
        if locus_len != L:
            problems.append('LOCUS 写 %d bp，实际序列 %d bp' % (locus_len, L))

    # 5) 每个 CDS 的翻译自检（坑 66 ⑥ / 100 / 111 / 121）
    mism = []
    for f in rec.features:
        tr = f.qualifiers.get('translation', [None])[0]
        if not tr:
            continue
        frag = str(f.extract(rec.seq))
        cs0 = int(f.qualifiers.get('codon_start', ['1'])[0]) - 1
        if cs0:
            frag = frag[cs0:]
        calc = str(Seq(frag[:len(frag) // 3 * 3]).translate())
        if calc.rstrip('*') != tr.rstrip('*'):   # 坑 121：必须 rstrip 再比
            mism.append(f.qualifiers.get('label', [f.type])[0])
    if mism:
        problems.append('翻译与 /translation 不一致: %s（查 strand / codon_start / 移码）' % mism)

    # 6) N 区必须显式披露（坑 126 —— 不许悄悄补、也不许悄悄留）
    runs = n_runs(seq)
    if seq.count('N'):
        info.append('N = %d bp，缺口段落 %s' % (seq.count('N'), runs))
        low = raw.lower()
        if not any(k.lower() in low for k in N_DISCLOSURE):
            problems.append('序列含 %d 个 N，但 COMMENT/note 没有说明这些位点无覆盖、'
                            '未从其他样本补入（坑 126）' % seq.count('N'))
        # 落在缺口里的 CDS 必须能被一眼看出"测不了"
        for f in rec.features:
            if f.type != 'CDS' or 'translation' not in f.qualifiers:
                continue
            tr = f.qualifiers['translation'][0]
            if 'X' in tr:
                info.append('  CDS %s 翻译含 X（落在无覆盖区，属"测不了"）'
                            % f.qualifiers.get('label', ['?'])[0])
    else:
        info.append('N = 0（全长有覆盖）')

    info.append('%d bp, %d features' % (L, len(rec.features) - 1))
    return problems, info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('gb', nargs='+')
    ap.add_argument('--allow-flye', action='store_true',
                    help='确实跑过 flye 时才加（否则 "de novo assembly with Flye" 视为假溯源）')
    a = ap.parse_args()

    failed = 0
    for p in a.gb:
        if not os.path.exists(p):
            print('%-28s MISSING' % os.path.basename(p))
            failed += 1
            continue
        probs, info = check(p, a.allow_flye)
        print('%-28s %s' % (os.path.basename(p), 'OK' if not probs else 'FAIL'))
        for i in info:
            print('    · %s' % i)
        for x in probs:
            print('    !! %s' % x)
        if probs:
            failed += 1

    print('\n%d/%d 通过' % (len(a.gb) - failed, len(a.gb)))
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
