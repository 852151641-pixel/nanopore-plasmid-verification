#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
recon_from_company_bam —— 从公司 `*.1.sort.bam` 反推"实测参考序列"（无设计图批次的第一步）

为什么需要它：
  公司 zip 里的 `*.sort.bam` 是公司自己 de novo 组装 + 比对的结果，它的参考序列
  就是"实测质粒序列"。按 CIGAR 逐位做多数碱基投票即可重建出零 N、全覆盖的全长序列，
  比强行 flye 更稳（小质粒长读跨重复时 flye 会碎片化或出 N× 重复）。

依赖：只要 `samtools`（不依赖 pysam —— 很多 env 没装）。
用法：
  python3 recon_from_company_bam.py *.sort.bam                  # 输出到 ./recon
  python3 recon_from_company_bam.py --outdir recon --min-depth 3 成功/*.sort.bam
  python3 recon_from_company_bam.py --name-mode full bam...      # FASTA header 用完整 SN

输出：<outdir>/<样本名>.fa  + stdout 报表（长度 / reads 数 / N 数 / 平均深度 / 零覆盖段）

拿到重建序列之后再做（见 SKILL.md 坑 59–60）：
  ① 每管 reads 回比自身重建序列 -> 验 0 变异、深度均匀、无零覆盖
  ② 各管互相比对（31-mer 集合 + minimap2 -c）定结构差异 / 发现"两管其实是同一质粒"
"""
import sys, os, re, subprocess, collections, argparse

CIG = re.compile(r'(\d+)([MIDNSHP=X])')


def sh(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout


def header_refs(bam):
    refs = []
    for line in sh('samtools view -H %s' % bam).splitlines():
        if line.startswith('@SQ'):
            d = dict(kv.split(':', 1) for kv in line.split('\t')[1:])
            refs.append((d['SN'], int(d['LN'])))
    return refs


def recon(bam, outfa, min_depth=3, zero_min=20, name_mode='first'):
    refs = header_refs(bam)
    if not refs:
        print('!! %s 没有 @SQ 头，跳过' % bam)
        return
    acc = {rn: [collections.Counter() for _ in range(L)] for rn, L in refs}
    p = subprocess.Popen(['samtools', 'view', '-F', '0x904', bam], stdout=subprocess.PIPE, text=True)
    nread = 0
    for line in p.stdout:
        f = line.split('\t')
        if len(f) < 11:
            continue
        rn = f[2]
        if rn not in acc:
            continue
        pos = int(f[3]) - 1
        seq = f[9]
        if seq == '*':
            continue
        cols = acc[rn]
        q = 0
        for num, op in CIG.findall(f[5]):
            num = int(num)
            if op in 'M=X':
                for k in range(num):
                    if pos + k < len(cols):
                        b = seq[q + k].upper()
                        if b in 'ACGT':
                            cols[pos + k][b] += 1
                pos += num
                q += num
            elif op in 'IS':
                q += num
            elif op in 'DN':
                pos += num
        nread += 1
    p.wait()

    with open(outfa, 'w') as fo:
        for rn, L in refs:
            cols = acc[rn]
            seq = ''.join((c.most_common(1)[0][0] if c and max(c.values()) >= min_depth else 'N') for c in cols)
            depths = [sum(c.values()) for c in cols]
            hdr = rn if name_mode == 'full' else rn.split('_')[0]
            fo.write('>%s\n%s\n' % (hdr, seq))
            print('%s  ref=%d  reads=%d  N=%d  meanDepth=%.1f  minDepth=%d'
                  % (os.path.basename(outfa), L, nread, seq.count('N'),
                     sum(depths) / len(depths), min(depths)))
            # 零覆盖/超低覆盖连续段（判"整段缺失"用）
            runs, st = [], None
            for i, d in enumerate(depths):
                if d == 0 and st is None:
                    st = i
                elif d > 0 and st is not None:
                    if i - st >= zero_min:
                        runs.append((st + 1, i))
                    st = None
            if st is not None and len(depths) - st >= zero_min:
                runs.append((st + 1, len(depths)))
            if runs:
                print('   zero-coverage >=%dbp: %s' % (zero_min, runs))
            del acc[rn]   # 大质粒逐位 Counter 很占内存，用完就放


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('bams', nargs='+')
    ap.add_argument('--outdir', default='recon')
    ap.add_argument('--min-depth', type=int, default=3)
    ap.add_argument('--zero-cov-min', type=int, default=20)
    ap.add_argument('--name-mode', choices=['first', 'full'], default='first',
                    help='first=SN 下划线前段(样本名)，full=完整 SN')
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    for bam in a.bams:
        name = os.path.basename(bam).split('_')[0]
        recon(bam, os.path.join(a.outdir, name + '.fa'),
              a.min_depth, a.zero_cov_min, a.name_mode)
    print('\n完成 -> %s/  （下一步：reads 自回比验 0 变异；各管之间互比定结构差异）' % a.outdir)


if __name__ == '__main__':
    main()
