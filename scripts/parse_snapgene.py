#!/usr/bin/env python3
"""解析 SnapGene .dna 文件 → 打印序列/拓扑/元件, 并导出 .fasta。
用法: python3 parse_snapgene.py <file.dna> [out.fasta]
依赖: biopython (pip install biopython)
"""
import sys, os
from Bio import SeqIO

path = sys.argv[1]
out  = sys.argv[2] if len(sys.argv) > 2 else os.path.splitext(path)[0] + ".fasta"

# 首字节自检: \x09 + "SnapGene" 表示 ABIF/.dna
head = open(path, "rb").read(16)
if not (head[:1] == b"\x09" and b"SnapGene" in head):
    print(f"[警告] {path} 首字节不像 SnapGene .dna: {head!r}")

rec = SeqIO.read(path, "snapgene")
seq = str(rec.seq).upper()
print(f"文件      : {path}")
print(f"长度      : {len(seq)} bp")
print(f"拓扑      : {rec.annotations.get('topology')}")
print(f"元件数    : {len(rec.features)}")
print(f"5' 开头   : {seq[:60]}")

# 大小写分区: 大写区常=插入片段, 小写区=载体骨架 (真存在文件字节里)
raw = seq
runs, prev, n, pos = [], raw[0].isupper(), 1, 0
for c in raw[1:]:
    u = c.isupper()
    if u == prev:
        n += 1
    else:
        runs.append((pos, pos + n, "大" if prev else "小", n)); pos += n; prev, n = u, 1
runs.append((pos, pos + n, "大" if prev else "小", n))
print("\n大小写分区 (大写区通常=插入片段):")
for a, b, k, n in runs:
    print(f"  {a+1:>6}-{b:<6} ({n:>5} bp) {k}写")

print("\n元件:")
for f in rec.features:
    q = f.qualifiers
    nm = q.get("label") or q.get("gene") or q.get("note") or [f.type]
    nm = nm[0] if isinstance(nm, list) else nm
    print(f"  {f.type:12s} {str(f.location):22s} {nm}")

with open(out, "w") as fh:
    fh.write(f">{rec.id or os.path.basename(path)} len={len(seq)} topology={rec.annotations.get('topology')}\n")
    for i in range(0, len(seq), 60):
        fh.write(seq[i:i+60] + "\n")
print(f"\n已写出: {out}")
