#!/usr/bin/env python3
"""环状质粒按 motif 起点线性化(环形旋转), 输出 .fasta + 新坐标区间。
用法: python3 linearize_plasmid.py <in.fa> <motif> <out.fa> [区间起 区间止]  (区间为输入的0-based half-open)
例:   python3 linearize_plasmid.py design.fa TAATACGACTCACTATAGG design_linear_T7.fa 0 1390
"""
import sys

def read_fa(p):
    seqs, name, buf = {}, None, []
    for line in open(p):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name: seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name: seqs[name] = "".join(buf)
    return seqs

inp, motif, out = sys.argv[1], sys.argv[2].upper(), sys.argv[3]
region = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else None

seqs = read_fa(inp)
assert len(seqs) == 1, f"期望单条环状序列, 得到 {len(seqs)} 条"
name, s = next(iter(seqs.items()))
S = s.upper()
L = len(S)
pos = S.find(motif)
assert pos >= 0, f"motif {motif} 未找到"
print(f"motif 起点(0-based): {pos}  全长: {L}")

lin = S[pos:] + S[:pos]
with open(out, "w") as fh:
    fh.write(f">{name.split('.')[0]}_linearized_at_{motif[:8]} len={L}\n")
    for i in range(0, L, 60):
        fh.write(lin[i:i+60] + "\n")
print(f"已写出: {out}")
print(f"新起点前40: {lin[:40]}")

if region:
    a, b = region
    na, nb = (a - pos) % L, (b - pos) % L
    print(f"原区间[{a}:{b}] 在新坐标: {na} .. {nb} (若 na>nb 则跨起点分两段)")
