#!/usr/bin/env python3
"""
样本 → 设计 归属识别 (一批质粒 × 多个设计).

判据 = 插入区覆盖 (NOT 整体一致率 —— 所有设计共用骨架, 整体一致率无区分力).
  命中设计      : 插入区深度 ≈ 骨架区深度
  错配设计      : 插入区深度 ≈ 0,  骨架区照常有深度 (骨架本来就 map 得上)
  空载体/失败样本: 插入区深度 ≈ 0 且骨架正常

插入区由 SnapGene .dna 的【大小写分区】自动推断 (大写=插入, 小写=骨架).
若设计是 .fasta (无大小写信息), 请用 --insert 手动给区间, 或自行改 REGIONS.

用法:
  python3 assign_samples_to_designs.py \
      --designs "/path/to/design_dir" \
      --samples "/path/to/fastq_dir" \
      --out     "/path/to/work_dir"

依赖: minimap2 samtools (conda bioconda), Biopython.
注意: samtools depth -r 的区域名必须与 @SQ SN 逐字一致 -> 脚本用设计 fasta 头名做 SN.
"""
import argparse, glob, os, re, subprocess, sys

def run(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True)

def case_split_insert(seq):
    """返回 (insert_start, insert_end) 1-based inclusive, 基于大小写分区; 无小写则返回 None."""
    runs, prev, start = [], seq[0].isupper(), 0
    for i, c in enumerate(seq[1:], 1):
        if c.isupper() != prev:
            runs.append((prev, start, i)); prev, start = c.isupper(), i
    runs.append((prev, start, len(seq)))
    big = [(s, e) for up, s, e in runs if up and (e - s) > 50]  # 忽略零头
    big.sort(key=lambda x: x[1] - x[0], reverse=True)
    return big[0] if big else None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--designs", required=True, help="含 *.dna / *.fasta 的目录")
    ap.add_argument("--samples", required=True, help="含 *.fastq 的目录")
    ap.add_argument("--out", required=True, help="工作目录")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    from Bio import SeqIO
    designs = {}   # name -> {"fa": path, "len": L, "ins": (s,e) or None}
    for f in sorted(glob.glob(a.designs + "/*.dna") + glob.glob(a.designs + "/*.fasta")
                    + glob.glob(a.designs + "/*.fa")):
        name = re.sub(r"\.(dna|fasta|fa)$", "", os.path.basename(f))
        if f.endswith(".dna"):
            rec = SeqIO.read(f, "snapgene"); seq = str(rec.seq).upper()
            ins = case_split_insert(str(rec.seq))   # 用原始大小写
            ins = (ins[0] + 1, ins[1]) if ins else None   # 转 1-based inclusive
        else:
            seq = "".join(l.strip() for l in open(f) if not l.startswith(">")).upper()
            ins = None
        fa = f"{a.out}/{name}.fa"
        with open(fa, "w") as o:
            o.write(f">{name}\n" + "\n".join(seq[i:i+60] for i in range(0, len(seq), 60)) + "\n")
        designs[name] = {"fa": fa, "len": len(seq), "ins": ins, "sn": name}
        run(f"minimap2 -d {a.out}/{name}.mmi {fa} 2>/dev/null")
        print(f"[design] {name}: {len(seq)} bp, 插入区(1-based)={ins}")

    def mean_depth(bam, sn, s, e):
        out = run(f"samtools depth -a -r '{sn}:{s}-{e}' {bam} 2>/dev/null | "
                  f"awk '{{s+=$3;n++}}END{{printf \"%.1f\",(n?s/n:0)}}'").stdout
        return float(out or 0)

    samples = sorted({os.path.basename(f).split("_")[0] for f in glob.glob(a.samples + "/*.fastq")})
    print(f"\n{'样本':<20}{'设计':<12}{'插入区深度':>11}{'骨架区深度':>11}  判定")
    verdict = {}
    for s in samples:
        fq = glob.glob(f"{a.samples}/{s}*.fastq")[0]
        per = {}
        for nm, d in designs.items():
            bam = f"{a.out}/{s}__{nm}.bam"
            run(f"minimap2 -ax map-ont -t {a.threads} {a.out}/{nm}.mmi '{fq}' 2>/dev/null "
                f"| samtools sort -o {bam} - 2>/dev/null; samtools index {bam} 2>/dev/null")
            if d["ins"]:
                ins = mean_depth(bam, d["sn"], d["ins"][0], d["ins"][1])
                # 骨架区 = 插入区之外取一段
                bk0 = d["ins"][1] + 1; bk1 = min(d["len"], bk0 + 2000)
                bk = mean_depth(bam, d["sn"], bk0, bk1)
            else:
                ins, bk = float("nan"), float("nan")
            per[nm] = (ins, bk)
        hit = [nm for nm, (i, b) in per.items() if i == i and i > 5]
        v = hit[0] if len(hit) == 1 else ("两者都有?" if len(hit) > 1 else "无插入=空载体/失败")
        verdict[s] = v
        for nm, (i, b) in per.items():
            mark = "  <== 命中" if nm == v else ""
            print(f"{s:<20}{nm:<12}{i:>11.1f}{b:>11.1f}{mark}")
        print()
    print("=== 归属汇总 ===")
    for s, v in verdict.items():
        print(f"  {s:<20} -> {v}")
    print("\n下一步: 对命中设计做甲方案(minimap2->bcftools->consensus), 再按区域算一致率并出可视化。")

if __name__ == "__main__":
    sys.exit(main())
