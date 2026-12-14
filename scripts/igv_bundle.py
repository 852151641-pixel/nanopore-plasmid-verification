#!/usr/bin/env python3
"""igv_bundle.py -- 用户要「IGV 能看、带索引的 bam」时的固定交付动作。

做四件事：
  1) samtools faidx 参考（没有 .fai 就建）
  2) minimap2 -ax map-ont 带 @RG，把 fastq 比对到参考
  3) samtools sort + index  → <样本>.sorted.bam / .bai
  4) 写 说明_IGV加载.txt（含环状质粒 supplementary 的坑）

用法
  python3 igv_bundle.py --ref ref.fa --outdir /path/IGV \
      --sample pGEX6p-3=reads.fastq --sample pGEX6p-4=reads.fastq \
      [--gb annotated.gb] [--batch TSM<batch-id>] [--note "自定义结论行"]

判据（脚本最后会打印，必须自己读一遍）：
  · 覆盖 0 零覆盖位点、<10x 位点数为 0
  · bcftools call -mv 无变异；若有，逐条人看（同聚物 vs 真差异，见坑 5/108/152）
  · 无 >1.6x 中位数的深度段（排除串联重复，坑 50）

注意
  · 参考序列的坐标系要选「用户认得的那个」（历史交付 .gb 的旋转），而不是公司 bam 的坐标；
    并在说明里写「本文件第 1 位 = 公司参考第 N 位，整体错位 N-1 bp」。
  · .bai 必须和 .bam 同目录、同前缀，IGV 只按 <bam>.bai 找索引。
"""
import argparse
import os
import statistics
import subprocess
import sys


def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True, **kw)


def need(binname):
    if sh("command -v %s" % binname).returncode != 0:
        sys.exit("[fatal] 缺 %s：export PATH=<conda_base>/envs/asm/bin:"
                 "<conda_base>/bin:$PATH" % binname)


def depth_stats(bam, ln):
    out = sh("samtools depth -a %s" % bam).stdout
    d = [int(l.split("\t")[2]) for l in out.splitlines() if l.strip()]
    if not d:
        return None
    med = statistics.median(d)
    return dict(pos=len(d), zero=sum(1 for x in d if x == 0),
                lt10=sum(1 for x in d if x < 10), min=min(d), max=max(d),
                mean=sum(d) / len(d), med=med,
                spike=sum(1 for x in d if x > 1.6 * med))


def variants(ref, bam):
    cmd = ("bcftools mpileup -f %s --annotate AD,DP -Q 10 -q 10 %s 2>/dev/null | "
           "bcftools call -mv 2>/dev/null | grep -v '^#'" % (ref, bam))
    return [l for l in sh(cmd).stdout.splitlines() if l.strip()]


INSTRUCTIONS = """批次 {batch} —— {names} 质粒比对（IGV 交付）
==========================================================

{conclusion}

文件清单
  参考序列 + .fai        {ref}
  bam + bai（每管一份）  {bams}
  {gbline}

IGV 打开步骤
  1. Genomes → Load Genome from File… 选 {refbase}
  2. File → Load from File… 选 <样本>.sorted.bam
     · .bai 必须与 .bam 同目录、文件名只差 .bai 后缀
  3. （可选）File → Load from File… 选 .gb —— 元件名会作为注释轨道显示
  4. 环状质粒在 IGV 里是线性显示：拖到最右端再往右会接回第 1 位。
     跨原点的 reads 是 supplementary / soft-clip 形式，
     要在 bam 轨道右键勾 "Show supplementary alignments" 才看得全
     （本批 {softclip} 条 reads 属此类）。不勾会以为原点附近没覆盖。

比对质量
{stats}

{provenance}
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True, help="参考 FASTA")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", action="append", required=True,
                    help="<样本名>=<reads.fastq>，可重复")
    ap.add_argument("--gb", default=None, help="可选的注释 .gb（同序列），会一起拷进交付目录")
    ap.add_argument("--batch", default="")
    ap.add_argument("--note", default="", help="写进说明文件的结论行")
    ap.add_argument("--provenance", default="", help="溯源段落（可多行，用 \\n）")
    a = ap.parse_args()

    for b in ("minimap2", "samtools"):
        need(b)
    os.makedirs(a.outdir, exist_ok=True)

    ref = os.path.abspath(a.ref)
    if not os.path.exists(ref + ".fai"):
        sh("samtools faidx %s" % ref)
    refbase = os.path.basename(ref)
    ln = int(open(ref + ".fai").read().split("\t")[1])
    print("ref: %s  %d bp" % (refbase, ln))
    # 交付目录要自带参考序列 + .fai（说明文件第 1 步就要求用户加载它）
    import shutil
    for src in (ref, ref + ".fai"):
        dst = os.path.join(a.outdir, os.path.basename(src))
        if os.path.abspath(dst) != os.path.abspath(src):
            if not os.path.exists(dst):
                shutil.copy(src, dst)

    stats_lines, bam_names, sc_total = [], [], 0
    for spec in a.sample:
        if "=" not in spec:
            sys.exit("[fatal] --sample 要写成 <名>=<fastq>")
        name, fq = spec.split("=", 1)
        bam = os.path.join(a.outdir, "%s.sorted.bam" % name)
        rg = r"@RG\tID:%s\tSM:%s\tPL:ONT\tDS:%s %s" % (name, name, name, a.batch)
        cmd = ('minimap2 -ax map-ont -t 6 -R "%s" "%s" "%s" 2>/dev/null '
               '| samtools sort -T /tmp/%s.tmp -@ 2 -o "%s" - 2>/dev/null'
               % (rg, ref, fq, name, bam))
        r = sh(cmd)
        if r.returncode != 0 or not os.path.exists(bam):
            sys.exit("[fatal] %s 比对失败:\n%s" % (name, r.stderr[-800:]))
        sh("samtools index -@ 2 %s" % bam)
        if not os.path.exists(bam + ".bai"):
            sys.exit("[fatal] %s 索引没生成" % bam)

        fs = sh("samtools flagstat -@ 2 %s" % bam).stdout.splitlines()
        tot = fs[0].split()[0] if fs else "?"
        mapped = fs[6].split()[0] if len(fs) > 6 else "?"
        prim = fs[2].split()[0] if len(fs) > 2 else "?"
        sc = int(sh("samtools view %s | awk '{split($6,c,\"S\"); if(length(c)>1) n++} END{print n+0}'" % bam).stdout.strip() or 0)
        sc_total += sc
        st = depth_stats(bam, ln)
        var = variants(ref, bam)
        print("\n== %s ==  mapped %s / %s (primary %s), soft-clip %d" % (name, mapped, tot, prim, sc))
        if st:
            print("   depth: pos=%d zero=%d lt10=%d min=%d med=%d max=%d mean=%.1f spike(>1.6x)=%d"
                  % (st["pos"], st["zero"], st["lt10"], st["min"], st["med"], st["max"],
                     st["mean"], st["spike"]))
        print("   variants: %d" % len(var))
        for v in var[:20]:
            print("     ", v)
        stats_lines.append("  %-12s mapped %s/%s（primary %s）  %s  mean %.1fx  min %dx max %dx  变异 %d"
                           % (name, mapped, tot, prim,
                              "0 零覆盖" if st and st["zero"] == 0 else ("零覆盖 %d" % st["zero"] if st else "?"),
                              st["mean"] if st else 0, st["min"] if st else 0,
                              st["max"] if st else 0, len(var)))
        bam_names.append("%s.sorted.bam (+.bai)" % name)

    gbline = "注释轨道               %s" % os.path.basename(a.gb) if a.gb else "（本次未附 .gb）"
    if a.gb:
        import shutil
        shutil.copy(a.gb, a.outdir)

    txt = INSTRUCTIONS.format(
        batch=a.batch or "(未指定批次)", names=" / ".join(s.split("=")[0] for s in a.sample),
        conclusion=(a.note or "见 比对质量 / 溯源 两节").strip(),
        ref=refbase, refbase=refbase, gbline=gbline,
        bams=", ".join(bam_names), softclip=sc_total,
        stats="\n".join(stats_lines),
        provenance=(a.provenance or "").strip())

    p = os.path.join(a.outdir, "说明_IGV加载.txt")
    open(p, "w", encoding="utf-8").write(txt)
    print("\nwrote %s" % p)
    print("交付目录：%s" % a.outdir)
    print("自检要点：zero=0 / lt10=0 / variants 逐条看 / spike=0（坑 50/152）")


if __name__ == "__main__":
    main()
