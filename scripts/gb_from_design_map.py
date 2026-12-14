#!/usr/bin/env python3
"""设计图 (.dna/.gb/.fa) + BAM 反推序列 -> 交付 .gb（坐标系 = 设计图）。

场景（SKILL.md 坑 148-151）：用户把设计图和批次 zip 一起给、说"只要 .gb"。
分工固定：序列取实测（recon_from_company_bam.py 的输出），注释取设计图，坐标用设计图坐标系。
因为实测旋转后与设计图逐碱基相同，注释坐标原位照搬，不需要 CIGAR 坐标映射。

用法:
  python3 gb_from_design_map.py \
      --design design-A.dna \
      --recon  recon_c12/clone-1.fa \
      --sample clone-1 \
      --order  TSM<batch-id> \
      --extra-orf extra_orfs.json \
      --out    clone-1_TSM<batch-id>.gb

extra_orfs.json（可选，用来补设计图没标的目的 CDS，坑 150；坐标 1-based 含端点）:
  [{"label": "GeneB (inferred)", "start": 5764, "end": 7389, "note": "..."}]

依赖: biopython（用 base 的 python3，坑 74/113）。交付后仍应跑 gb_delivery_check.py。
"""
import argparse
import copy
import json
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

# SnapGene/公司注释里的非 ASCII 常见字符（坑 66/122/127）
NONASCII = {"\u03bc": "u", "\u03b2": "beta", "\u00ae": "(R)", "\u2122": "(TM)",
            "\u2192": "->", "\u2013": "-", "\u2014": "-", "\u00a0": " ",
            "\u2265": ">=", "\u03b1": "alpha"}


def load_any(path):
    """读 .dna(SnapGene) / .gb / .fa，返回 SeqRecord。"""
    with open(path, "rb") as fh:
        head = fh.read(1)
    if path.lower().endswith(".dna") and head != b"\t":
        # 首字节不是 SnapGene 的 \\t -> 多半是 parse_snapgene.py 输出的 FASTA 被改名（坑 117）
        return SeqIO.read(path, "fasta")
    if path.lower().endswith((".gb", ".gbk", ".genbank")):
        return SeqIO.read(path, "genbank")
    if path.lower().endswith((".fa", ".fasta", ".fna")):
        return SeqIO.read(path, "fasta")
    return SeqIO.read(path, "snapgene")


def clean(value):
    s = str(value).replace("&nbsp;", " ")
    for a, b in NONASCII.items():
        s = s.replace(a, b)
    return "".join(c if ord(c) < 128 else "?" for c in s)


def put_in_design_frame(design, recon):
    """把实测序列旋转/反补到设计图坐标系；返回 (meas, k, flipped)。不成立则 SystemExit。"""
    d, r = design, recon
    if len(d) != len(r):
        sys.exit(f"长度不等: 设计图 {len(d)} vs 实测 {len(r)} —— 不是同一分子，别用本脚本（走坑 101/109 定结构）")
    for flipped in (False, True):
        x = str(Seq(r).reverse_complement()) if flipped else r
        off = (d + d).find(x)
        if off >= 0:
            k = len(d) - off          # ★ 不是 off（坑 148）
            return x[k:] + x[:k], k, flipped
    sys.exit("实测序列不是设计图的纯旋转（含反向链），不能用本脚本；先按坑 101/109 定结构")


def translate_of(feature, seq):
    """按 strand + codon_start 翻译特征（支持 join / 负链跨原点）。"""
    nts = feature.extract(seq)
    cs = int(feature.qualifiers.get("codon_start", ["1"])[0]) - 1
    nts = nts[cs:]
    return str(nts[:(len(nts) // 3) * 3].translate())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--recon", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--order", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--extra-orf", help="json 列表: [{label,start,end,note}] 1-based 含端点")
    ap.add_argument("--comment", action="append", default=[], help="额外 COMMENT 行，可重复")
    ap.add_argument("--date", default=None, help="e.g. 13-DEC-2026")
    a = ap.parse_args()

    design_rec = load_any(a.design)
    d = str(design_rec.seq).upper()
    r = str(SeqIO.read(a.recon, "fasta").seq).upper()
    meas, k, flipped = put_in_design_frame(d, r)
    assert meas == d, "旋转后仍与设计图不同 —— 不该发生，检查 put_in_design_frame"
    print(f"[seq] {len(d)} bp; 实测旋转 {k} bp" + ("（反向链）" if flipped else "") + " 后与设计图逐碱基相同")

    # ---- 特征表：移植设计图 + 洗 ASCII + 修 SnapGene 专有写法 --------------
    feats, notes = [], []
    for f in design_rec.features:
        q = {key: [clean(v) for v in vals] for key, vals in f.qualifiers.items()}
        q.pop("parts", None)                       # SnapGene 专有（坑 149）
        if "translation" in q:                     # join CDS 的 ',' 分隔（坑 149）
            q["translation"] = [v.replace(",", "") for v in q["translation"]]
        feats.append(SeqFeature(copy.deepcopy(f.location), type=f.type, qualifiers=q))

    for f in feats:
        if f.type != "CDS" or "translation" not in f.qualifiers:
            continue
        stored = "".join(f.qualifiers["translation"]).rstrip("*")
        calc = translate_of(f, Seq(meas)).rstrip("*")
        if calc != stored:
            lab = f.qualifiers.get("label", ["?"])[0]
            notes.append(f"{lab}: stored translation != computed -> replaced with computed")
            f.qualifiers["translation"] = [calc]

    # ---- 补设计图没标的目的 CDS（坑 150）---------------------------------
    if a.extra_orf:
        for item in json.load(open(a.extra_orf, encoding="utf-8")):
            s, e = int(item["start"]), int(item["end"])
            prot = str(Seq(meas[s - 1:e]).translate())
            if not (prot.startswith("M") and prot.count("*") == 1 and prot.endswith("*")):
                sys.exit(f"extra ORF {item['label']} {s}..{e} 读框不干净（内部终止 {prot.count('*')}），不写进 .gb")
            feats.append(SeqFeature(
                FeatureLocation(s - 1, e, strand=1), type="CDS",
                qualifiers={"label": [clean(item["label"])],
                            "product": [clean(item.get("product", item["label"]))],
                            "codon_start": ["1"], "transl_table": ["1"],
                            "translation": [prot.rstrip("*")],
                            "note": [clean(item.get("note", "inferred ORF; not annotated on the supplied vector map"))]}))
            print(f"[orf] {item['label']}: {s}..{e} ({e - s + 1} bp, {len(prot) - 1} aa, 0 内部终止)")

    # ---- 组装 SeqRecord -------------------------------------------------
    order = f" (order {a.order})" if a.order else ""
    src_note = (f"Whole-plasmid sequence of clone {a.sample}{order}. Sequence reconstructed per base "
                f"(majority base, depth>=3) from the vendor *.1.sort.bam alignments; no de novo assembler "
                f"was used. Rotating the reconstruction by {k} bp makes it identical to the supplied vector "
                f"map at every position (0 substitution, 0 indel). Feature table transplanted from that map.")
    src = SeqFeature(FeatureLocation(0, len(d), strand=1), type="source",
                     qualifiers={"organism": ["synthetic construct"],
                                 "mol_type": ["other DNA"],
                                 "note": [clean(src_note)]})
    comment = [clean(f"Sample {a.sample}{order}."),
               "Sequence source: per-base majority base (depth >= 3) from the vendor *.1.sort.bam; "
               "no de novo assembler was used.",
               "The measured sequence equals the supplied vector map at every position; the two differ only "
               f"in linearisation start (rotation {k} bp), so this file can be overlaid on the map directly."]
    comment += [clean(x) for x in a.comment]

    rec = SeqRecord(Seq(meas), id=a.sample, name=a.sample[:16],
                    description=f"{a.sample} plasmid, {len(d)} bp, circular; nanopore whole-plasmid sequencing")
    rec.features = [src] + feats
    rec.annotations = {"molecule_type": "DNA", "topology": "circular",
                       "data_file_division": "SYN", "source": "synthetic construct",
                       "organism": "synthetic construct", "comment": comment}
    if a.date:
        rec.annotations["date"] = a.date

    # ---- ASCII 硬闸（坑 122/127）：出文件前扫所有 qualifier/annotation ----
    bad = [(f.type, key) for f in rec.features for key, vals in f.qualifiers.items()
           for v in vals if any(ord(c) > 127 for c in str(v))]
    bad += [(("annotation"), key) for key, v in rec.annotations.items()
            if any(ord(c) > 127 for c in (" ".join(v) if isinstance(v, list) else str(v)))]
    if bad:
        sys.exit(f"仍有非 ASCII 字符: {bad}")

    SeqIO.write(rec, a.out, "genbank")
    print(f"[wrote] {a.out}")

    # ---- 回读自检 -------------------------------------------------------
    chk = SeqIO.read(a.out, "genbank")
    s = str(chk.seq).upper()
    assert s == d and len(chk.features) == len(rec.features)
    mm = sum(1 for f in chk.features if f.type == "CDS" and "translation" in f.qualifiers
             and translate_of(f, Seq(s)).rstrip("*") != "".join(f.qualifiers["translation"]).rstrip("*"))
    print(f"[self-check] {len(s)} bp, {len(chk.features)} features, CDS 翻译不符 {mm} 处, N={s.count('N')}")
    for n in notes:
        print("  note:", n)
    if mm or s.count("N"):
        print("  !! 交付前处理：N 区保留不补（坑 126），翻译不符需查 strand/codon_start")
    print("下一步: python3 gb_delivery_check.py <本文件>   （bam-recon 不需要 --allow-flye，坑 136）")


if __name__ == "__main__":
    main()
