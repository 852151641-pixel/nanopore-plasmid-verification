#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nanopore_alignment —— 三代(Nanopore)测序质粒验证流水线
把测序 reads 比对到"设计序列", 判每个样本是否与设计一致, 出自包含可视化 HTML。

用法:
    python3 nanopore_alignment.py                     # 用脚本内 CONFIG
    python3 nanopore_alignment.py --config myconf.py  # 用外部配置(覆盖 CONFIG)
    python3 nanopore_alignment.py --sample pHIS-0000-1   # 只跑某个样本

依赖(bioconda): minimap2, samtools, bcftools ; python: biopython

输出目录命名约定: <批次压缩包名去.zip> + "analysis"
    例: TSM<batch-id>全部结果文档.zip -> TSM<batch-id>全部结果文档analysis
"""
import os, sys, subprocess, difflib, json, base64, shutil, glob, argparse

SKILL_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEMPLATES = os.path.join(SKILL_DIR, "templates")
ASSETS    = os.path.join(SKILL_DIR, "assets")

# =============================================================================
# ★★★★★  参 数 配 置 区  —— 只改这里  ★★★★★
# =============================================================================
CONFIG = {
    # ---------------- 原始数据(批次压缩包) ----------------
    # 给这个: 自动推导输出目录 + 从 zip 直接读 reads(无需手动解压), 用完自动清理解压的临时目录
    "batch_zip": "/data/designs/TSM<batch-id>全部结果文档.zip",
    # zip 内 reads 所在子目录(收敛搜索范围; 留空=全 zip 递归找)
    "read_subdir": "成功",

    # ---------------- 输出目录 ----------------
    # None = 自动推导: <zip去.zip> + workdir_suffix
    # 也可显式写死一个绝对路径
    "workdir": None,
    "workdir_suffix": "analysis",   # 输出目录 = 压缩包名 + 这个后缀

    # ---------------- 判定阈值(默认值, 按需改) ----------------
    "thr_promoter": 98.0,   # 启动子/非CDS 区一致率阈值 %
    "thr_cds":      99.0,   # CDS 区一致率阈值 %

    # ---------------- 可视化 / 清理 ----------------
    "make_diff_html":   True,   # 参考 vs 实测 线性差异图
    "make_pileup_html": True,   # 交互式 reads 堆叠 (自包含, 无需服务器)
    "pileup_embedded":  True,   # True=数据内嵌单文件(双击即开); False=引用外部文件(需HTTP服务)
    "keep_intermediate": False, # False=出最终结果后删中间文件+解压临时目录

    # ---------------- 载体设计(每个设计一条) ----------------
    # 键 = 设计名(供 samples 引用)
    #   file         : 设计序列文件, 支持 .dna(SnapGene) / .gb(GenBank) / .fa / .seq
    #   start_motif  : 线性化起点 motif (脚本自动定位正/反向) —— 与 start_coord 二选一
    #   start_coord  : 或直接给 1-based 起点坐标
    #   insert       : 插入片段范围 "start-end"(1-based, 含端点); None=自动
    #                  (.dna 自动取大写区; 或配合下面 ref_file/backbone_file)
    #   ref_file     : 给 reference 片段, 脚本自动在设计里定位插入区
    #   backbone_file: 给原始空载体, 脚本用差集定位插入区
    #   is_cds       : True=按 CDS 阈值判定; 默认 False(按 promoter 阈值)
    "designs": {
        "GeneC": {
            "file":        "/data/designs/GeneC-pGADT7.dna",
            # 该 .dna 全为大写, 无大小写标记 -> 显式给插入区(1-based, 含端点)
            # 插入区由骨架差集确定: 与 GeneB(同一 pGADT7 骨架)比对, 序列在 2003(0-based)分叉,
            # 骨架在 3481(0-based)恢复 -> 插入 = 1-based 2004-3481 (1478 bp)
            # 验证: 该区在 GAL4-AD 融合框内(起始 ATG 为融合蛋白第24个密码子)翻译出 485 aa 完整 ORF
            "insert":      "2004-3481",
            "start_coord": 1,     # 从位置1起(不旋转) -> 参考坐标 = SnapGene 坐标
            "is_cds":      True,  # pGADT7 = Y2H AD 载体, 插入为 CDS -> 99% 阈值
        },
    },

    # ---------------- 测序样本(每条一个) ----------------
    #   name   : 样本名(会作为输出子目录名)
    #   design : 归属的设计(上面的键)
    #   reads  : ① 绝对路径(已有的 fastq/bam)
    #            ② zip 内相对路径(如 "成功/pHIS-xxxx.fastq")
    #            ③ 文件名前缀(如 "pHIS-0000-1", 脚本在 zip 内自动匹配)
    "samples": [
        {"name": "pADT7-GeneC-b-3", "design": "GeneC", "reads": "pADT7-GeneC-b-3"},
        {"name": "pADT7-GeneC-b-5", "design": "GeneC", "reads": "pADT7-GeneC-b-5"},
    ],
}
# =============================================================================
# ★★★★★  配 置 区 结 束  ★★★★★
# =============================================================================


# --------------------------- 基础工具 ---------------------------
def sh(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True)

def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

def find_motif(seq, motif):
    m = motif.upper()
    for i in range(len(seq) - len(m) + 1):
        if seq[i:i+len(m)] == m: return i
    mrc = rc(m)
    for i in range(len(seq) - len(m) + 1):
        if seq[i:i+len(m)] == mrc: return i
    return -1

def resolve_workdir(cfg):
    """输出目录: 显式 workdir 优先; 否则 = <zip去.zip> + suffix"""
    if cfg.get("workdir"): return cfg["workdir"]
    z = cfg.get("batch_zip")
    if not z: raise SystemExit("CONFIG 需要 workdir 或 batch_zip 之一")
    base = z[:-4] if z.lower().endswith(".zip") else z
    return base + cfg.get("workdir_suffix", "analysis")

def extract_batch(zip_path, dest):
    import zipfile
    os.makedirs(dest, exist_ok=True)
    with zipfile.ZipFile(zip_path) as z:
        z.extractall(dest)
    return dest

def resolve_reads(spec, search_root):
    """在 search_root(解压出的目录) 下按 绝对路径/相对路径/文件名前缀 找 reads。
    优先级: fastq > fastq.gz > bam (避免前缀匹配时误取公司 bam)"""
    if os.path.isabs(spec) and os.path.exists(spec): return spec
    if search_root:
        p = os.path.join(search_root, spec)
        if os.path.exists(p): return p
    if search_root:
        exact = glob.glob(os.path.join(search_root, "**", spec), recursive=True)
        if exact: return sorted(exact)[0]
        cands = [f for f in glob.glob(os.path.join(search_root, "**", "*"), recursive=True)
                 if os.path.isfile(f)
                 and (os.path.basename(f).startswith(spec + "_") or os.path.basename(f).startswith(spec))]
        for exts in ((".fastq", ".fastq.gz"), (".bam",)):
            hit = [f for f in cands if f.lower().endswith(exts)]
            if hit: return sorted(hit)[0]
    return spec  # 兜底, 交由下游报错


# --------------------------- 读设计 ---------------------------
def load_design(path):
    """返回 (seq_upper, insert_region_0based_halfopen or None, annot)"""
    low = path.lower()
    if low.endswith(".dna"):
        from Bio import SeqIO
        rec = SeqIO.read(path, "snapgene")
        raw = str(rec.seq); su = raw.upper()
        runs = []; prev = raw[0].isupper(); run = 1
        for c in raw[1:]:
            u = c.isupper()
            if u == prev: run += 1
            else: runs.append((prev, run)); prev = u; run = 1
        runs.append((prev, run))
        pos = 0; best = None
        for up, r in runs:
            if up and (best is None or r > best[1]): best = (pos, pos + r)
            pos += r
        return su, best, {"format": "snapgene", "circular": rec.annotations.get("topology")}
    if low.endswith((".gb", ".gbk", ".genbank")):
        from Bio import SeqIO
        rec = SeqIO.read(path, "genbank")
        return str(rec.seq).upper(), None, {"format": "genbank", "circular": rec.annotations.get("topology")}
    seq = "".join(l.strip() for l in open(path) if l and not l.startswith((">", ";")))
    return seq.upper(), None, {"format": "fasta"}

def locate_by_reference(design, ref_file):
    ref = "".join(l.strip() for l in open(ref_file) if l and not l.startswith(">")).upper()
    d2 = design + design
    for strand, q in (("+", ref), ("-", rc(ref))):
        for i in range(len(design)):
            if d2[i:i+len(q)] == q:
                return (i, i + len(q)), strand
    probe = ref[len(ref)//2-20: len(ref)//2+20]
    for strand, q in (("+", probe), ("-", rc(probe))):
        for i in range(len(design)):
            if sum(a != b for a, b in zip(q, d2[i:i+len(q)])) <= 3:
                off = i - (len(ref)//2-20)
                return (off % len(design), (off + len(ref)) % len(design)), strand
    return None, None

def locate_by_backbone(design, backbone_file):
    bb, _, _ = load_design(backbone_file)
    bb = bb.upper()
    d2 = design + design
    for i in range(len(design)):
        if d2[i:i+len(bb)] == bb:
            return (i + len(bb), i), "backbone_found"
    return None, None

def linearize(seq, start_motif=None, start_coord=None):
    """new[i] = old[(i+r) % L]; 返回 (rotated, r)"""
    L = len(seq)
    if start_coord is not None:
        r = (int(start_coord) - 1) % L
    elif start_motif:
        r = find_motif(seq, start_motif)
        if r < 0:
            print(f"  ! 起点 motif '{start_motif}' 未找到, 用位置1"); r = 0
    else:
        r = 0
    return seq[r:] + seq[:r], r

def rot_interval(s, e, r, L):
    ns, ne = (s - r) % L, (e - r) % L
    return [(ns, ne)] if ns < ne else [(ns, L), (0, ne)]

def region_identity(design, meas, ranges):
    sm = difflib.SequenceMatcher(a=design, b=meas, autojunk=False)
    m = mm = 0
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        for k in range(i2 - i1):
            p = i1 + k
            if any(a <= p < b for a, b in ranges):
                if tag == "equal": m += 1
                else: mm += 1
    t = m + mm
    return (m / t * 100 if t else 0.0), t, mm

def complement_identity(design, meas, ins_ranges):
    sm = difflib.SequenceMatcher(a=design, b=meas, autojunk=False)
    m = mm = 0
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        for k in range(i2 - i1):
            p = i1 + k
            if not any(a <= p < b for a, b in ins_ranges):
                if tag == "equal": m += 1
                else: mm += 1
    t = m + mm
    return (m / t * 100 if t else 0.0), t

def build_aln_columns(design, meas):
    sm = difflib.SequenceMatcher(a=design, b=meas, autojunk=False)
    cols = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            for k in range(i2 - i1): cols.append((design[i1+k], meas[j1+k], i1+k, j1+k))
        elif tag == "replace":
            n = max(i2 - i1, j2 - j1)
            for k in range(n):
                cols.append((design[i1+k] if k < i2-i1 else "-",
                             meas[j1+k] if k < j2-j1 else "-",
                             i1+k if k < i2-i1 else None,
                             j1+k if k < j2-j1 else None))
        elif tag == "delete":
            for k in range(i2 - i1): cols.append((design[i1+k], "-", i1+k, None))
        elif tag == "insert":
            for k in range(j2 - j1): cols.append(("-", meas[j1+k], None, j1+k))
    return cols


# --------------------------- 可视化 ---------------------------
def make_diff_html(sample, design, meas, ins_ranges, ref_len, outdir):
    cols = build_aln_columns(design, meas)
    idx = [i for i, c in enumerate(cols)
           if c[2] is not None and any(a <= c[2] < b for a, b in ins_ranges)]
    if not idx: return None
    sel = cols[min(idx):max(idx)+1]
    sub = sum(1 for c in sel if c[0] != '-' and c[1] != '-' and c[0] != c[1])
    dl  = sum(1 for c in sel if c[0] != '-' and c[1] == '-')
    ins = sum(1 for c in sel if c[0] == '-' and c[1] != '-')
    payload = {"sample": sample,
               "insert": [c[0] for c in sel], "query": [c[1] for c in sel],
               "refpos": [c[2] for c in sel], "qrypos": [c[3] for c in sel],
               "insertStart": min(a for a, _ in ins_ranges),
               "insertEnd":   max(b for _, b in ins_ranges),
               "plasmidLen":  ref_len,
               "stats": {"sub": sub, "del": dl, "ins": ins, "len": len(sel),
                         "ident": round((len(sel)-sub-dl-ins)/len(sel)*100, 2)}}
    tpl = open(os.path.join(TEMPLATES, "diff_insert.html.tpl")).read()
    html = tpl.replace("__DATA__", json.dumps(payload, ensure_ascii=False)).replace("__SAMPLE__", sample)
    os.makedirs(os.path.join(outdir, "viewer"), exist_ok=True)
    p = os.path.join(outdir, "viewer", "diff_insert.html")
    open(p, "w").write(html)
    return p

def make_pileup_html(sample, outdir, ref_fa, ref_len, ins_ranges, bam, embedded=True):
    os.makedirs(os.path.join(outdir, "viewer"), exist_ok=True)
    i0 = min(a for a, _ in ins_ranges); i1 = max(b for _, b in ins_ranges)
    start, end = max(1, i0 - 20), min(ref_len, i1 + 20)
    tpl = open(os.path.join(TEMPLATES, "pileup.html.tpl")).read()
    igv_js = open(os.path.join(ASSETS, "igv.min.js")).read()
    if embedded:
        fa_uri  = "data:application/octet-stream;base64," + base64.b64encode(open(ref_fa, "rb").read()).decode()
        bam_uri = "data:application/octet-stream;base64," + base64.b64encode(open(bam, "rb").read()).decode()
        html = (tpl.replace("__IGV_TAG__", f"<script>{igv_js}</script>")
                   .replace("__FASTA_URI__", fa_uri).replace("__BAM_URI__", bam_uri)
                   .replace("__INDEXED__", "false").replace("__SAMPLE__", sample)
                   .replace("__START__", str(start)).replace("__END__", str(end))
                   .replace("__LEN__", str(ref_len)))
    else:
        shutil.copy(os.path.join(ASSETS, "igv.min.js"), os.path.join(outdir, "viewer", "igv.min.js"))
        html = (tpl.replace("__IGV_TAG__", '<script src="igv.min.js"></script>')
                   .replace("__FASTA_URI__", "../design_linear.fa").replace("__BAM_URI__", "../design_aln.bam")
                   .replace("__INDEXED__", "true").replace("__SAMPLE__", sample)
                   .replace("__START__", str(start)).replace("__END__", str(end))
                   .replace("__LEN__", str(ref_len)))
    p = os.path.join(outdir, "viewer", "pileup.html")
    open(p, "w").write(html)
    return p


# --------------------------- 单样本流程 ---------------------------
def process_sample(sample, design_cfg, reads, outdir, defaults, design_cache, verbose=True):
    os.makedirs(outdir, exist_ok=True)
    key = design_cfg["file"]
    if key not in design_cache:
        design_cache[key] = load_design(design_cfg["file"])
    design, auto_ins, annot = design_cache[key]
    Ld = len(design)

    rot, r = linearize(design, design_cfg.get("start_motif"), design_cfg.get("start_coord"))

    ins_orig = None
    if design_cfg.get("insert"):
        a, b = design_cfg["insert"].split("-"); ins_orig = (int(a)-1, int(b))
    elif design_cfg.get("ref_file"):
        ins_orig, strand = locate_by_reference(design, design_cfg["ref_file"])
    elif design_cfg.get("backbone_file"):
        ins_orig, _ = locate_by_backbone(design, design_cfg["backbone_file"])
    elif auto_ins:
        ins_orig = auto_ins
    ins_ranges = None if ins_orig is None else rot_interval(ins_orig[0], ins_orig[1], r, Ld)

    dlin = os.path.join(outdir, "design_linear.fa")
    open(dlin, "w").write(f">design_linear len={Ld}\n" + "\n".join(rot[i:i+60] for i in range(0, Ld, 60)) + "\n")

    mmi = os.path.join(outdir, "design_linear.mmi")
    bam = os.path.join(outdir, "design_aln.bam")
    if reads.lower().endswith(".bam"):
        sh(f"cp '{reads}' {bam}; samtools index {bam} 2>/dev/null")
    else:
        sh(f"minimap2 -d {mmi} {dlin} 2>/dev/null")
        sh(f"minimap2 -ax map-ont --MD --cs=long -t 4 {mmi} '{reads}' 2>/dev/null | samtools sort -@ 2 -o {bam} - 2>/dev/null")
        sh(f"samtools index {bam} 2>/dev/null")
    sh(f"samtools faidx {dlin} 2>/dev/null")
    sh(f"bcftools mpileup -f {dlin} -a AD,DP -q 10 -Q 10 {bam} 2>/dev/null | "
       f"bcftools call -mv -Oz -o {outdir}/variants.vcf.gz 2>/dev/null; bcftools index {outdir}/variants.vcf.gz 2>/dev/null")

    meas = sh(f"samtools consensus -a {bam} 2>/dev/null | awk '/^>/{{next}}{{print}}' | tr -d '\\n'").stdout.strip().upper()
    area_cov = sh(f"samtools depth -a {bam} 2>/dev/null | awk '{{s+=$3;n++}}END{{printf \"%.1f\",(n?s/n:0)}}'").stdout

    res = {"sample": sample, "design": os.path.basename(design_cfg["file"]),
           "design_len": Ld, "consensus_len": len(meas), "coverage": area_cov}

    if ins_ranges:
        ii, ilen, idiff = region_identity(rot, meas, ins_ranges)
        res["insert_identity"] = round(ii, 2); res["insert_len"] = ilen; res["insert_diff"] = idiff
        r0 = min(a for a, _ in ins_ranges); r1 = max(b for _, b in ins_ranges)
        res["insert_cov"] = float(sh(f"samtools depth -a -r 'design_linear:{r0+1}-{r1}' {bam} 2>/dev/null | "
                                     f"awk '{{s+=$3;n++}}END{{printf \"%.1f\",(n?s/n:0)}}'").stdout or 0)
        bi, bl = complement_identity(rot, meas, ins_ranges)
        res["backbone_identity"] = round(bi, 2); res["backbone_len"] = bl
    sm = difflib.SequenceMatcher(a=rot, b=meas, autojunk=False)
    res["overall_identity"] = round(sm.ratio() * 100, 2)

    thr = defaults["thr_cds"] if design_cfg.get("is_cds") else defaults["thr_promoter"]
    if ins_ranges and res.get("insert_cov", 0) < 3:
        verdict = "不可以使用，无插入片段(空载体/克隆失败)"
    elif ins_ranges:
        key2 = res["insert_identity"]
        verdict = f"{'可以使用' if key2 >= thr else '不可以使用'}，相似度在 {key2}%"
    else:
        key2 = res["overall_identity"]
        verdict = f"{'可以使用' if key2 >= thr else '不可以使用'}，相似度在 {key2}% (全长)"
    res["threshold"] = thr; res["verdict"] = verdict

    open(os.path.join(outdir, "consensus.txt"), "w").write(meas + "\n")
    if ins_ranges:
        make_diff_html(sample, rot, meas, ins_ranges, Ld, outdir)
    make_pileup_html(sample, outdir, dlin, Ld, ins_ranges or [(0, min(1200, Ld))],
                     bam, embedded=defaults["pileup_embedded"])
    if verbose:
        print(f"  {sample:16s} -> {verdict}  (ins {res.get('insert_identity','-')}%, "
              f"bb {res.get('backbone_identity','-')}%, cov {area_cov}x)")

    if not defaults["keep_intermediate"]:
        keep_for_viewer = not defaults["pileup_embedded"]
        doomed = ["design_linear.mmi", "variants.vcf.gz", "variants.vcf.gz.csi", "mm2.log"]
        if not keep_for_viewer:
            doomed += ["design_linear.fa", "design_linear.fa.fai", bam, bam + ".bai"]
        for f in doomed:
            p = f if os.path.isabs(f) else os.path.join(outdir, f)
            if os.path.exists(p):
                try: os.remove(p)
                except OSError: pass
        for pat in ("*.mmi", "*.vcf.gz", "*.vcf.gz.csi", "*.sam"):
            for f in glob.glob(os.path.join(outdir, pat)):
                try: os.remove(f)
                except OSError: pass
        if not keep_for_viewer:
            for f in glob.glob(os.path.join(outdir, "*.fai")):
                try: os.remove(f)
                except OSError: pass
    return res


# --------------------------- 主流程 ---------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", help="外部配置 .py (覆盖 CONFIG)")
    ap.add_argument("--sample", help="只跑指定样本")
    a = ap.parse_args()

    cfg = dict(CONFIG)
    if a.config:
        import importlib.util
        spec = importlib.util.spec_from_file_location("extcfg", a.config)
        m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
        cfg.update(getattr(m, "CONFIG", {}))

    defaults = {"thr_promoter": cfg["thr_promoter"], "thr_cds": cfg["thr_cds"],
                "pileup_embedded": cfg["pileup_embedded"], "keep_intermediate": cfg["keep_intermediate"]}

    workdir = resolve_workdir(cfg)
    os.makedirs(workdir, exist_ok=True)
    print(f"输出目录: {workdir}")

    # 从批次 zip 解压 reads 到临时目录(用完清理)
    tmp_reads = None
    search_root = None
    if cfg.get("batch_zip"):
        tmp_reads = os.path.join(workdir, ".tmp_reads")
        if os.path.isdir(tmp_reads): shutil.rmtree(tmp_reads, ignore_errors=True)
        print(f"解压批次数据: {os.path.basename(cfg['batch_zip'])} ...")
        extract_batch(cfg["batch_zip"], tmp_reads)
        sub = cfg.get("read_subdir") or ""
        search_root = os.path.join(tmp_reads, sub) if sub else tmp_reads
        if not os.path.isdir(search_root): search_root = tmp_reads

    try:
        design_cache = {}; results = []
        for s in cfg["samples"]:
            if a.sample and s["name"] != a.sample: continue
            print(f"处理 {s['name']} ...")
            reads = resolve_reads(s["reads"], search_root)
            if not os.path.exists(reads):
                print(f"  ! 找不到 reads: {s['reads']} -> {reads} (跳过)"); continue
            outdir = os.path.join(workdir, s["name"])
            results.append(process_sample(s["name"], cfg["designs"][s["design"]],
                                          reads, outdir, defaults, design_cache))
    finally:
        if tmp_reads and not cfg.get("keep_intermediate"):
            shutil.rmtree(tmp_reads, ignore_errors=True)

    def g(r, k, d="-"): return r.get(k, d)
    batch = os.path.basename(cfg.get("batch_zip", "") or "")
    md = f"# 质粒测序验证汇总\n\n批次: {batch}\n\n"
    md += f"判据: 实测共识 vs 设计序列; 插入区阈值 promoter {cfg['thr_promoter']}% / CDS {cfg['thr_cds']}%\n\n"
    md += "| 样本 | 归属设计 | 插入区 | 骨架 | 整体 | 覆盖 | 判定 |\n|---|---|---|---|---|---|---|\n"
    for r in results:
        md += (f"| {r['sample']} | {r['design']} | {g(r,'insert_identity')} | {g(r,'backbone_identity')} "
               f"| {g(r,'overall_identity')} | {r['coverage']}x | **{r['verdict']}** |\n")
    open(os.path.join(workdir, "验证汇总.md"), "w").write(md)
    tsv = "样本\t归属设计\t插入区一致率\t骨架一致率\t整体一致率\t覆盖\t判定\n"
    for r in results:
        tsv += (f"{r['sample']}\t{r['design']}\t{g(r,'insert_identity')}\t{g(r,'backbone_identity')}\t"
                f"{g(r,'overall_identity')}\t{r['coverage']}x\t{r['verdict']}\n")
    open(os.path.join(workdir, "验证汇总.tsv"), "w").write(tsv)
    for r in results:
        open(os.path.join(workdir, r["sample"], "判定.txt"), "w").write(
            f"{r['verdict']}\n归属设计: {r['design']}\n插入区一致率: {g(r,'insert_identity')}\n"
            f"骨架一致率: {g(r,'backbone_identity')}\n整体一致率: {g(r,'overall_identity')}\n"
            f"覆盖: {r['coverage']}x\n阈值: {r['threshold']}%\n")
    print(f"\n完成 {len(results)} 个样本 -> {workdir}/验证汇总.md")


if __name__ == "__main__":
    main()
