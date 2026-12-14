#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""identify_unknown_insert —— 无设计图/无公司注释时，从序列自身鉴定整支质粒

配方来自 2026-12 TSM<batch-id> 实证（SKILL.md 坑 137–143，
细节见 references/no-design-no-annotation-identification.md）。

做四件事（都可单独开关）：
  1. 六框 ORF 扫描（报长度 / 是否 0 内部终止 / 起始密码子）
  2. 载体 motif 面板扫描（pGEX / pUC-pMB1 / pET / 双元载体 / 常见引物位点，双链）
  3. 限制酶位点唯一命中表（避免在 /note 里写不存在的位点）
  4. 可选：把最长 ORF 的蛋白发 EBI BLASTp（UniProtKB），并可与 UniProt 参考蛋白做 pairwise

用法:
  python3 identify_unknown_insert.py --fa /tmp/recon/R2-3.fa
  python3 identify_unknown_insert.py --fa x.fa --orf 2-2572 --blast
  python3 identify_unknown_insert.py --fa x.fa --blast --uniprot Q9LIE5 --uniprot O04499

注意:
  * Biopython 脚本用 base 的 python3（不要 export envs/asm/bin 到 PATH 前面，见坑 74/113）
  * EBI 的 REST 会偶发 Errno 101，每次请求都 retry（本脚本已内置）
  * 只输出候选证据；写进 .gb 的 label 必须"翻译 + motif + 位点"三层都对得上（坑 142）
"""
import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

from Bio import Align, SeqIO
from Bio.Align import substitution_matrices   # biopython>=1.80: 不在顶层 Bio 下
from Bio.Seq import Seq

# ---------------------------------------------------------------- 序列

def load(path):
    rec = next(SeqIO.parse(path, "fasta"))
    return str(rec.seq).upper()


# ---------------------------------------------------------------- 1. ORF

def orfs(seq, min_aa=80, both=True):
    """返回 [(frame, start1, end1, aa_len, pep, start_codon, internal_stops)]。"""
    out = []
    strands = [(1, seq)] + ([(-1, str(Seq(seq).reverse_complement()))] if both else [])
    L = len(seq)
    for strand, ss in strands:
        for fr in range(3):
            i, start, cod0 = fr, None, None
            while i + 3 <= len(ss):
                cod = ss[i:i + 3]
                if start is None and cod in ("ATG", "GTG", "TTG"):
                    start, cod0 = i, cod
                elif start is not None and cod in ("TAA", "TAG", "TGA"):
                    ncod = (i + 3 - start) // 3
                    if ncod - 1 >= min_aa:
                        pep = str(Seq(ss[start:i + 3]).translate())
                        if strand == 1:
                            a, b = start + 1, i + 3
                        else:
                            a, b = L - (i + 3) + 1, L - start
                        out.append((fr + 1, a, b, len(pep) - 1, pep, cod0,
                                    pep[:-1].count("*"), strand))
                    start, cod0 = None, None
                i += 3
    return sorted(out, key=lambda x: -x[3])


# ---------------------------------------------------------------- 2. motif

# 每条：name -> (motif, 备注)。短于 12 bp 的不参与判定（假阳性太多）。
MOTIFS = {
    # ---- pGEX / GST 系
    "tac_promoter": ("TTGACAATTAATCATCGGCTCGTATAATGTGTGGA", "pGEX/pET 常用 tac 启动子 + lacO"),
    "GST_ATG": ("ATGTCCCCTATACTAGGTTATTGGAAAATTAAGGGCCTTGTGCAACCCACTCGACTTCTTTTGGAATATCTTGAAGAAAAATATGAAGAGCATTTGTATGAGCGCGATGAAGGTGATAAATGGCGAAACAAAAAGTTTGAATTGGGTTTGGAGTTTCCCAATCTTCCTTATTATATTGATGGTGATGTTAAGTTAACACAGTCTATGGCCATCATACGTTATATAGCTGACAAGCACAACATGTTGGGTGGTTGTCCAAAAGAGCGTGCAGAGATTTCAATGCTTGAAGGAGCGGTTTTGGATATTAGATACGGTGTTTCGAGAATTGCATATAGTAAAGACTTTGAAACTCTCAAAGTTGATTTTCTTAGCAAGCTACCTGAAATGCTGAAAATGTTCGAAGATCGTTTATGTCATAAAACATATTTAAATGGTGATCATGTAACCCATCCTGACTTCATGTTGTATGACGCTCTTGATGTTGTTTTATACATGGACCCAATGTGCCTGGATGCGTTCCCAAAATTAGTTTGTTTTAAAAAACGTATTGAAGCTATCCCACAAATTGATAAGTACTTGAAATCCAGCAAGTATATAGCATGGCCTTTGCAGGGCTGGCAAGCCACGTTTGGTGGTGGCGACCATCCTCCAAAATCGGATCTGGTTCCGCGTGGATCCCCAGGAATTCCCGGGTCGACTCGAGCGGCCGCTCGAGCACCACCACCACCACCACTGA", "pGEX-6P-1 的 GST+MCS 段（含 PreScission）"),
    "M13_F": ("GTAAAACGACGGCCAGT", "M13 forward (-20)"),
    "M13_R": ("CAGGAAACAGCTATGAC", "M13 reverse"),
    "T7": ("TAATACGACTCACTATAGG", "T7 promoter / primer"),
    "SP6": ("ATTTAGGTGACACTATAG", "SP6 promoter"),
    "T3": ("AATTAACCCTCACTAAAGGG", "T3 promoter"),
    "lacO": ("AATTGTGAGCGGATAACAATT", "lac operator"),
    "lac_prom": ("TTTACACTTTATGCTTCCGGCTCG", "lac promoter"),
    "lacZalpha": ("ATGACCATGATTACGGATTCACTGGCCGTCGTTTTACAACGTCGTGACTGGGAAAACCCTGGCGTTACCCAACTTAATCGCCTTGCAGCACATCCCCCTTTCGCCAGCTGGCGTAATAGCGAAGAGGCCCGCACCGATCGCCCTTCCCAACAGTTGCGCAGCCTGAATGGCGAATGGCG", "lacZ alpha 起始段"),
    # ---- 复制子 / 抗性
    "ColE1_RNAII": ("TTGAGATCCTTTTTTTCTGCGCGTAATCTGCTGCTTGCAA", "pMB1/ColE1 ori 前导段"),
    "p15A_ori": ("TTCTGCGCGTAATCTGCTGCTTGC", "p15A 类 ori（与 ColE1 部分共享，谨慎）"),
    "bla_ATG": ("ATGAGTATTCAACATTTCCGTGTCGCC", "TEM-1 bla (AmpR)"),
    "nptII_ATG": ("ATGATTGAACAAGATGGATTGCACGCAGG", "nptII / KanR"),
    "hyg_ATG": ("ATGTATGGAGCAGCAGATG", "hygromycin"),
    # ---- 双元载体 / 植物表达
    "RB_core": ("TGGCAGGATATATTGTGGTGTAA", "T-DNA 右边界核心"),
    "LB_core": ("TGGCAGGATATATACCGTTGTAATT", "T-DNA 左边界核心"),
    "35S_core": ("GCTCCTACAAATGCCATCA", "CaMV 35S"),
    "NOS_T": ("GATCGTTCAAACATTTGGCA", "NOS terminator"),
    "pVS1_repA": ("ATGGCGATGTGTAACAAGAG", "pVS1 RepA"),
    "trfA": ("ATGAATCCGTTTTTGCACCG", "RK2/pRK2 trfA"),
    # ---- 常用克隆位点侧翼
    "attB1": ("ACAAGTTTGTACAAAAAAGCAGGCT", "Gateway attB1"),
    "attB2": ("ACCCAGCTTTCTTGTACAAAGTGGT", "Gateway attB2"),
}

RESTRICTION = {
    "EcoRI": "GAATTC", "BamHI": "GGATCC", "HindIII": "AAGCTT", "XhoI": "CTCGAG",
    "SalI": "GTCGAC", "NotI": "GCGGCCGC", "XbaI": "TCTAGA", "SpeI": "ACTAGT",
    "NheI": "GCTAGC", "KpnI": "GGTACC", "SacI": "GAGCTC", "SmaI": "CCCGGG",
    "ApaI": "GGGCCC", "AgeI": "ACCGGT", "MluI": "ACGCGT", "PstI": "CTGCAG",
    "BglII": "AGATCT", "NcoI": "CCATGG", "NdeI": "CATATG", "StuI": "AGGCCT",
}


def scan_motifs(seq):
    rc = str(Seq(seq).reverse_complement())
    L = len(seq)
    rows = []
    for name, (m, note) in MOTIFS.items():
        if len(m) < 12:
            continue
        plus = [i + 1 for i in range(L) if seq.startswith(m, i)]
        minus = [L - i for i in range(L) if rc.startswith(m, i)]
        rows.append((name, len(m), plus[:5], minus[:5], note))
    return rows


def scan_sites(seq):
    rc = str(Seq(seq).reverse_complement())
    rows = []
    for name, site in RESTRICTION.items():
        n = seq.count(site) + rc.count(site)
        pos = [i + 1 for i in range(len(seq)) if seq.startswith(site, i)]
        rows.append((name, site, n, pos[:4]))
    return rows


# ---------------------------------------------------------------- 4. EBI BLAST

BASE = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"


def _get(url, timeout=45, tries=6):
    last = None
    for t in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=timeout).read().decode()
        except Exception as e:          # noqa: BLE001 - 网络抖动一律重试
            last = e
            time.sleep(3 + 2 * t)
    raise RuntimeError("GET failed: %s (%s)" % (url, last))


def ebi_blastp(pep, email="wllh@163.com", database="uniprotkb", exp="1e-3",
               poll=20, max_wait=1500):
    params = {
        "email": email, "program": "blastp", "stype": "protein",
        "database": database, "sequence": pep, "exp": exp,
        "alignments": "10", "scores": "10",
    }
    job = None
    for t in range(4):
        try:
            req = urllib.request.Request(BASE + "/run",
                                         data=urllib.parse.urlencode(params).encode())
            job = urllib.request.urlopen(req, timeout=60).read().decode().strip()
            break
        except urllib.error.HTTPError as e:
            print("  submit HTTP %s: %s" % (e.code, e.read().decode()[:300]))
            return None
        except Exception as e:          # noqa: BLE001
            print("  submit retry %d: %s" % (t, e))
            time.sleep(5)
    if not job:
        return None
    print("  job:", job, flush=True)
    waited = 0
    while waited < max_wait:
        time.sleep(poll)
        waited += poll
        try:
            st = _get(BASE + "/status/" + job).strip()
        except RuntimeError as e:
            print("  status retry:", e)
            continue
        if st in ("FINISHED", "ERROR", "FAILURE", "NOT_FOUND"):
            print("  status:", st, "after %ds" % waited)
            break
        if waited % 120 == 0:
            print("  ... %ds %s" % (waited, st), flush=True)
    if st != "FINISHED":
        return None
    return _get(BASE + "/result/" + job + "/out", timeout=90)


def blast_summary(txt, top=8):
    """从纯文本 BLAST out 里抽命中表 + 第一个 HSP 的四行。"""
    lines = txt.splitlines()
    hits = []
    grab = False
    for i, l in enumerate(lines):
        if "Sequences producing significant alignments" in l:
            grab = True
            continue
        if grab:
            if not l.strip():
                continue
            if l.startswith(">") or l.strip().startswith("Query="):
                grab = False
                continue
            hits.append(l.strip())
            if len(hits) >= top:
                grab = False
    return hits


def fetch_uniprot(acc):
    url = "https://rest.uniprot.org/uniprotkb/%s.fasta" % acc
    txt = _get(url, timeout=60)
    return str(next(SeqIO.parse(__import__("io").StringIO(txt), "fasta")).seq)


def pairwise(ours, other):
    al = Align.PairwiseAligner()
    al.mode = "local"
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -11
    al.extend_gap_score = -1
    a = al.align(ours, other)[0]
    ident = sum(1 for x, y in zip(*a) if x == y and x != "-")
    return dict(score=a.score, q=(a.aligned[0][0][0] + 1, a.aligned[0][-1][1]),
                t=(a.aligned[1][0][0] + 1, a.aligned[1][-1][1]),
                identity=ident, aln_len=a.length, pct=100.0 * ident / a.length)


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fa", required=True, help="实测全长 fasta（recon_from_company_bam.py 输出）")
    ap.add_argument("--orf", default=None, help="指定要报的 ORF，如 2-2572（1-based 含端点）")
    ap.add_argument("--min-aa", type=int, default=80)
    ap.add_argument("--blast", action="store_true", help="把最长/指定的 ORF 发 EBI BLASTp")
    ap.add_argument("--email", default="wllh@163.com")
    ap.add_argument("--uniprot", action="append", default=[],
                    help="UniProt accession，做 pairwise（可多次）")
    ap.add_argument("--json", default=None, help="把 ORF/motif 结果落成 json")
    a = ap.parse_args()

    seq = load(a.fa)
    print("== %s  %d bp  GC %.1f%% ==" % (os.path.basename(a.fa), len(seq),
                                          100.0 * (seq.count("G") + seq.count("C")) / len(seq)))

    res = orfs(seq, min_aa=a.min_aa)
    print("\n-- ORFs >= %d aa  (strand/start-1/end/aa/startcodon/stops) --" % a.min_aa)
    for fr, s1, e1, aa, pep, cod, stops, strand in res[:12]:
        print("  %s  %6d-%-6d %4d aa  %s  stops=%d  %s..." %
              ("+" if strand == 1 else "-", s1, e1, aa, cod, stops, pep[:34]))

    target = None
    if a.orf:
        s1, e1 = [int(x) for x in a.orf.split("-")]
        target = str(Seq(seq[s1 - 1:e1]).translate())
        if target.endswith("*"):
            target = target[:-1]
        print("\n-- 指定 ORF %d-%d: %d aa, internal stops=%d --"
              % (s1, e1, len(target), target[:-1].count("*") if target else 0))
    elif res:
        target = res[0][4][:-1]

    print("\n-- motif panel (1-based; + / - strand) --")
    for name, mlen, plus, minus, note in scan_motifs(seq):
        mark = "" if (plus or minus) else "   (miss)"
        print("  %-14s %3d bp  + %-14s - %-14s %s%s" % (name, mlen, plus[:3], minus[:3], note, mark))

    print("\n-- restriction sites (total occurrences on both strands) --")
    present = [(n, s, c, p) for n, s, c, p in scan_sites(seq) if c]
    absent = [n for n, s, c, p in scan_sites(seq) if not c]
    for n, s, c, p in sorted(present, key=lambda x: x[2]):
        print("  %-9s %-8s x%d  %s" % (n, s, c, p))
    print("  absent:", ", ".join(absent) if absent else "-")
    print("  !! note 里不要写 absent 里的位点（坑 142 的实证：SacI/KpnI/SpeI 都不存在）")

    if a.json:
        json.dump({"len": len(seq),
                   "orfs": [dict(strand=x[7], start=x[1], end=x[2], aa=x[3],
                                 start_codon=x[5], internal_stops=x[6]) for x in res],
                   "motifs": [dict(name=n, plus=p, minus=m) for n, _, p, m, _ in scan_motifs(seq)]},
                  open(a.json, "w"), indent=1)

    if a.blast and target:
        print("\n-- EBI BLASTp (uniprotkb), query %d aa --" % len(target))
        txt = ebi_blastp(target, email=a.email)
        if txt:
            out = os.path.join("/tmp", "blast_%s.txt" % os.path.basename(a.fa).split(".")[0])
            open(out, "w").write(txt)
            for l in blast_summary(txt):
                print("  " + l)
            print("  (完整 out -> %s)" % out)
        else:
            print("  BLAST 未完成/失败；job 可继续轮询")

    for acc in a.uniprot:
        if not target:
            break
        try:
            other = fetch_uniprot(acc)
        except Exception as e:          # noqa: BLE001
            print("  %s fetch failed: %s" % (acc, e))
            continue
        r = pairwise(target, other)
        print("  vs %s (%d aa): identity %d/%d = %.1f%%  query %d-%d  target %d-%d"
              % (acc, len(other), r["identity"], r["aln_len"], r["pct"],
                 r["q"][0], r["q"][1], r["t"][0], r["t"][1]))
    print("\n写进 .gb 的原则：翻译 + motif + 位点三层都对得上才给 label；否则 misc_feature + note 标推定（坑 142）")


if __name__ == "__main__":
    sys.exit(main())
