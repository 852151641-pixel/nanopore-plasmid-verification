#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""plasmid.py —— nanopore_alignment 的统一入口（子命令转发）。

    $P $D/plasmid.py <子命令> [参数...]

只做转发：等价于直接跑 scripts/<对应脚本>.py（各脚本自己解析参数）。

  plasmid.py list              列出全部子命令
  plasmid.py <子命令> --help    看该子命令的参数

两种写法都行（等价）：`plasmid.py recon ...` / `recon_from_company_bam.py ...`
"""
import os
import sys
import runpy
import ast

HERE = os.path.dirname(os.path.abspath(__file__))

# 子命令 -> (脚本文件, 一句话)
CMDS = {
    # 判定 / 比对 / 归属
    "align":        ("nanopore_alignment.py",         "设计图 vs reads 批量判定（路线 A）"),
    "recon":        ("recon_from_company_bam.py",     "公司 BAM 逐位反推实测全长"),
    "assign":       ("assign_samples_to_designs.py",  "样本 → 设计 归属识别"),
    # 注释 / .gb / 自检
    "bokeh":        ("extract_bokeh_annotations.py",  "公司图谱 html → 注释表 json"),
    "gb":           ("gb_from_assembly.py",           "出环状 .gb（公司注释 / --extra）"),
    "gbmap":        ("gb_from_design_map.py",         "出 .gb（有设计图，坐标系取设计图）"),
    "check":        ("gb_delivery_check.py",          "交付前自检 .gb"),
    "cds":          ("check_cds_integrity.py",        "CDS ORF 完整性（移码/提前终止）"),
    # 可视化 / IGV
    "igv":          ("igv_bundle.py",                 "IGV 可加载 bam 交付"),
    "diff":         ("read_diff_html.py",             "从 diff_insert.html 抽差异清单"),
    "gen-diff":     ("gen_diff_html.py",              "自包含线性差异图 HTML"),
    # 序列小工具
    "snapgene":     ("parse_snapgene.py",             ".dna → fasta + 元件表"),
    "linearize":    ("linearize_plasmid.py",          "按 motif 环形线性化"),
    "cs":           ("parse_cs.py",                   "PAF cs:Z: 解析/汇总"),
    # 结构 / 变异判读
    "deletion":     ("deletion_model_check.py",       "实测短了：单缺失模型定结构"),
    "probe":        ("elem_probe_cov.py",             "元件存在性 28-mer 探针"),
    "homopoly":     ("homopolymer_deviation_scan.py", "同聚物全库筛查（出基线）"),
    "homopoly-site": ("homopolymer_noise_profile.py", "同聚物单点定论（需 --site）"),
    "split":        ("split_reads_by_signature.py",   "一管两分子按签名拆分"),
    "contam":       ("contamination_check.py",        "转座还是测序污染：六条判据"),
    "span":         ("span_consensus.py",             "跨窗口 reads 重建共识"),
    "capture":      ("capture_assemble.py",           "脏文库从头拼接"),
    "identify":     ("identify_unknown_insert.py",    "无参考整支质粒鉴定"),
    # 自检 / 绘图 QA
    "qa-fig":       ("fig_text_overlap_qa.py",        "matplotlib 图注碰撞自检"),
    "docflags":     ("check_doc_flags.py",            "核对 SKILL.md 里的 --flag"),
}


def _list():
    print("用法: plasmid.py <子命令> [参数...]   （子命令参数: plasmid.py <子命令> --help）\n")
    w = max(len(k) for k in CMDS)
    for k, (script, desc) in CMDS.items():
        print("  %-*s  %s  → %s" % (w, k, desc, script))
    print("\n也可以直接跑 scripts/<脚本>.py（两种写法等价）。")


def main():
    argv = sys.argv[1:]
    if not argv or argv[0] in ("-h", "--help", "help", "list"):
        _list()
        return 0
    cmd = argv[0]
    if cmd not in CMDS:
        print("[plasmid.py] 未知子命令: %s\n" % cmd, file=sys.stderr)
        near = [k for k in CMDS if k.startswith(cmd[:3])]
        if near:
            print("  你是不是想用: %s" % ", ".join(near), file=sys.stderr)
        _list()
        return 2
    path = os.path.join(HERE, CMDS[cmd][0])
    if not os.path.exists(path):
        print("[plasmid.py] 找不到脚本: %s" % path, file=sys.stderr)
        return 2

    rest = argv[1:]
    # 位置参数式脚本（没用 argparse）没有 --help → 直接打它的 docstring
    if rest and rest[0] in ("-h", "--help"):
        src = open(path, encoding="utf-8").read()
        if "argparse" not in src:
            print(ast.get_docstring(ast.parse(src)) or "(该脚本没有 docstring)")
            print("\n[这是位置参数式脚本，按上面的用法直接给参数]")
            return 0

    sys.argv = [path] + rest
    runpy.run_path(path, run_name="__main__")
    return 0


if __name__ == "__main__":
    sys.exit(main() or 0)
