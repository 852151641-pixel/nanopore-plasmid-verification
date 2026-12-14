#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""从本流水线生成的 viewer/diff_insert.html 抽出差异清单(供报告 / 复核)。

用法:
    python3 read_diff_html.py <批次>analysis/<样本>/viewer/diff_insert.html [...]

输出每条差异: 类型(SUB/DEL/INS) + 参考坐标(1-based, 设计序列第1位=1) + ref碱基 -> 实测碱基。
报告里直接引用这个, 不要靠截图 / 肉眼看 HTML。

注: 该 HTML 内嵌 `const D = {...}`, 其中 refpos / insertStart 是 **0-based 设计坐标**
    (insertStart=2009 对应 1-based 2010, 已验证); 本脚本已 +1 换算成 1-based 输出。
"""
import sys, json


def load(path):
    t = open(path, encoding="utf8").read()
    i = t.find("const D = ")
    if i < 0:
        raise SystemExit(f"{path}: 没找到 'const D = ' —— 确认是本流水线生成的 diff_insert.html")
    obj, _ = json.JSONDecoder().raw_decode(t, i + len("const D = "))
    return obj


def diff_events(d):
    """键: insert(参考碱基表) / query(实测碱基表, '-'=缺失) / refpos(0-based, None=插入)"""
    refseq, qry, refpos = d.get("insert", []), d.get("query", []), d.get("refpos", [])
    out = []
    for r, q, rp in zip(refseq, qry, refpos):
        if rp is None or r == "-":
            out.append(("INS", rp, "", q if q not in ("-", None) else ""))
        elif q is None or q == "-":
            out.append(("DEL", rp, r, ""))
        elif r != q:
            out.append(("SUB", rp, r, q))
    return out


def main(paths):
    for path in paths:
        d = load(path)
        st = d.get("stats", {})
        print(f"== {d.get('sample')}  ({path})")
        print(f"   插入区 {d.get('insertStart')}-{d.get('insertEnd')} (0-based) | "
              f"质粒 {d.get('plasmidLen')} bp | 一致率 {st.get('ident')}% | "
              f"sub {st.get('sub')} / del {st.get('del')} / ins {st.get('ins')} / len {st.get('len')}")
        ev = diff_events(d)
        if not ev:
            print("   与设计逐位全同, 0 差异")
        for kind, rp, r, q in ev:
            pos = "+" if rp in (None, "-") else rp + 1
            print(f"   {kind}  设计@{pos}  {r or '-'} -> {q or '-'}   (1-based, SnapGene 坐标)")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    main(sys.argv[1:])
