#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
parse_cs —— minimap2 PAF 里 `cs:Z:` 标签的解析与汇总（--cs=long 与 --cs=short 都吃）

为什么单独抽出来：
  手写 cs 解析几乎必踩三个坑（每个都让脚本崩一轮，报错信息还都不指向真正原因）：
    1) `cs:Z:` **不一定是 PAF 行的最后一列** —— 必须先按前缀挑，不能 `f[-1]`；
    2) `--cs=long` 的匹配是 `=ACGTacgt…`（逐碱基，**没有** `:N` 游程），
       只认 `:(\\d+)` 的解析器会一路 `bad cs char`；
    3) 取代是 `*ab`（a=参考 b=实测，两个都是小写），不是 `*a`；`+`/`-` 后面直接是碱基串，
       **没有** 结束冒号（`s.index(":", i)` 会抛 `substring not found`）。

API：
  paf_cs(line)            -> cs 串（去掉 `cs:Z:` 前缀）；取不到抛 ValueError
  parse_cs(cs)            -> [('=', 'ACGT'|int), ('*', ref, obs), ('+', 'acgt'), ('-', 'acgt')]
  summarize(cs)           -> {'match': n, 'sub': n, 'ins': n, 'del': n}   # ins/del 是碱基数不是事件数
  walk(cs, t0=0, q0=0)    -> yield (kind, tpos, qpos, payload)

坐标口径（重要）：
  · t 坐标（target/参考）**永远**从 tstart 递增 —— 可以直接当参考坐标用。
  · q 坐标只在 `strand == '+'` 的 block 上直接可用；`-` 链 block 的 cs 是**从 qend 往回**走的，
    要换算先按 `q0 = qend` 往回减，别直接套 qstart。
  · `cs` 的长度守恒：`match + sub + ins` 消耗 query，`match + sub + del` 消耗 target。

CLI（复核某批次的 indel 结构时直接跑）：
  python3 parse_cs.py sample.paf            # 逐 block 打汇总
  python3 parse_cs.py sample.paf --detail   # 再打每条 INDEL/SUB 的位置与前 60 bp
"""
import sys
import re

TOK = re.compile(r":(\d+)|=([ACGTNacgtn]+)|\*([A-Za-z])([A-Za-z])|\+([acgtn]+)|-([acgtn]+)")


def paf_cs(line):
    """从一行 PAF 里取 cs 串；没有 cs 标签时抛 ValueError（提示要加 -c 或 --cs=long）。"""
    for f in line.rstrip("\n").split("\t"):
        if f.startswith("cs:Z:"):
            return f[5:]
    raise ValueError("PAF 行里没有 cs:Z: 标签 —— minimap2 需要 -c 或 --cs=long")


def parse_cs(cs):
    """cs -> token 列表。'=' 的 payload：long 形式是碱基串，short 形式是匹配长度 int。"""
    if cs.startswith("cs:Z:"):
        cs = cs[5:]
    out = []
    for m in TOK.finditer(cs):
        if m.group(1):
            out.append(("=", int(m.group(1))))          # --cs=short 的 :N 游程
        elif m.group(2):
            out.append(("=", m.group(2)))               # --cs=long 的逐碱基匹配
        elif m.group(3):
            out.append(("*", m.group(3), m.group(4)))   # 取代：参考碱基, 实测碱基
        elif m.group(5):
            out.append(("+", m.group(5)))               # 插入（消耗 query）
        elif m.group(6):
            out.append(("-", m.group(6)))               # 缺失（消耗 target）
    return out


def _mlen(p):
    return len(p) if isinstance(p, str) else p


def summarize(cs):
    """match/sub/ins/del 计数。判「净缺失是不是 3 的倍数」必须把 ins 和 del 都算上（坑 43）。"""
    d = {"match": 0, "sub": 0, "ins": 0, "del": 0}
    for op in parse_cs(cs):
        k = op[0]
        if k == "=":
            d["match"] += _mlen(op[1])
        elif k == "*":
            d["sub"] += 1
        elif k == "+":
            d["ins"] += len(op[1])
        else:
            d["del"] += len(op[1])
    return d


def walk(cs, t0=0, q0=0):
    """逐事件产出 (kind, tpos, qpos, payload)。tpos/qpos 是事件发生处的 0-based 坐标。
    '+'/'-' 的 tpos 是插入/缺失的前一位（即「插在 t{tpos} 之后」），与 minimap2 cs 语义一致。"""
    t, q = t0, q0
    for op in parse_cs(cs):
        k = op[0]
        if k == "=":
            n = _mlen(op[1])
            yield ("=", t, q, n)
            t += n
            q += n
        elif k == "*":
            yield ("*", t, q, (op[1], op[2]))
            t += 1
            q += 1
        elif k == "+":
            yield ("+", t, q, op[1])
            q += len(op[1])
        else:
            yield ("-", t, q, op[1])
            t += len(op[1])


def _main(argv):
    if not argv:
        print(__doc__)
        return 2
    detail = "--detail" in argv
    path = [a for a in argv if not a.startswith("--")][0]
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.split("\t")
            if len(f) < 12:
                continue
            try:
                cs = paf_cs(line)
            except ValueError as e:
                print("!! %s: %s" % (f[0][:24], e))
                continue
            s = summarize(cs)
            ident = s["match"] / max(1, s["match"] + s["sub"] + s["ins"] + s["del"]) * 100
            print("q %s:%s-%s (%s) -> t %s:%s-%s  nmatch=%s alnlen=%s | match=%d sub=%d ins=%d del=%d ident=%.2f%%"
                  % (f[0][:24], f[2], f[3], f[4], f[5][:24], f[7], f[8], f[9], f[10],
                     s["match"], s["sub"], s["ins"], s["del"], ident))
            if detail:
                for kind, tpos, qpos, pay in walk(cs, int(f[7]), int(f[2])):
                    if kind == "=":
                        continue
                    if kind == "*":
                        print("     SUB t%d %s->%s (q%d)" % (tpos + 1, pay[0], pay[1], qpos + 1))
                    elif kind == "+":
                        print("     INS after t%d q%d..%d len=%d 5'=%s"
                              % (tpos, qpos + 1, qpos + len(pay), len(pay), pay[:60]))
                    else:
                        print("     DEL t%d..%d len=%d 5'=%s"
                              % (tpos + 1, tpos + len(pay), len(pay), pay[:60]))
    return 0


if __name__ == "__main__":
    sys.exit(_main(sys.argv[1:]))
