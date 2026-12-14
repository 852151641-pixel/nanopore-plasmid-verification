#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""check_doc_flags.py —— 核对 SKILL.md 里的命令行参数是否真实存在于对应脚本。

背景（坑 168）：SKILL.md 里的脚本说明可能与真实 CLI 脱节（曾写过 `--profile` /
`--compare-bam` / `--check-ab1` 三个参数，全目录 grep 为零）。改完文档或脚本后跑一遍。

用法:
    python3 check_doc_flags.py [skill_dir]        # 默认 = 本脚本所在 skill

若命令写成 `plasmid.py <子命令> ...`，会自动查 plasmid.CMDS 映射到真实脚本再核对参数。
退出码: 0 = 全部参数都能在 add_argument 里找到; 1 = 有未知参数 / 脚本不存在
"""
import os
import re
import sys

D = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SD = os.path.join(D, "scripts")
SK = os.path.join(D, "SKILL.md")
text = open(SK, encoding="utf-8").read()
lines = text.splitlines()

# 收集形如 `<脚本>.py ...flags...` 的命令行（含 \\ 续行）
cmds, i = [], 0
while i < len(lines):
    l = lines[i]
    if ".py" in l and ("$D/" in l or "scripts/" in l or "./" in l):
        joined, j = l, i
        while joined.rstrip().endswith("\\") and j + 1 < len(lines):
            j += 1
            joined = joined.rstrip()[:-1] + " " + lines[j].strip()
        cmds.append(joined)
        i = j + 1
    else:
        i += 1

PLACEHOLDER = ("xxx.py", "xxx.md", "x.py", "myconf.py")

# 子命令入口 plasmid.py 的映射（缺失就只做原名核对）
try:
    sys.dont_write_bytecode = True          # 别往 scripts/ 里再落 __pycache__
    sys.path.insert(0, SD)
    import plasmid as _pl
    CMDS = _pl.CMDS
except Exception:
    CMDS = {}

bad_total = 0
for c in cmds:
    m = re.search(r"([\w\-]+\b\.py)", c)
    if not m:
        continue
    script = m.group(1)
    if any(p in script for p in PLACEHOLDER):
        continue
    if script == "plasmid.py":
        sub_m = re.match(r"\s+([\w-]+)", c[m.end():])
        if not sub_m or sub_m.group(1) not in CMDS:
            # 散文里的占位写法（plasmid.py <子命令>）不算命令 → 只有真命令行才报
            if "$D/plasmid.py" in c and sub_m:
                print("BUG plasmid.py 未知子命令: %s" % sub_m.group(1))
                bad_total += 1
            continue
        sub = sub_m.group(1)
        script = CMDS[sub][0]
    p = os.path.join(SD, script)
    if not os.path.exists(p):
        print("!! 脚本不存在: %s" % script)
        bad_total += 1
        continue
    src = open(p, encoding="utf-8").read()
    longs = set(re.findall(r'add_argument\(\s*["\'](--[\w-]+)["\']', src))
    shorts = set(re.findall(r'add_argument\(\s*["\'](-[a-zA-Z])["\']', src))
    used = set(re.findall(r"(--[a-zA-Z][\w-]*)", c))
    used_short = set(re.findall(r"(?<![\w-])(-[a-zA-Z])(?=\s)", c))
    bad = sorted(f for f in used if f not in longs)
    bad_s = sorted(f for f in used_short if f not in shorts)
    if bad or bad_s:
        bad_total += len(bad) + len(bad_s)
        print("BUG %-30s 未知长参 %s  未知短参 %s" % (script, bad or "-", bad_s or "-"))
    else:
        print("OK  %-30s" % script)

# 顺手核对引用文件是否存在（scripts/ 或 references/ 任一）
names = set()
for sub in ("scripts", "references"):
    d = os.path.join(D, sub)
    if os.path.isdir(d):
        names |= set(os.listdir(d))
missing = []
for f in set(re.findall(r"([\w\-\u4e00-\u9fff]+\.(?:py|md))", text)):
    if f in PLACEHOLDER or f.endswith(".md") and f in ("SKILL.md", "验证汇总.md"):
        continue
    if f in names:
        continue
    if f.endswith(".py") or f.endswith(".md"):
        missing.append(f)
if missing:
    print("\n引用的文件不存在: %s" % sorted(missing))
    bad_total += len(missing)

print("\n%d 处问题" % bad_total)
sys.exit(1 if bad_total else 0)
