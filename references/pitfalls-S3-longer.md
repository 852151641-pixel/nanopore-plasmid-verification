# 实测长了：插入 / 串联重复 / 外源片段

先做：锚点夹出插入段 → 模型纯旋转断言 → 插入身份比对质粒库。

37. **长度暴涨先查「设计段是否分段对齐」**：PAF 只给两三段 block 且某段整段没 block
    （常正是插入 CDS）→ "该段被替换"而非"该段突变"。再用 **30-mer 扫描**定性：
    该段切 30-mer 在拼接正反链上找，**命中 0** = 彻底缺失，不是排在别处。
38. **外源片段要给可核对的基因清单**（别写"未知插入"）：① 公司 bokeh 注释 ② 自扫 ORF（6 框 ≥250 aa）
    ③ 两者坐标是否吻合。陷阱：`SimpleLocation(start,end)` 不传 `strand` 一律按 +1 → CDS 全乱码。
    自检：正确 strand 下每个细菌基因应 0 内部终止、长度与注释一致；边界常与密码子差 1 nt → ±1 帧扫。
39. **反向链 ORF 坐标回算**：`out = (块起始 + 块长) - rev_coord`；用"相邻基因首尾相接、每个 0 终止"当断言。
40. **「插进去了什么」要落到蛋白层面**（融合蛋白同前 N aa、提前终止位点、应长多少 aa）；
    同时提醒 T-DNA 因此变长多少。
108. **逐位多数投票会继承参考的 indel**：参考在某同聚物多一个碱基时"有"的票数天然等于覆盖深度，永远赢。
    做法：对重建序列每条 **≥6 bp 同聚物/短串联**，左右各 12–15 bp 唯一锚点扫 reads 数长度分布；
    众数 ≠ 重建长度 → 以 reads 众数为准，`.gb` 加 `misc_feature` 标出，报告写"重建盲点"
    （**与"质粒有突变"分开写**）。
109. **「只比设计多出一段」的定案 = 锚点取插入 + 模型纯旋转断言**：
    ① 设计插入位点两侧各 40 bp 唯一锚点在实测里 `find()`，两锚点之间 = 候选插入；
    ② `model = design[:a] + insert + design[b:]`；
    ③ `len(model)==len(obs) and (model in obs+obs or rc(model) in obs+obs)` → 纯旋转 = 0 差异。
    **别用 PAF block 边界读结构**（minimap2 会把"插入 + 相邻 MCS 残段"切成 SUB/INS 混排 → 看着像点突变）。
    插入身份：拿插入序列 `minimap2 -c --cs=long -x asm20` 打自己的设计图库；
    再拿另一个设计的引物位点核对读框。
110. **同一分子的多管在公司参考里可能是「反向链 + 旋转」**，不是纯反向互补。
    判据：`x in (y+y)` 与 `rc(x) in (y+y)` **都试**，偏移用 `(y+y).find(x)`（别写 for 循环）。
    每管出各自 .gb，注释对齐各自公司图谱，`COMMENT` 写清坐标关系。
    **跨管比较永远用序列，不用坐标。**
111. **跨链映射注释时 `sframe` 取反**（`strand = -sframe`）；忘了 → `/translation` 变乱码且 GenBank 不报错。
    交付前自检：`f.extract(seq)` → 按 `codon_start` 切 → `translate()` == `/translation` 且 0 内部终止；
    逐元件表落成 `元件核对.tsv`（坐标/链/长度/aa/终止）。
112. **`--cs=long` 解析**：`cs:Z:` 不一定是最后一列（按 `startswith("cs:Z:")` 取）；
    token 只有 `=ACGT…` / `*ab` / `+acgt` / `-acgt`（`:N` 游程是 `--cs=short`）。
    现成解析器：`scripts/parse_cs.py`（`paf_cs/parse_cs/summarize/walk`）。
113. `flye -o <dir>` **不会自动建父目录** → 先 `os.makedirs(parent, exist_ok=True)`。
    Biopython 脚本显式写 `<conda_base>/bin/python3`。
