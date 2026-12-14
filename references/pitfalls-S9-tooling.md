# 工具与环境坑（conda / samtools / 坐标 / .gb 语法）

## 坐标映射（拼接 ↔ 设计图）

32. **`minimap2 <target> <query>` 的顺序**：`minimap2 -cx asm10 设计图.fa 拼接.fa` → PAF 里
    `qname`=拼接、`tname`=设计。`qstart/qend` 是拼接坐标，`tstart/tend` 是设计坐标，
    `strand` 是 query 相对 target 的方向。搞反整张表错位。
33. **`cg:Z:` 是 SAM 约定、参考=target**：`I` 消耗 query、`D` 消耗 target。
    **先拿一个已知锚点自证**（设计某元件前 30–35 nt 在拼接里 `find()`）再往下算。
34. **重复元件会让 k-mer 锚定崩溃**（双元载体常有两个 CaMV 35S → 偏移凭空跳 ±300 bp，
    落进跳变区的特征被静默丢弃）。→ 用 CIGAR 建表；建完**数一遍特征条数**与设计图对。
35. **一致率/差异清单只统计「比对块内」的设计位点**：缺口补齐处（块边界、环状接点）会报成假 SUB/DEL。
36. **比对块从设计图中途开始** → 旋转锚点用 30-mer 精确定位（`O.find(设计30mer)` 唯一命中），
    不要用「最后一段的偏移」平推。

## 环境

- `minimap2/samtools/bcftools` 在 `<conda_base>/bin`；`flye` 在 `envs/asm/bin`
  （用 flye 时两个目录都要进 PATH，否则 `flye-minimap2` 找不到）。
- **Biopython 脚本一律显式 `<conda_base>/bin/python3`**（`envs/asm` 的 python 没有 Bio）。
- biopython 1.87：`substitution_matrices` **不在顶层 `Bio`**（`from Bio import substitution_matrices`
  报 ImportError）→ `from Bio.Align import substitution_matrices`（`identify_unknown_insert.py` 已改）。
- `subprocess.run("samtools depth -a -r ref:1-100 x.bam")` 必须 `shell=True`，否则报
  `FileNotFoundError`（看起来像 samtools 没装）。
- **别在 terminal 用 `python3 -c` 内联或 heredoc** → 先 `write_file` 到 `/tmp/x.py` 再跑。
- `str(SeqRecord)` 返回的是摘要不是序列 → 必须 `str(SeqIO.read(p,'fasta').seq)`，
  并 `assert len(...) > 1000` 兜底（静默错误极难查）。
- `.dna` 扩展名不等于 SnapGene 格式（可能是别的脚本输出的 fasta 被改名）：
  `SeqIO.read(...,'snapgene')` 报 `Unexpected end of packet` → 改 `fasta` 读。
- 别在 python 里写脚本再回写生成：直接改文件。

## .gb 交付语法

- `/codon_start` 不能硬写 1：公司注释边界常不在密码子边界 → 在 0/1/2 三帧里找
  `translate()` 与 `/translation` 前 12 aa 对上的那帧，且自检前要减掉 codon_start。
- 负链跨原点 `CompoundLocation` 段序：`FeatureLocation(0, lo_end, strand=-1) +
  FeatureLocation(hi_start, L, strand=-1)`（0 起段在前），否则 extract 出错。
- `/note` `/label` 全用英文 ASCII（中文、`μ β ® ™` 都要洗）；交付前扫一遍
  `sum(ord(c)>127)` 必须为 0。
- 自写 note 改文本时别用单行正则（`/note=` 每个特征都有）→ 按行定位、整块替换。
- `data_file_division="SYN"` + `date` 要设，否则 LOCUS 行写 `UNK 01-JAN-1980`。
- `/translation` 里 SnapGene join CDS 的逗号要 `replace(",", "")`；删掉 SnapGene 专有 `/parts`。
- `record.annotations` 的 `molecule_type` 写 `'DNA'`（写 `'ds-DNA'` 会渲染进 LOCUS 行）。
