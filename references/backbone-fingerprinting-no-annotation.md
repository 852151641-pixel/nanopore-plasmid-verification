# 没有设计图、没有公司图谱 html 时，怎么认骨架 + 怎么定插入身份

适用：批次 zip 里只有 `成功/*.fastq` + `*.sort.bam` + Sanger `.seq/.ab1`，**既无设计图也无
`*_全质粒图谱.html`**。recon 出全长之后，注释只能从序列自己身上取。按下面三层证据做，
不要凭记忆写"这应该是 pGEX 载体"。

## 第一层：用 motif 表做骨架指纹（秒级，先跑这个）

把全长序列正反链都扫一遍，命中即为骨架身份的直接证据。本库由 2026-12 两批实测标定：

```python
MOTIFS = {
  # pGEX 系列（GST 融合表达）
  "tac_prom":    "TTGACAATTAATCATCGGCTCGTATAATGTGTGGA",   # tac promoter + lacO
  "GST_aa":      "MSPILGYWKIK",                          # 蛋白层，pGEX-6P-1 GST 起点
  "PreScission": "LEVLFQGP",                             # pGEX-6P 的 HRV3C 位点
  # pUC / pMB1 系列
  "M13_F":       "GTAAAACGACGGCCAGT",
  "M13_R":       "CAGGAAACAGCTATGAC",
  "lac_prom":    "TTTACACTTTATGCTTCCGGCTCG",
  "lacO":        "AATTGTGAGCGGATAACAATT",
  "lacZ_a":      "ATGACCATGATTACGCCAAGC",                 # 或蛋白 MTMITDSLAVVLQRRDWEN
  "pMB1_RNAII":  "TTGAGATCCTTTTTTTCTGCGCGTAATCTGCTGCTTGCAA",
  "bla_start":   "ATGAGTATTCAACATTTCCGTGTCGCC",           # 蛋白 MSIQHFRVALIPFFAAFCLPVFAHPETLVK
  # pACYC / p15A 系列
  "p15A_ori":    "TTCTGCGCGTAATCTGCTGCTTGC",
  "CAT_motif":   "HHAVCDG",                              # 蛋白层，CAT 活性中心
  # 常用选择标记 / 双元载体
  "nptII":       "ATGATTGAACAAGATGGATTGCACGCAGG",
  "RB_core":     "TGGCAGGATATATTGTGGTGTAA",
  "LB_core":     "TGGCAGGATATATACCGTTGTAATT",
}
```

已知容易读出来的两个"载体常数"（直接当断言用）：

- **pGEX-6P 型**：`…(tac)…ATG GST(218 aa)…SDLEVLFQGP + LGSGL…`，GST 后面**没有终止密码子**，
  一路读进 PreScission 接头才算对。表达盒后面接 bla / pMB1 ori / lacI（GTG 起始，360 aa）/ lacZα / M13 位点。
- **pACYC184 / p15A 型**：`IS1 残余 – p15A ori(913 bp) – cat(互补链, 219 aa, MEKKITGYTT… HHAVCDG)`；
  pACYC184 的 `pSC101 fragment + tetA` 段常被换掉。

**注意**：`lacI` 在这类载体上常以 **GTG** 起始（不是 ATG），直接扫 `ATG` 会漏。本批 lacI 落在
4913–5995，翻译 360 aa、0 内部终止才确认。

## 第二层：EBI BLAST（REST，无需 NCBI 账号）

NCBI 的 URL API 排队时间不可控，优先走 EBI：

```
base = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"
POST {base}/run        email / program / stype / database / sequence
GET  {base}/status/{job}       -> RUNNING / FINISHED
GET  {base}/result/{job}/out   -> 文本 BLAST 报告
```

**数据库名要写对**（`/parameterdetails/database` 可列出全部）：

| 想查什么 | database | 实测耗时 |
|---|---|---|
| 这是哪支商业/公用载体 | `univec`、`emvec`（同义，选一个） | 1–3 分钟 |
| 插入是哪个基因（植物） | `uniprotkb_viridiplantae` / `em_pln` | 2–5 分钟 |
| 插入是哪个基因（不分物种，蛋白） | `uniprotkb`（blastp） | 3–10 分钟 |
| 大库兜底 | `em_all` | 常 >30 分钟仍 RUNNING，别当唯一依赖 |

坑：**`em_all` 会长时间挂着**（本次 40 分钟仍在 RUNNING），而 `univec`/`emvec` 3 分钟内出结果。
顺序固定为：先 `univec` 认骨架 → 再 `uniprotkb`/`em_pln` 认插入 → 都不中才排 `em_all`。
`/run` 传了不认识的参数值会直接 `HTTP 400`（本次删掉 `exp`/`alignments` 即通过）；
长查询（>3 kb）偶尔 400，切分成几段分别提交更稳。

取参考序列：`https://www.ebi.ac.uk/Tools/dbfetch/dbfetch?db=ena_sequence&id=X06403&format=embl&style=raw`
（pACYC184 = **X06403**，4245 bp，自带 IS1/p15A/tetA/cat 注释，可直接 `SeqIO.read(..., "embl")`）。

## 第三层：把公共载体的特征"映射"过来，而不是抄坐标

拿到 100% 命中的公共载体后，用 `minimap2 -c --cs=long -x asm20 <公共载体.fa> <recon.fa>`，
沿 `cs` 的 `=` token 建 `公共坐标 -> 本序列坐标` 表（**正链 block 才直接可用**），
再用这张表把 IS1 / p15A / cat 的注释搬过来。本案两个 block：

```
t 0-1529    q 0-1529    +  1529/1529 完全相同
t 3591-4245 q 4038-4693 +  653/655  (1 sub + 1 ins)
```

中间 1530–4037（2508 bp）就是插入/替换区，**报告里要按绝对坐标给它一条 feature**，
并写清"与 X06403 该段不同"。别把公共载体的连续坐标直接写进自己文件（会跨过插入区，注释全错）。

## 旋转交付时的两个细节

1. **旋转起点要避开 CDS 原点**：本案把 cat（互补链、跨原点）旋到不跨原点，
   `本文件第 1 位 = 公司参考第 220 位` 写进 `COMMENT`。
2. **负链 ORF 找边界时把参考 "双倍化" 再走**：`rc2 = rc + rc`，从第二份里的锚点往两边走到 stop，
   否则跨原点的 ORF 会被截断（本案第一版只走到 164 aa，正确是 219 aa）。
