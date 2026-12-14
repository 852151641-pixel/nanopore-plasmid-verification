---
name: nanopore_alignment
description: 三代(Nanopore)测序质粒验证与拼接 —— 拼出 .gb、设计图 vs reads 比对、CDS/元件核对、IGV HTML 堆叠与差异图、公司变异表复核。触发词：质粒测序、三代测序、nanopore、载体验证、质粒比对、质粒拼接、拼成一个环、输出 .gb、组装、无设计图、只有公司BAM、公司图谱html、空载判读、可以使用100%假阳性、相似度阈值、IGV 能看的 bam、同聚物 indel 是噪声还是真亚群、公司 .ab1 是不是真峰图、两管是同一个质粒、这管纯不纯、取错管、整段缺失、多余插入、flye 不闭环、这管是不是我们的。**正文只留硬规矩 + 路由 + 可抄命令；判读规则在 references/pitfalls-*.md（按现象查表）。**
version: 2.0.0
tags: [nanopore, plasmid, sequencing, alignment, igv, verification]
---

# nanopore_alignment —— 三代质粒测序：拼接 .gb / 序列比对 / IGV HTML

## 0 硬规矩（优先级最高）

- **只做两件事：拼序列 + 比序列。** 不扩成综述 / 实验设计 / 文献追踪。交付物落完即收工，
  要延伸就在结尾问一句。
- **项目目录只放交付物**（`.gb` / `验证汇总.md|tsv` / `判定.txt`），脚本一律进 `scripts/`。
- **不删用户文件**：要清理先列清单等用户确认；重试用**新输出目录**，不覆盖旧结论。
- terminal 里**别用 `python3 -c` 内联、别用 heredoc** —— 先写成脚本文件再跑。
- Biopython 脚本显式用 `<conda_base>/bin/python3`（`envs/asm` 的 python 没有 Bio）。
- **本 skill 的坑号是历史编号，有跳号不代表丢内容**（详见各 pitfalls 文件）。

依赖：`minimap2 / samtools / bcftools` 在 `<conda_base>/bin`；`flye` 在
`<conda_base>/envs/asm/bin`（用 flye 时两个目录都要进 PATH，python 仍用 base）。

**统一入口**：`$P $D/plasmid.py <子命令>`（`plasmid.py list` 看全部 25 个子命令；
`plasmid.py <子命令> --help` 看参数）。下面命令都用它；直接跑 `scripts/<脚本>.py` 等价。

## 1 先路由：手上有什么 × 要什么

| 手上 | 要什么 | 走 |
|---|---|---|
| 设计图(`.dna/.gb/.fa`) + 批次 zip | 能不能用（相似度 + HTML） | **路线 A** |
| 设计图 + 批次 zip | `.gb` | **路线 C** |
| 只有批次 zip（含 `*.sort.bam` + `*_全质粒图谱.html`） | `.gb` | **路线 B** |
| 只有 fastq/bam，无图谱无设计图 | `.gb` | **路线 B** + `plasmid.py identify` |
| 有 `.gb` 或 recon 序列 | IGV 可加载 bam | `plasmid.py igv` |
| 已跑完，问「这管纯不纯 / 这个 indel 真假」 | 验收结论 | 查 S7 ← §5 表 |
| 判定结果可疑（空载 / 半成品 / 100% 假阳性） | 复核 | 查 S4 ← §5 表 |

约定：原始 `xxx.zip` ↔ 输出 `xxxanalysis/`（zip 名去 `.zip` 加 `analysis`）。
**zip 不用手动解压**（脚本自己解）。同批次号可能有第二个 `…本次结果文档.zip`（补测），目录要分开。

## 2 三条常规路线（可直接抄）

变量约定（每段开头先跑）：
```bash
export PATH=<conda_base>/bin:$PATH
D=<skill_dir>/scripts
P=<conda_base>/bin/python3
```

### 路线 A：设计图 vs reads（出判定 + HTML）

```bash
# 1) 改脚本顶部 CONFIG 区，然后跑全批
$P $D/plasmid.py align
$P $D/plasmid.py align --sample pHIS-0000-1        # 只重跑一个样本
$P $D/plasmid.py align --config /path/myconf.py      # 不改脚本，外部配置(只需定义 CONFIG={...})
```

CONFIG 必改 4 项：`batch_zip`、`designs{name:{file,start_motif|start_coord,insert,is_cds}}`、
`samples[{name,design,reads}]`、`read_subdir`（可留空递归找）。
- `reads` 只写**文件名前缀**（别写 `.bam` 前缀，会撞上公司 bam）。
- `insert`：给 `"1-1390"`（1-based 含端点）；留 None 则靠 `.dna` 大小写分区自动识别
  （**BioPython 读 .dna 会把序列统一成大写**，所以全大写文件会识别失败 → 给坐标或问用户）。
- 阈值 `thr_promoter=98` / `thr_cds=99`；Y2H(pGADT7/pGBKT7) 这类克隆 CDS 的设 `is_cds: True`。
- `pileup_embedded` 保持 True（自包含 HTML）；`keep_intermediate` 排错时才 True。

输出（每样本）：`判定.txt`、`consensus.txt`、`viewer/diff_insert.html`（差异图）、
`viewer/pileup.html`（igv.js 堆叠）；总表 `验证汇总.md|tsv`。

> **is_cds=True 的样本出判定后必跑 §3 的 `check_cds_integrity.py`** —— 一致率对 indel 不敏感。
> 多设计归属：插入区覆盖 + 插入区一致率 **两条一起看**（覆盖判有没有插进，一致率判是哪个设计——同源设计只靠覆盖会误判）。脚本 `assign_samples_to_designs.py`（`pitfalls-core.md` 第 3 条）。

### 路线 B：无设计图 → recon 出全长 → `.gb`

```bash
mkdir -p recon/S1
# ① 从公司 sort.bam 逐位多数碱基反推全长（比 flye 稳，优先走这条）
$P $D/plasmid.py recon <样本>.1.sort.bam --outdir recon/S1
# ② 抽公司 Bokeh 图谱里的 SnapGene 注释表
$P $D/plasmid.py bokeh <样本>.1_全质粒图谱.html -o feats.json
# ③ 出 .gb（--assembly 与 --vendor-ref 传同一个 recon.fa：旋转量恒 0）
$P $D/plasmid.py gb --sample S1 \
   --assembly recon/S1/S1.fa --vendor-ref recon/S1/S1.fa --features feats.json \
   --provenance bam-recon --out S1.gb
# ④ 交付前自检（必跑）
$P $D/plasmid.py check S1.gb
```

- **一定要 `--provenance bam-recon`**，否则 `.gb` 里写死 "de novo assembly with Flye" = 假溯源。
- 没有图谱 html：`echo '{"S1": []}' > feats.json` + `--extra my.json` 手工补特征（1-based 含端点）。
- `--extra` 支持跨原点 CDS（start>end）；日志打印负长度不是错误。
- **长度以公司 `@SQ LN` 为准**。recon 的 N 区**保留 N，不许从兄弟样本补**（用户明确否决）。
- 每管一个 `--outdir`（输出名按 bam 名推导，同批两管会撞名互覆盖）。
- flye 只当旁证时：`.gb` 里别写 `Flye` / `de novo assembly` 字样，或老实加 `--allow-flye`。

### 路线 C：有设计图 + 批次 → `.gb`（坐标系用设计图）

```bash
$P $D/plasmid.py recon <样本>.1.sort.bam --outdir recon/S1
$P $D/plasmid.py gbmap --design 某设计.dna --recon recon/S1/S1.fa \
   --sample S1 --out S1.gb [--extra-orf 'GST-PosX (inferred),5817..1540']
$P $D/plasmid.py check S1.gb
```

序列取实测（BAM 反推）、注释取设计图、坐标系取设计图。旋转量 `k = len(design) - off`。
设计图常常**不标目的 CDS** → 用 `--extra-orf` 补 `(inferred)` 那条。

## 3 CDS 序列比对（三件套，缺一不可）

核酸一致率 + aa 长度 + 内部终止数。**只看一致率会漏移码**（10 bp 缺失只掉 ~0.7%，仍过 99% 阈值）。

```bash
$P $D/plasmid.py cds --design 设计.dna \
   --consensus <批次>analysis/<样本>/consensus.txt --insert 2004-3481
```

- 退出码 1 = ORF 异常（提前终止 / 移码 / 长度不符）。
- 逐元件核对**别用全长比对的坐标去切**（重复元件会错位）：要么 `plasmid.py probe`
  28-mer 探针法（`--design --zip --sample-tag`），要么「元件序列当 query、共识当 reference」
  单独跑 minimap2。某元件一致率 <90% 而邻居 100% → 先怀疑坐标映射。
- 差异清单别肉眼数 HTML：`plasmid.py diff` 从 `diff_insert.html` 的 `const D` 抽。
- 同聚物 indel 真假 / 该管纯不纯 → §5 的 S7。

## 4 HTML / IGV

- `pileup.html` 就是 igv.js，**自包含单文件**（base64 内嵌，双击即开，不必起服务器）。
- 要「IGV 能看、带索引的 bam」：
  `$P $D/plasmid.py igv --ref X.fa --outdir OUT --sample "样本名=reads.fastq" [--gb S.gb] [--batch 批次号]`
  → 交付 `fa + .fai + *.sorted.bam + .bai + 说明_IGV加载.txt`。
  `--sample` 必须写 `<名>=<fastq>`（可重复）；**fastq 路径要写全、别用 `*` 通配**（shell 在 `=` 后不展开 glob，
  会把 `*` 原样传进去 → 静默 0 reads 比对）。
  说明里**必写**：环状质粒在 IGV 是线性显示，跨原点 reads 是 supplementary，要勾
  `Show supplementary alignments`。

- `.gb` 的 COMMENT **必写坐标偏移**（本文件第 1 位 = 设计图第 N 位），否则用户叠图以为错位。

## 5 突发情况 → 读哪个 reference

**两层，逐层往下**：① 本文件（规矩 + 命令）→ ② 按下面这张表读 **1 个** reference（别全读）。
坑号有跳号（历史合并/删除造成），不代表丢内容。

| 现象 / 用户说法 | 文件 |
|---|---|
| **开比对前先读**（阈值 / 归属 / 空载 / 差异真假 174–176 / 自包含 HTML） | `pitfalls-core.md` |
| 交付 `.gb`/bam：坐标系、溯源、批量规矩；要两批各出 .gb | `pitfalls-S1-delivery.md` |
| 实测**短了** / 整段缺失 / 断在接点 / 怀疑倒位 | `pitfalls-S2-shorter.md` |
| 实测**长了** / 多出一段 / 串联重复 / 外源插入 | `pitfalls-S3-longer.md` |
| 流水线判「可以使用 100%」但可疑；空载；半成品；只一块骨头 | `pitfalls-S4-not-ours.md` |
| 一管两个分子 / 两管全长一样 / 标号重复 | `pitfalls-S5-molecules.md` |
| flye 长度 ≠ `@SQ LN` / 拼不闭环 / 文库脏 / 参考被污染 | `pitfalls-S6-assembly.md` |
| 同聚物 indel 是噪声还是真亚群 / `.ab1` 是否占位 / 假覆盖 | `pitfalls-S7-variants.md` |
| 结论怎么讲 / 四种假阳性 / 别用设计图矫正 | `pitfalls-S8-reporting.md` |
| conda 报错 / samtools 用法 / `.dna` 读不了 / 坐标对不上 | `pitfalls-S9-tooling.md` |
| 溯源怎么做（来源自证） / IS 转座 / 定点突变 / 双盒空载 | `provenance-and-is-elements.md` |
| 无图谱无设计图：认出骨架与插入身份 | `backbone-fingerprinting-no-annotation.md` |
| 插入区位置怎么定（.dna 无大小写标记） | `insert-region-detection.md` |
| 方法学（两段比对、验收口径、98/99 阈值、手算命令） | `verification-method.md` |
| 26 个脚本各自干什么 | `scripts-index.md` |
| 改过命令/脚本后的回归清单 | `skill-regression-test.md` |

**四种「可以使用 100%」假阳性**（下结论前先自查）：
坑 58 设计图本身是空载体 / 坑 102 参考=样本自身反推 / 坑 129 骨架 38% 或 insert 设成单个 CDS /
坑 75 insert 设成整条。**骨架同源 < 70% 时不许引用流水线的一致率数字。**

## 6 交付前自检（固定四项）

1. `$P $D/plasmid.py check *.gb` → 全 OK（非 ASCII / 假溯源 / 回读 / 翻译一致）。
2. 正文提到的 `scripts/xxx.py`、`references/xxx.md` 真实存在；**参数先 grep `add_argument`**
   （这条纪律的原文已并入 skill-library-maintenance，不再占坑号）——
   一键核对 `$P $D/plasmid.py docflags`（SKILL.md 里每个长参数逐个比脚本 `add_argument`，
   子命令写法会先查 `plasmid.CMDS` 映射；0 未知才算过）。
3. 交付目录只有交付物；没删任何东西。
4. **改过本 skill 的脚本或命令后，用真批次跑一遍回归**（2 个批次 / 6 条命令 / 预期输出见
   `references/skill-regression-test.md`）—— 实测曾抓出 3 个文档 bug（`-o` 应为 `--out`、
   `--sample` 要 `<名>=<fastq>`、`igv_bundle` 漏拷参考 fa）。

## 7 子命令速查（`plasmid.py list` 列全部 25 个 → `references/scripts-index.md`）

| 要做 | 子命令 | 底层脚本 |
|---|---|---|
| 设计 vs reads 批量判定 | `align` | `nanopore_alignment.py` |
| 公司 bam → 实测全长 | `recon` | `recon_from_company_bam.py` |
| 公司图谱注释表 | `bokeh` | `extract_bokeh_annotations.py` |
| 出 `.gb`（无设计图 / 有设计图） | `gb` / `gbmap` | `gb_from_assembly.py` / `gb_from_design_map.py` |
| `.gb` 自检 | `check` | `gb_delivery_check.py` |
| CDS ORF 完整性 | `cds` | `check_cds_integrity.py` |
| IGV bam | `igv` | `igv_bundle.py` |
| 差异清单 / 差异图 | `diff` / `gen-diff` | `read_diff_html.py` / `gen_diff_html.py` |
| 同聚物 筛查→定论 | `homopoly` → `homopoly-site` | `homopolymer_deviation_scan.py` → `homopolymer_noise_profile.py` |
| 缺失定结构 | `deletion` | `deletion_model_check.py` |
| 元件存在性（28-mer 探针） | `probe` | `elem_probe_cov.py` |
| 一管两分子拆分 | `split` | `split_reads_by_signature.py` |
| 无参考整支鉴定 | `identify` | `identify_unknown_insert.py` |
| 文档 `--flag` 自检 | `docflags` | `check_doc_flags.py` |

## 相关技能
- local-pdf-litreview (文献核查)
- skill-library-maintenance（工具书：本 skill v2 拆分的做法；改本 SKILL.md 结构前先读）
