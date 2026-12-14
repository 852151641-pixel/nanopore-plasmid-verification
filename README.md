# nanopore-plasmid-verification

Verifying plasmid clones from Oxford Nanopore (long-read) sequencing: assemble the full plasmid
duplex into a `.gb`, compare reads against the design, check CDS integrity, and hand over
IGV-ready BAMs. Ships as an **agent skill** (`SKILL.md` + references) with a **CLI toolkit**
(26 Python scripts behind one entry point).

三代（Nanopore）测序的质粒验证 / 拼接工具包 —— 既是一份 agent skill，也是一套能直接跑的脚本。

---

## 它能做什么

| 你手上有什么 | 想要什么 | 怎么走 |
|---|---|---|
| 设计图（`.dna` / `.gb` / `.fa`）+ 一个批次 zip | 「克隆的载体对不对」（一致率 + 差异图） | 路线 A：`plasmid.py align` |
| 只有公司 zip（`*.sort.bam` + `*_全质粒图谱.html`） | 一条完整环状质粒的 `.gb` | 路线 B：`recon` → `bokeh` → `gb` → `check` |
| 设计图 + 批次 zip | `.gb`（坐标系用设计图） | 路线 C：`gbmap` |
| 已经跑完，问「这管纯不纯 / 这个 indel 是真亚群还是同聚物噪声」 | 判定结论 | `pitfalls-S7-variants.md` |
| 现在有 `.gb` 或重建序列 | IGV 能加载的 bam | `plasmid.py igv` |

典型 4 步（无设计图，只有公司 BAM）：

```bash
mkdir -p recon/S1
# 1) 从公司 sort.bam 逐位多数碱基反推全长（比 flye 更稳，优先）
$P $D/plasmid.py recon <样本>.1.sort.bam --outdir recon/S1
# 2) 抽公司图谱 html 里的 SnapGene 注释表
$P $D/plasmid.py bokeh <样本>.1_全质粒图谱.html -o feats.json
# 3) 出 .gb（--assembly 与 --vendor-ref 传同一个 recon.fa → 旋转量恒 0）
$P $D/plasmid.py gb --sample S1 \
   --assembly recon/S1/S1.fa --vendor-ref recon/S1/S1.fa --features feats.json \
   --provenance bam-recon --out S1.gb
# 4) 交付前自检
$P $D/plasmid.py check S1.gb
```

> 变量：`P=<conda_base>/bin/python3`、`D=<this repo>/scripts`。
> 文档里的 `<conda_base>` / `<skill_dir>` / `TSM<batch-id>` 是占位符。

---

## 安装

```bash
git clone https://github.com/852151641-pixel/nanopore-plasmid-verification.git
```

**依赖**（推荐 conda）：

```bash
conda install -y -c conda-forge -c bioconda minimap2 samtools bcftools biopython
# flye 只在「从头拼接」时才用得上，可另外放一个 env
conda install -y -c conda-forge -c bioconda flye
```

**两种用法**

1. **当 CLI 工具**：`python3 scripts/plasmid.py list` 看全部 25 个子命令。
2. **当 agent skill**：把整个目录放进你的 skill 目录（如 `~/.hermes/skills/bioinformatics/`），
   `SKILL.md` 会被 agent 加载 —— 它会按你的问题路由到 `references/` 里的对应一页。

---

## 仓库结构

```
SKILL.md                 入口：硬规矩 + 路由表 + 可直接抄的命令（读它就能干活）
references/
  pitfalls-core.md       主流程判读规则（阈值 / 归属 / 空载 / 差异真假）
  pitfalls-S1…S9.md      按「遇到什么现象」分区：交付形态 / 短了 / 长了 / 不是我们的 /
                         一管多分子 / 拼装不可信 / 变异可信度 / 报告纪律 / 工具坑
  verification-method.md 方法学：两段比对 + 验收口径
  insert-region-detection.md           .dna 没有大小写标记时怎么定插入区
  backbone-fingerprinting-no-annotation.md   无图谱无设计图：载体 motif 指纹表
  provenance-and-is-elements.md       溯源自证 / IS 转座元件 / 定点突变
  scripts-index.md       26 个脚本一行一个
  skill-regression-test.md            改了命令/脚本后的回归清单
scripts/
  plasmid.py             **唯一入口**（子命令转发）
  nanopore_alignment.py  路线 A 流水线（设计图 vs reads）
  recon_from_company_bam.py …         其余 24 个按用途命名，见 scripts-index.md
assets/  templates/      igv.js 离线库与 HTML 模板（自包含堆叠页）
```

---

## 为什么这样做（设计取舍）

- **判读规则比脚本更值钱。** 这个领域真正的坑不是「怎么调 minimap2」，而是
  「流水线说 100% 可以使用，但可能是个空载体 / 半成品 / 参考本身就是样本自己」。
  158 条实证判读规则按**你遇到的现象**分区（不是按时间记日志），需要时只读那一页。
- **自包含 HTML**：`viewer/pileup.html` 把 igv.js + FASTA + BAM 全内嵌，双击即开 —— 不用起
  HTTP 服务器（`file://` CORS 和 `python3 -m http.server` 不支持 Range 都踩过）。
- **溯源纪律**：序列来自测序 reads（逐位多数碱基反推或 flye），注释来自设计图/公司图谱 ——
  两者要分开写清，`.gb` 的 `COMMENT` 必须带上，否则「这是你自己拼的还是抄设计图的」答不清。
- **不删用户的文件**：所有脚本重试都换新输出目录，不 `rm` 旧结论。

## 适用边界

- 阈值（ promoter ≥98% / CDS ≥99% ）是经验默认值，用 `CONFIG` 按自己体系改。
- 设计图是 SnapGene `.dna` 时解析最全（元件表 + 大小写分区）；`.gb`/`.fa` 也能跑，只是少点信息。
- 被测样本通常是 5–15 kb 的克隆载体质粒；很大的质粒/基因组组装不在设计目标内。
- 需要 `minimap2` / `samtools` / `bcftools` 在 PATH 上；`samtools` 版本建议 ≥1.13（用到 `consensus`）。

## 许可

MIT —— 见 [LICENSE](LICENSE)。

## 致谢 / 相关

- [igv.js](https://github.com/igvteam/igv.js)（`assets/igv.min.js`）
- 判读规则来自真实批次的反复踩坑；数字与判据均已在原项目中实测过（文中已脱敏：批次号、
  基因名、本地路径都换成了占位符）。
