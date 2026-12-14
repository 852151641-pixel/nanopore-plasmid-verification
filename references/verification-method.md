# 方法学：两段比对 + 判定口径

（v1 遗留文档，已精简。主流程判读规则看 `pitfalls-core.md`；脚本清单看 `scripts-index.md`。）

## 核心概念：是「两段比对」，不是一段

1. **reads → 质粒**：nanopore reads 变成一条高置信度共识/全长序列。
2. **质粒（或插入区） → 设计/参考**：序列对序列比较，得出"是否一致、差哪几个碱基"。

单条 read 原始错误率约 5% → **绝不能靠单条 read 下结论**，必须有足够深度 + 共识。

## 方案选择

- **甲 · 参考引导（推荐主路径）**：有设计/参考序列时 minimap2 比对 + bcftools call + consensus。
  每个差异位点都有 read 支撑度，最可解释。
- **乙 · de novo 组装（仅交叉验证）**：没参考时才用（`flye --nano-hq`）。小质粒已有参考时
  **不需要组装、也不需要额外质控**，别多装 Canu/Flye/medaka 依赖。
- 用户已有"实测质粒序列"时直接两两比对（`minimap2 -x asm5`），不需要 reads。

## 动手前要澄清的

- **设计序列格式不挑**：`.dna` / `.fasta` / `.gb` / `.seq` 都行。**没有 .dna 也能跑** ——
  最小输入 = 设计序列 + 一句"插入区在第几到第几 bp"（三种给法：坐标 / 参考片段自动定位 /
  原始空载体求差集）。插入区定位法见 `insert-region-detection.md`。
- **线性化起点是参数，不写死**（`--start-motif` / `--start-coord`）：不同载体起点不同、用户会改；
  **起点别压在插入区上**，否则跨原点的 reads soft-clip、出现假覆盖断口。
- **先读公司 bam header**（`samtools view -H`）：`@PG` 能看出公司用什么命令跑的（常见
  `minimap2 -ax map-ont --MD --secondary=no`），`@SQ LN` 给参考长度。公司参考 fasta 常不给，要自己重建。
- **问清"相似度 = 实测 vs 哪个序列"**（设计？reference？基因组原始？）。口径不明先问 ——
  曾经出现"用户说 98% 满意 / 按设计算出 97.48%"对不上。

## 手工复算命令（甲方案）

```bash
export PATH=<conda_base>/bin:$PATH
# 0) 设计序列 → fasta : scripts/parse_snapgene.py
# 1) 按起点线性化     : scripts/linearize_plasmid.py
minimap2 -d design.mmi design_linear.fa
minimap2 -ax map-ont --MD --cs=long -t 4 design.mmi reads.fastq 2>mm2.log \
  | samtools sort -@ 2 -o design_aln.bam -
samtools index design_aln.bam
samtools depth -a design_aln.bam | awk '{s+=$3;n++} END{print s/n"x avg, ref="n}'
bcftools mpileup -f design_linear.fa -a AD,DP -q 10 -Q 10 design_aln.bam \
  | bcftools call -mv -Oz -o variants.vcf.gz
bcftools index variants.vcf.gz && samtools faidx design_linear.fa
samtools consensus -a design_aln.bam > consensus.fa        # 实测序列
```
- 加 `--cs=long` 或 `--MD` 后面看差异方便。
- 复用公司 bam 时 `samtools consensus -a company.bam` 可直接重建实测序列（不必重比对）。
- **环状线性化起点的坐标重映射**：旋转后区间坐标 = `(old - start) % L`，跨 0 点要分两段写。

## SnapGene .dna 解析

`SeqIO.read(path, "snapgene")` 给 `rec.seq` / `rec.features` / `rec.annotations["topology"]`。
- **大小写有含义**：大写区常 = 插入片段、小写区 = 骨架（SnapGene 标记），是真存在文件里的字节。
  但 **BioPython 读出即全大写**，别用 `str(rec.seq)` 判断（→ `insert-region-detection.md`）。
- 开头可能有 1 个粘性末端小写碱基（如 `gAATTCC...`）→ 比对时留意坐标偏移（常见 +6 或 +1）。
- 用户说"fasta 文件"实际是 `.dna` 时：`head -c 100` 看首字节（`\x09` + "SnapGene" = ABIF/.dna）。

## 可视化

- `scripts/gen_diff_html.py` → **线性差异图**，自包含单文件、双击即开、离线可用（替换/缺失/插入分色，
  含概览条 + 缩放 + 差异清单）。
- `viewer/pileup.html`（模板 `templates/pileup.html`，离线库 `assets/igv.min.js`）→ **igv.js 交互堆叠**，
  **base64 内嵌、自包含**（`pileup_embedded: True`）。
- ⚠️ igv.js 读外部 BAM 受 `file://` CORS 限制，`python3 -m http.server` 又不支持 Range(206) →
  这就是**必须自包含**的原因（旧的 `serve_viewer.py` HTTP 方案已废弃，别再走）。

## 样本→设计归属识别

- **不能靠整体一致率**（所有设计共用骨架 → 对谁都 99%+，无区分力）。
- **两条一起看**：① **插入区覆盖** —— 命中设计「插入区深度 ≈ 骨架深度」，错配设计「插入区 ≈0 而
  骨架照常有深度」（骨架本来就 map 得上）；② **插入区一致率** —— 同源/旁系设计都能比上、
  覆盖也正常，此时靠一致率区分（真归属 ~99–100% vs 近缘旁系 ~73%）。
  `assign_samples_to_designs.py` 做第 ① 步。
- 旁证：`minimap2 -c` 的 alignment block length（命中覆盖全长 vs 错配只覆盖骨架段）；
  公司 bam `@SQ LN`（≈设计全长 = 含插入；≈骨架长 = 空载体，但公司参考可能截断 → 只当旁证）。
- **空载/克隆失败**：插入区深度 ≈0、骨架正常 → 判"不可以使用"。
- 文件名编码（如 `pHIS-<基因号>`）只能作旁证，**一律用数据复核**。

## 验收口径

- 判定面 = **实测共识 vs 设计序列**，按区域分别算一致率（**区域统计法**：`difflib.SequenceMatcher`
  遍历 opcodes，只统计坐标落在目标区间内的 equal/mismatch，避免被骨架高一致率稀释）。
- 阈值：**插入区是启动子 → ≥98% 判可用；插入区是 CDS → ≥99% 判可用**
  （CDS 样本另必跑 `check_cds_integrity.py` 确认无移码，见 `pitfalls-core.md` 13）。
- 骨架差异多属测序噪声（~99.7%），通常不是关注点。
- 交付一句话：`可以使用/不可以使用，相似度在 * %`（每样本一行）。
- **机械执行数字阈值，不做生物学放宽**（不收"这是启动子、突变不影响 motif"这类理由；
  阈值是暂定值，照数判；用户说"不严格说也算合格"时仍按硬标准给）。

## 坑（只留 core 未覆盖的）

- **公司给的参考可能是截断/空载体**：`@SQ LN` = 纯骨架长时，共识也会是那个长度、完全没有插入 →
  **别拿这种共识去比全长设计**（会误判成"大面积缺失"），直接比对 raw reads 看插入区覆盖。
- **`samtools depth -r` 的区域名必须与 `@SQ SN` 逐字一致**，写成文件名别名会**静默返回 0 覆盖**
  （看着像"没测到"，其实是查询串写错）→ 先 `samtools view -H` 确认 SN。

## 写法与交付约定

- **分段下结论**（骨架对不对 / 插入各区对不对，分开说），不要一句"一致率 X%"了事。
- 区分 **observed（reads 显示什么）/ inferred（推论）/ 需什么才能定论**；诚实标"需 Sanger 确认"。
- 每样本单独文件夹；项目目录不留脚本（脚本进 skill 的 `scripts/`）；禁 `rm`。
