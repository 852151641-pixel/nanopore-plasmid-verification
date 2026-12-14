# 脚本索引（25 个 + 1 个入口）

**统一入口**：`$P $D/plasmid.py <子命令>`（`plasmid.py list` 列全部；`<子命令> --help` 看参数）。
子命令只是转发到 `scripts/<脚本>.py`，两种写法等价。下面按子命令列。

**主流程 / 重建**
- `align` → `nanopore_alignment.py` — 设计 vs reads 批量判定（改顶部 CONFIG 或 `--config`；`--sample` 跑单个）
- `recon` → `recon_from_company_bam.py` — 公司 `*.1.sort.bam` → 实测全长（逐位多数碱基，零 N，纯 samtools）
- `span` → `span_consensus.py` — 只用跨过窗口的 reads 重建某段（抗游离短片段污染）
- `capture` → `capture_assemble.py` — 脏文库从头拼接（纯度分类 → 双倍参考剪裁 → flye → 折叠 → 打磨）
- `snapgene` → `parse_snapgene.py` — .dna 解析（序列/拓扑/元件/大小写分区）
- `linearize` → `linearize_plasmid.py` — 按 motif 环形线性化

**判读 / 结构**
- `deletion` → `deletion_model_check.py` — 实测短于设计：枚举单缺失模型 + 纯旋转断言；`--probes` 查是否库里某支
- `probe` → `elem_probe_cov.py` — 元件存在性 28-mer 探针法（替代会被假覆盖骗的 depth）
- `cds` → `check_cds_integrity.py` — CDS ORF 完整性（移码/提前终止/长度差），退出码 1 = 异常
- `homopoly` → `homopolymer_deviation_scan.py` — 同聚物**全库筛查**（不需指定位点，出基线 + 高偏离排行）
- `homopoly-site` → `homopolymer_noise_profile.py` — 同聚物**单点定论**（必传 `--site/--site-len/--site-base`，
  `--sibling-*` 对照，出分布 + 二项检验 + 三档判定）
- `contam` → `contamination_check.py` — "多出这段是真实转座还是测序污染"六条判据一次跑完
- `split` → `split_reads_by_signature.py` — 一管两分子按签名拆分（`--spec` JSON，必须检查 `both == 0`）
- `identify` → `identify_unknown_insert.py` — 无设计图无图谱：六框 ORF + 载体 motif 面板 + 酶切位点 + EBI BLASTp
- `qa-fig` → `fig_text_overlap_qa.py` — matplotlib 图注碰撞自检（横向轨道图，被 import 用）
- `assign` → `assign_samples_to_designs.py` — 样本→设计归属（插入区覆盖为主；近缘设计再用插入区一致率区分）

**交付**
- `gb` → `gb_from_assembly.py` — 出环状 `.gb`（公司注释 / `--extra` 手加；bam 反推路线**必须** `--provenance bam-recon`）
- `gbmap` → `gb_from_design_map.py` — 有设计图版（序列实测 + 坐标系与注释取设计图；`--extra-orf` 补 CDS）
- `check` → `gb_delivery_check.py` — 交付前自检（非 ASCII / 假溯源 / 回读 / 翻译一致）；真跑 flye 加 `--allow-flye`
- `bokeh` → `extract_bokeh_annotations.py` — 公司图谱 html 的注释表（0-based 半开、恒定正链）
- `igv` → `igv_bundle.py` — IGV 可加载 bam 交付（fa+fai+sorted.bam+bai+说明；`--sample "名=fastq"`）
- `diff` → `read_diff_html.py` — 从 diff_insert.html 抽差异清单
- `gen-diff` → `gen_diff_html.py` — 自包含线性差异图 HTML
- `cs` → `parse_cs.py` — PAF `cs:Z:` 解析/汇总（`paf_cs/parse_cs/summarize/walk`）

**自检**
- `docflags` → `check_doc_flags.py` — 核 SKILL.md 里每个 `--flag` 都在脚本 `add_argument` 里
  （子命令写法会查 `plasmid.CMDS` 映射）

> 早期版本里还有几个已被取代的脚本（`recon_from_bam.py`、`serve_viewer.py`、`split_mixed_library.py`、
> `plasmid_map.py`），**不要再用**：它们的功能已被上表对应子命令取代。
