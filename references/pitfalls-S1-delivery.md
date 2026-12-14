# 交付形态：要 .gb / bam / 报告

用户说「给我 .gb」「输出 .gb」「要 IGV 能看的 bam」「简单拼接输出即可」时读这个。
同目录相关：`provenance-and-is-elements.md`（溯源/IS/定点突变/双盒空载）

## 路线判定（先选对，再谈细节）

- 「拼接 / 拼成一个环 / 输出 .gb / 重新分析」+ zip 里有 `sort.bam` → 走 recon 路线。
  **不是**把公司 `.seq` / `.1.ab1`（700 bp Sanger）转成 GenBank。固定顺序：
  `recon_from_company_bam.py` → `extract_bokeh_annotations.py`（有图谱 html 时）→
  `gb_from_assembly.py`（`--assembly` 与 `--vendor-ref` 传**同一个** recon.fa、
  `--provenance bam-recon`）→ `gb_delivery_check.py`。**别先出文本报告**。
- **有设计图** → 三方分工：序列取实测（BAM 反推）、注释取设计图、坐标系取设计图
  （`gb_from_design_map.py`）。旋转量 `k = len(design) - off`（`off` 是实测起点在设计图的位置；
  写成 `recon[off:]+recon[:off]` 会 assert 失败）。旋转后与设计图**逐碱基相同** → 注释原位照搬，
  不必做 CIGAR 坐标映射。`rc(recon)` 也试。
- 一次点名两个批次号 / 两个 zip = **两个质粒，各出一个 .gb**（不合并、不取 consensus）；
  "拼接"= 每管各拼成一个环，不是把两批接起来。
- 用户点名输出目录 → 就写到他点的地方、**只放 .gb**（中间产物放 `/tmp`）。
  文件名 `<样本>_<批次号>.gb`。本机没 unzip → `python3 -m zipfile -e <zip> <dir>`。

## 判读规则

41. **同一批次号会有第二个 zip**（`…全部结果文档.zip` vs `…本次结果文档.zip` 补测）→ 不同输入，
    输出目录必须分开。
42. **Sanger `.seq` 覆盖区间要在交付坐标系里算**（按环形回绕展开）。只落在插入区内部 →
    对"插入对不对"没有独立价值。独立证据只能是 `@SQ LN` 一致 + 两接点有跨接点 reads + 回比 0 变异。
47. **「多出来这段是不是外源插入」→ 拿同骨架的另一张设计图对照**（最快最硬）。
    先查组成：一串酶切位点 → 多半是 MCS 残余（**先用正则逐个 find 酶切位点，别凭印象**）。
    判据链：读级 IMF≈1 + 落在编码区外 + 不打断任何注释元件 + 同骨架设计图里本来就有。
48. **逐元件一致率必须单个元件单独比**（全长坐标映射切元件会被重复元件错位：
    两个 35S 拷贝互相拉扯 → 某元件一致率异常低而邻居 100% 就是坐标映射问题）。
    短元件（<60 bp）minimap2 默认不比 → 退回全长映射。
49. **「元件完全匹配不移码」= 每个 CDS 三个数**：核酸一致率、实测/设计 aa 数、内部终止数 →
    落成 `元件核对.tsv`（样本·坐标·类型·名称·一致率·长度·差异/翻译）。
50. **「没有多余片段插入」三条独立证据**：① 深度均匀（无 ≥1.6× 中位的高深度段、无零覆盖段）；
    ② 读级 ≥30 bp indel 的支持 reads 数（各 1 条 = 嵌合/噪声；≥3 条同一位点才追）；
    ③ 共识总长 = 设计长 + 净 indel 且 = `@SQ LN`。
    注意真实缺失处深度掉到个位数（多数 reads 是 D）—— 别当成"又一段缺失"。
    **接点 ±15 bp 内的 indel 必须数 reads 才下结论**（正反链都扫）。
72. **最常见的交付物是 `.gb` 不是图**。`.gb` 里要补公司表一定缺的三类：① 载体 MCS（空载判读的直接证据）
    ② 设计图的 primer_bind ③ 移动元件（IS/转座子）及其靶位点重复。
73. **批量 shell 循环里绝不能夹带删除**（用户硬规矩：禁 rm、删先问）。重试用新目录；
    清理单独一条命令先问；收尾发现多余文件报告路径并问。
74. **conda 环境**：`asm` env 有 flye/samtools/bcftools 没 Biopython；base 有 Biopython 没 flye。
    → **Biopython 脚本用 base 的 python3，flye 写绝对路径**；但 `PATH` 里必须有 `envs/asm/bin`
    （否则 flye 内部调 `flye-minimap2` 报 minimap2 not installed）。
75. **`insert` 设成整条时汇总表会出现 `骨架一致率 0.0%`** —— 设定伪影，交前必须解释。
120. **拼完先和历史已交付 .gb 做纯旋转比对**（`(P+P).find(R)`，`rc` 也试）→ 同一分子就直接**移植历史特征表**
    （新图谱常只注 11 个元件、历史版 16 个），成本两分钟。
121. **移植后 translation 自检要 `rstrip('*')` 再比**（否则前 40 aa 相同却报假不一致）。
122. **自写的 `/note` `/label` 也必须 ASCII**（中文、™、μ 都要洗）：
    `验证汇总.md` 用中文，`.gb` 全英文 ASCII；交前 `sum(ord(c)>127) == 0`。
123. **flye 逐管结果不同**（两管二聚体、一管不闭环）→ 逐管换路线，不是数据不行：
    不闭环那管改用 BAM 反推，独立证据换成 `@SQ LN` + 与历史 flye 闭环同一质粒逐碱基相同 + 回比 0 变异；
    报告写明"本管未使用 flye、理由"。
124. `pident` 80–90% 的 CDS 命中常是**插入片段的结构域片段**，不是独立元件（标出来别列成额外元件）。
125. **「简单拼接输出即可」= 先落 .gb 再谈发现**，别做刑侦式 ORF/移码/BLAST 取证。
    中间观察只写进回复的"需要知情"几句。
126. **★★ 反推序列的 N 区一律保留 N，禁止用兄弟样本填补**（用户明确否决："就实打实的做实测分析"）。
    `.gb` 总长仍取 `@SQ LN`；`COMMENT` 写明起止坐标、bp 数、"NOT filled in from any other sample"；
    列出落进该段的 CDS 并说明其 `/translation` 带 X 属"测不了"不是"突变"；结论写"测序量不足，建议补测"，
    **绝不写"序列完整"**。跨样本 0 差异只能进讨论当旁证。
127. `ascii_clean` 要覆盖 `™`；改 `.gb` 文本**别用单行正则**（每个特征都有 `/note=`）→
    按行定位、整块替换（特征键行 = 0–4 位空格 + 第 5 位非空格；/note 续行 21 空格起，别误判）。
128. **`gb_from_assembly.py` 的 DEFINITION/COMMENT 默认写 "de novo assembly with Flye"** ——
    走 BAM 反推时必须 `--provenance bam-recon`（或 `--method` 自己写），并**回读确认无 `Flye`/`de novo assemb` 字样**。
    `--assembly` 与 `--vendor-ref` 传同一文件合法（旋转量恒 0）。
134. **别把 `.seq` 转成 .gb**（见"路线判定"）。`.seq/.ab1` 只能做局部交叉验证。
135. **两管是不是同一质粒**：比 recon 长度 + 元件表逐个相同；不同 → 各出独立 .gb，报告一句话说清。
136. `gb_delivery_check.py` 只有 `--allow-flye`，**没有 `--allow-bam-recon`**（bam-recon 本来就合规）。
144. 两个批次号 → 两个质粒（骨架相同 ≠ 同一分子）：比 recon 长度 + 元件表逐项 + 各自的 `@SQ LN`。
146. **recon 含 N 时 `bcftools call -mv` 会在 N 附近吐假变异** → 只把 REF 全 ACGT 的行当候选；
    同聚物内的长度差按同聚物噪声报；低深度小簇（5–10x）报"深度不足，不予判读"。
147. `gb_delivery_check.py` 报 `N = 2 bp，缺口段 []` 时**缺口列表空 ≠ 没有缺口**（只列连续零覆盖段）
    → 自己扫 `[i+1 for i,c in enumerate(seq) if c not in 'ACGT']` 拿坐标。
149. **SnapGene join CDS 的 `/translation` 用 `,` 分隔片段**，GenBank 不认 → 移植时 `replace(",", "")`
    写回 qualifier + 删 `/parts`。
150. **有设计图 ≠ 设计图标了目的 CDS** → 从标注的 ATG 通读翻译，`prot.count("*")==1 and endswith("*")`
    才加 `CDS`，label 带 `(inferred)`；`pident<90%` 的命中当结构域片段（坑 124）。
151. **独立验证用「旋转到设计坐标系」的那条序列当参考**（`minimap2 -ax map-ont` → `depth -a` 0 零覆盖
    → `bcftools call -mv` 0 变异）。`Bio.SeqIO` 里没有 `Seq`（在 `Bio.Seq`）；翻译必须 `Seq(x).translate()`。
