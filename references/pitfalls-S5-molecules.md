# 一管多分子 & 多管同一分子

互斥性判据：`both == 0` 才是两个分子；全长 0 差异 = 同一分子（送样重复）。
同目录相关：`backbone-fingerprinting-no-annotation.md`（无图谱无设计图时的 motif 指纹表）

137. **flye 第四种假长度：跨原点只有一圈几十 bp 的重复**（前证：2× 二聚体 / 首尾重复 / 局部串联双份）。
    判据：`nmatch == aln` 且 `flye 长 − @SQ LN == 接缝处重复长` ⇒ 假长度，取 BAM 反推。
    别为差几十 bp 去调 `--min-overlap`；报告写"两条路线逐碱基一致，差额是接缝重复"。
137b.**★ 公司 BAM 反推的参考会被「共提游离短片段」污染，且长度完全正确看不出异常**（N=0、深度正常，
    但某个几百 bp 窗口内同一性只有 ~88%）。三条判据（任一即起疑）：
    a. `samtools depth -a` 按 100 bp 分箱出现 **~4x 平台**，上下沿严格对齐几百 bp；
    b. 该区间有大量**长度 ≈ 窗口宽度**的短 reads，覆盖全落在窗口内；
    c. `bcftools call -mv` 出现**成片 AF≈0.50**（混合克隆是零散位点，不是 68 个连续位点对半）。
    修法：只用**跨过整个窗口**的 reads 重新投票（`span_consensus.py --lo --hi`）→ 重建后与公共参考 100% 一致。
138. **★ 一管可能有第二个互不相关的环状分子，而 recon 只重建公司参考那一条**（公司只用一条参考做的比对）。
    发现：flye 跑全 fastq 给出 2 个 contig 且长度都不等于 `@SQ LN` 的倍数 → 两 contig 互比
    （31-mer 交集 0 = 完全无关）。别把小的那条当噪声丢掉；报告里"第二个分子不在这个 .gb 里"单独一句。
138b.**无设计图无图谱时，注释只能靠「骨架指纹 + EBI BLAST」**，别凭记忆认载体。两个坑：
    `lacI` 常以 **GTG** 起始（扫 ATG 会漏）；pGEX 的 GST 后面**没有终止密码子**（要一路读进 `SDLEVLFQGP`）。
    EBI BLAST 数据库：认载体用 `univec`/`emvec`，认插入用 `uniprotkb`/`uniprotkb_viridiplantae`/`em_pln`
    （`em_all` 会挂很久）。取参考 dbfetch `?db=ena_sequence&id=X06403&format=embl&style=raw`。
    灌公共载体注释**用 CIGAR 建坐标映射**，别抄连续坐标。
139. **recon 输出名按 bam 名推导 → 同批两管撞名互覆盖且不报错** → **每管一个 `--outdir`**。
139b.**一管两个分子 = 用户要两个独立的 .gb**（不是塞进一个文件）。第二个文件的 `COMMENT` 写明
    "co-purified with <样本>，与主质粒是分开的两个分子"；主质粒 `COMMENT` 也留一句。
    附一句实践建议：两管都带额外质粒 → 重新划线挑单克隆。
140. **完全没有公司注释时**：`features` 传空 json + 全部特征走 `--extra`（1-based 含端点，CDS 自动补
    `/translation` 与 `/codon_start`，负链自动 rc）。但脚本自带模板写着 "annotations from vendor SnapGene
    table" 是假的 → 改写成 "features annotated locally from the sequence"。
141. **`gb_delivery_check.py` 的假溯源检查会咬到诚实旁证**（只要文本里有 `Flye` 或 `de novo assembly`）→
    真跑过就加 `--allow-flye`；或写 `an independent long-read assembly of the same reads`。
142. **无参考时定骨架靠「翻译 + motif + 酶切位点」三件套**（pGEX-6P 的识别点：GST 以 `MSPILGYWKIK` 起
    218 aa 且无终止、tac 启动子、lacI GTG 起始、lacZα 175 aa、M13 F/R 引物、bla 286 aa + RNAII）。
    **只有三层都对得上才写进 label**，拿不准写 `misc_feature` + note 标推定。
143. **插入 CDS 与上游载体读框相位不一致时**，"ORF 完整"与"能做融合"要分开报
    （算法 `(载体读框末端 − 插入 ATG) % 3`）。BLASTp 只能定到家族级就按家族写，别自己起基因名。
158. **★ 混合文库拆分三件套：特征签名 → 分类 → 骨架共享，且签名必须验「互斥」**。
    两类签名各自命中、**同时含两者的 0 条**（这个 0 才是"两个分子"而不是"嵌合体"的证据）；
    分类完每类各自回比两边都 0 变异才算拆对。一键 `split_reads_by_signature.py --fastq --spec spec.json`。
159. **结构差建模用「纯旋转断言」收口，不用 difflib 比例**：缺失型 `V1 = D[:a]+D[b:L-1]`、
    插入型 `V2 = D[:p]+INS+D[p:L-1]`，旋到设计坐标系后 `V1 == Arot` 逐碱基相等；
    别用 PAF block 边界读结构。
160. **环状原点的同聚物不能信设计图**（它是"建模比实测多 1 bp"的唯一来源）→ 建模一律 `D[..., L-1]`，
    并在报告/`.gb` 明写"比设计图少 1 bp，位置在环状原点的同聚物"。
161. **拆出的每个分子都要单独翻读框**（不只报一致率）：插入只剩 5′ → ORF 断在接点；
    插入完整但 3′ 没终止子 → 一路读进骨架。都要写进 CDS `/note`；自己补的 ORF 标 `(inferred)`。
162. **「要 IGV 能看的、建索引的 bam」= 交付形态换成 fa + .fai + sorted.bam + .bai**（不是 .gb）。
    用 `igv_bundle.py --ref --outdir --sample "名=fastq" [--gb S.gb]`。
    `说明_IGV加载.txt` 必写四件：① Load Genome 选 .fa ② Load from File 选 .sorted.bam（.bai 同目录同前缀）
    ③ .gb 可当注释轨道 ④ **环状质粒在 IGV 是线性显示，跨原点 reads 是 supplementary，
    要勾 "Show supplementary alignments"**。参考坐标系选用户认得的那个，写明错位关系。
163. **参考序列可以就是历史交付的 .gb**（先纯旋转命中再移植注释），移植后每个 CDS 自检 + 跑交付检查。
164. 假溯源检查也咬 `de novo assembly` 这个短语（同 141）。
165. **设计图/SnapGene 里 CDS 的图示读框可能整条错**（不只是边界差 1–2 bp）→ 0/1/2 三帧取内部终止最少者
    写 `/codon_start`，`/note` 说明偏移；**别为过检查去改坐标或删特征**。
166. **flye 5 kb 级第三种假长度：+91 bp 首尾重复**（`s[:91] == s[-91:]` → `s[:4993]`）；
    也有折不动的情况（两拷贝只 ~88% 一致）→ 该管放弃 flye 定长度、走 BAM 反推，
    但可用 `recon in contig`（子串包含）当独立旁证。
