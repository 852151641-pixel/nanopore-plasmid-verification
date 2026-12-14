# 回归清单（改了 SKILL.md 的命令或脚本之后跑）

只验"命令能跑通、输出形状对"，不是交付。用任意一批真实数据（批次 zip 解压到新目录，**别用 rm**）：

```bash
T=/tmp/nptest_$(date +%H%M%S); mkdir -p $T && cd $T
<conda_base>/bin/python3 -m zipfile -e "<批次>.zip" .
export PATH=<conda_base>/bin:$PATH
D=<skill_dir>/scripts
P=<conda_base>/bin/python3
```

先确认入口本身没问题：

```bash
$P $D/plasmid.py list        # 应列 25 个子命令
$P $D/plasmid.py recon --help  # 应转出 recon_from_company_bam.py 的 usage
```

## 路线 B（无设计图）

```bash
mkdir -p recon/S1
$P $D/plasmid.py recon 成功/<样本>_*.1.sort.bam --outdir recon/S1
$P $D/plasmid.py bokeh <样本>_*.html -o feats.json
$P $D/plasmid.py gb --sample S1 --assembly recon/S1/S1.fa --vendor-ref recon/S1/S1.fa \
   --features feats.json --provenance bam-recon --out S1.gb
$P $D/plasmid.py check S1.gb
```
期望：recon 打印 `ref=<长度> reads=<n> N=0 meanDepth=..`；gb 打印"已旋转到公司参考系并逐碱基校验一致"；
自检 `OK`。参数陷阱：`gb`/`gbmap` 只认 `--out` 不认 `-o`；
`recon` 每管一个 `--outdir`（否则撞名互覆盖）。

## 路线 A（设计图 vs reads）

写一个 `confA.py`（只定义 `CONFIG={...}`）→
`$P $D/plasmid.py align --config confA.py`
期望：输出 `验证汇总.md/tsv` + 每样本 `判定.txt / consensus.txt / viewer/{diff_insert,pileup}.html`。

## §3 CDS 比对 + 差异清单

```bash
$P $D/plasmid.py cds --design <设计.dna> --consensus <out>/<样本>/consensus.txt --insert a-b
$P $D/plasmid.py diff <out>/<样本>/viewer/diff_insert.html
```

## §4 IGV

```bash
$P $D/plasmid.py igv --ref recon/S1/S1.fa --outdir igv_out --sample "S1=成功/<样本>_*.fastq" --gb S1.gb
```
期望：outdir 自包含 `.fa .fa.fai .sorted.bam .bai .gb 说明_IGV加载.txt`。
陷阱：`--sample` 必须 `<名>=<fastq>`；**fastq 路径写全、别用 `*`**（shell 在 `=` 后不展开 glob → 静默 0 reads）。

## 收尾

```bash
$P $D/plasmid.py docflags      # 期望 0 问题：SKILL.md 里每个 --flag 都在脚本 add_argument 里
```
