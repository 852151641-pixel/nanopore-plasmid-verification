#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""flye 拼接序列 + 公司图谱注释 -> 环状 GenBank(.gb)

用户常说「帮我在输出文件里额外加一个拼接好的 .gb」。本脚本 = SKILL.md 坑 62 的完整配方。

用法:
  python3 gb_from_assembly.py \
      --sample cloneX \
      --assembly /tmp/wk/asm/cloneX/assembly.fasta \
      --vendor-ref /tmp/wk/recon/cloneX.fa \
      --features /tmp/wk/feat_bri3.json \
      --out "/data/.../<批次>analysis/cloneX/cloneX_拼接.gb" \
      [--design "/data/.../pBridge-AD.dna"] \
      [--date 19-NOV-2026]
      [--provenance bam-recon]      # 走公司 BAM 反推、没跑 flye 时**必须**加（坑 128）

当前批次没有设计图时，`--assembly` 与 `--vendor-ref` 传同一个 fa 即可（旋转量恒为 0）。
交付前跑一遍 `scripts/gb_delivery_check.py *.gb` 自检（非 ASCII / 假溯源 / 翻译 / N 披露）。

--vendor-ref : 公司 BAM 反推的参考 (scripts/recon_from_bam.py), 用来求旋转量并做逐碱基断言。
--features   : scripts/extract_bokeh_annotations.py 的输出 ({"<样本>": [ {..}, ... ]})。
--design     : 可选。给了就把设计图里有、公司注释里没有的特征(如 MCS / primer_bind)补进来,
               并在 COMMENT 里写清坐标系偏移(否则用户拿 .gb 跟设计图叠会错位)。

关键约束(全部实测踩过):
  * 公司 Bokeh 的 qstart/qend = 0-based 半开、恒定正链 (坑 59)
  * molecule_type 写 'DNA'(写 'ds-DNA' 会原样渲染进 LOCUS 行)
  * qualifier 全部洗成 ASCII(公司注释带 β μ ®)
  * 交付前自检: 每个 CDS 的 extract().translate() == /translation; 全序列必须是组装的纯旋转
"""
import argparse
import datetime
import json
import os
import subprocess
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

TYPEMAP = {
    'CDS': 'CDS', 'promoter': 'promoter', 'terminator': 'terminator',
    'origin of replication': 'rep_origin', 'misc feature': 'misc_feature',
    'protein bind': 'protein_bind', 'polyA signal': 'polyA_signal', 'ncRNA': 'ncRNA',
}


def ascii_clean(s):
    """把公司注释/自带 note 里的非 ASCII 洗成 ASCII。

    2026-12 实证：`™`(capTEV™) 曾漏掉，.gb 里残留非 ASCII，脚本只 print 警告不修。
    现在显式覆盖常见符号 + 最后一层兜底替换，避免再靠人工回读才发现。
    """
    s = (s.replace('β', 'beta').replace('μ', 'micro').replace('µ', 'micro')
          .replace('®', '(R)').replace('™', '(TM)')
          .replace('℃', 'C').replace('°', ' deg')
          .replace('×', 'x').replace('→', '->')
          .replace('–', '-').replace('—', '-').replace('’', "'")
          .replace('“', '"').replace('”', '"'))
    if any(ord(c) > 127 for c in s):
        s = s.encode('ascii', 'replace').decode('ascii')
    return s


def clean_quals(q):
    return {k: [ascii_clean(v) if isinstance(v, str) else v for v in vals]
            for k, vals in q.items()}


def rotation_offset(assembly_fa, vendor_ref_fa):
    """返回 off: assembly[off:] + assembly[:off] == vendor_ref.

    原理: minimap2 -cx asm20 <target=vendor_ref> <query=assembly>
          target 里 tstart==0 的那一段, 它的 qstart 就是旋转量。别写成 qstart==0(坑 32)。
    """
    p = subprocess.run(['minimap2', '-cx', 'asm20', vendor_ref_fa, assembly_fa],
                       capture_output=True, text=True)
    best = None
    for line in p.stdout.strip().split('\n'):
        if not line:
            continue
        f = line.split('\t')
        qs, qe, ts = int(f[2]), int(f[3]), int(f[7])
        if ts == 0 and (best is None or (qe - qs) > best[0]):
            best = (qe - qs, qs)
    if best is None:
        sys.exit('没有 tstart==0 的比对块, 检查 assembly 与 vendor_ref 是不是同一分子')
    off = best[1]
    raw = str(next(SeqIO.parse(assembly_fa, 'fasta')).seq).upper()
    ref = str(next(SeqIO.parse(vendor_ref_fa, 'fasta')).seq).upper()
    rot = raw[off:] + raw[:off]
    assert rot == ref, '旋转后与公司参考不逐碱基相同 -> 组装与公司参考不是同一分子'
    return rot


def subseq_wrap(seq, a0, b0, strand):
    s = seq[a0:b0] if a0 < b0 else seq[a0:] + seq[:b0]
    return str(Seq(s).reverse_complement()) if strand == -1 else s


def translate_cds(seq, a0, b0, strand):
    """±2 nt 扫框取内部终止最少者。返回 (aa, shift, complete)。"""
    sub = subseq_wrap(seq, a0, b0, strand)
    best = None
    for sh in (0, -1, 1, -2, 2):
        s = sub[sh:] if sh >= 0 else sub[:len(sub) + sh]
        s = s[:len(s) // 3 * 3]
        if len(s) < 3:
            continue
        aa = str(Seq(s).translate())
        score = (aa[:-1].count('*'), 0 if aa.startswith('M') else 1,
                 0 if aa.endswith('*') else 1, abs(sh))
        if best is None or score < best[0]:
            best = (score, aa, sh)
    aa, sh = best[1], best[2]
    complete = aa.startswith('M') and aa.endswith('*') and aa[:-1].count('*') == 0
    return aa, sh, complete


def codon_start_for(seq, a0, b0, strand, tr):
    """公司注释边界常不是密码子边界 -> 求能让翻译对上 /translation 的正向帧偏移 (0/1/2)。

    硬写 /codon_start=1 会让 SnapGene 报"翻译与注释不符"（2026-11 TcR 实例，见 SKILL 坑 100）。
    """
    sub = subseq_wrap(seq, a0, b0, strand)
    for sh in (0, 1, 2):
        s = sub[sh:]
        s = s[:len(s) // 3 * 3]
        if len(s) < 12:
            continue
        aa = str(Seq(s).translate())
        if aa[:12] == tr[:12] or tr[:12] == aa[:12]:
            return sh
    return 0


def loc_for(a0, b0, L, strand):
    if a0 < b0:
        return FeatureLocation(a0, b0, strand=strand)
    return CompoundLocation([FeatureLocation(a0, L, strand=strand),
                             FeatureLocation(0, b0, strand=strand)])


def build(a):
    seq = rotation_offset(a.assembly, a.vendor_ref)
    L = len(seq)
    print('%s: 拼接 %d bp, 已旋转到公司参考系并逐碱基校验一致' % (a.sample, L))

    d = json.load(open(a.features))
    feats = d[a.key] if a.key else d[list(d)[0]]
    if isinstance(feats, dict):
        feats = feats[list(feats)[0]]

    # 溯源文本：--method 是唯一的自由文本来源；--provenance bam-recon 只是它的快捷方式。
    # 走 BAM 反推时绝不能留下 "de novo assembly with Flye"，那是假溯源（SKILL.md 坑 128）。
    src_txt = a.method
    if a.provenance == 'bam-recon' and src_txt.startswith('de novo'):
        src_txt = ('sequence reconstructed per-base (majority base, depth>=3) from the vendor '
                   '*.1.sort.bam alignments; no de novo assembler was used')
    if seq.count('N'):
        src_txt += ('; WARNING %d bp have no read support and are kept as N - NOT filled '
                    'in from any other sample, so that stretch is undetermined'
                    % seq.count('N'))
    comment = (
        '%s | whole-plasmid Nanopore sequencing | %s, '
        '%d bp = vendor assembly length (@SQ LN). Sequence rotated into the vendor reference '
        'frame and verified base-identical to the vendor BAM reference. '
        'Reads re-mapped onto this sequence: check the batch report for variants / zero-coverage. '
        'Feature table carried over from the vendor SnapGene annotation (Bokeh plasmid-map html); '
        'coordinates are vendor-frame, 0-based half-open in the source table.'
        % (a.sample, src_txt, L))

    design = None
    d2c = None
    if a.design:
        design = str(next(SeqIO.parse(a.design, 'fasta')).seq).upper()
        off = design.find(seq[:30])
        assert off >= 0, '锚点(本文件前 30 nt)在设计图里找不到 -> 不是同一分子'
        d2c = lambda x: (x - off) % L
        comment += (
            ' FRAME NOTE: position 1 of this file corresponds to position %d (1-based) of %s; '
            'the design file is rotated %d bp relative to this vendor frame, so align before '
            'comparing bp-by-bp.' % (off + 1, os.path.basename(a.design), off))

    rec = SeqRecord(Seq(seq), id=a.sample, name=a.sample,
                    description=('%s circular molecule in vendor reference frame (%s)'
                                 % (a.sample,
                                    'BAM majority-vote reconstruction'
                                    if a.provenance == 'bam-recon' else a.method)))
    date = a.date or datetime.date.today().strftime('%d-%b-%Y').upper()
    rec.annotations.update({
        'molecule_type': 'DNA', 'topology': 'circular', 'data_file_division': 'SYN',
        'date': date, 'organism': 'synthetic plasmid', 'source': 'synthetic DNA construct',
        'comment': comment,
    })
    rec.features.append(SeqFeature(FeatureLocation(0, L, strand=1), type='source', qualifiers={
        'organism': ['synthetic plasmid'], 'mol_type': ['other DNA'],
        'note': ['%s; %d bp; circular DNA; %s; '
                 'annotations from vendor SnapGene table%s'
                 % (a.sample, L, src_txt, ' + design file' if a.design else '')]}))

    n = 0
    for f in sorted(feats, key=lambda x: (min(x['qstart'], x['qend']), x['name'])):
        a0, b0 = int(f['qstart']), int(f['qend'])   # 0-based 半开
        strand = int(f['sframe'])
        typ = TYPEMAP.get(f['type'], 'misc_feature')
        span = (b0 - a0) if a0 < b0 else (L - a0) + b0
        q = {'label': [f['name']],
             'note': [f['desc'].strip() + ' (vendor pident %s%%)' % f['pident']]}
        if span != int(f.get('length', span)):
            q['note'].append('vendor length field = %s bp; actual span on the assembly = %d bp'
                             % (f['length'], span))
        if f.get('sseqid') and typ in ('CDS', 'ncRNA'):
            q['db_xref'] = ['vendor:%s' % f['sseqid']]
        if typ == 'CDS':
            aa, sh, complete = translate_cds(seq, a0, b0, strand)
            cs = codon_start_for(seq, a0, b0, strand, aa)
            q['codon_start'] = [str(cs + 1)]
            q['translation'] = [aa]
            if cs:
                q['note'].append('codon_start=%d: vendor feature boundary is not a codon '
                                 'boundary, reading frame starts %d nt downstream' % (cs + 1, cs))
            if sh:
                q['note'].append('translation frame adjusted %+d nt vs annotation boundary '
                                 '(vendor hit edge is not a codon boundary)' % sh)
            if not complete:
                q['note'].append('partial CDS: %d aa, starts %s, %s - fragment hit, not a full ORF'
                                 % (len(aa.rstrip('*')), aa[0],
                                    'ends *' if aa.endswith('*') else 'no stop codon'))
            if f['pident'] < 90:
                q['note'].append('LOW-IDENTITY HIT (<90%%): likely spurious / partial homology, '
                                 'do not read as a real element')
        rec.features.append(SeqFeature(loc_for(a0, b0, L, strand), type=typ,
                                       qualifiers=clean_quals(q)))
        n += 1

    # 补设计图里有、公司注释没有的特征(MCS / primer_bind 等)
    # 没有设计图时改用 --extra（见下），两种方式可同时用
    if design is not None:
        have = {(f['type'], f['name']) for f in feats}
        try:
            drec = SeqIO.read(a.design, 'snapgene')
        except Exception:
            drec = SeqIO.read(a.design, 'gb')
        dseq = str(drec.seq).upper()
        for df in drec.features:
            lab = df.qualifiers.get('label', [df.type])[0]
            if (df.type, lab) in have:
                continue
            if df.type not in ('misc_feature', 'primer_bind', 'protein_bind'):
                continue
            span = len(str(df.extract(dseq)))
            start0 = min(int(p.start) for p in df.location.parts)
            a0 = d2c(start0)
            b0 = a0 + span
            note = 'carried over from the design file %s' % os.path.basename(a.design)
            if len(df.location.parts) > 1:
                note += ('; this feature straddles the origin of the design file, so its linear '
                         'order here is rotated but the %d bases and the strand are identical' % span)
            rec.features.append(SeqFeature(loc_for(a0, b0, L, df.location.strand or 1),
                                           type=df.type,
                                           qualifiers={'label': [lab], 'note': [note]}))
            n += 1
            print('  补 %s %s: 公司坐标 %d-%d (%d bp)' % (df.type, lab, a0 + 1, b0, span))

    # 补 --extra 里手工指定的特征。设计图不存在、或公司注释漏标时用这个。
    # 例：无设计图批次的 IS10 转座元件 + 靶位点重复（TSM<batch-id> 实证）：
    #   [{"type":"misc_feature","label":"IS10 target-site duplication (9 bp)",
    #     "start":1297,"end":1305,"strand":1,"note":"TCTAAAGTA ..."},
    #    {"type":"mobile_element","label":"IS10 / Tn10 family element (1329 bp)",
    #     "start":1306,"end":2634,"strand":1,
    #     "mobile_element_type":"insertion sequence:IS10","note":"..."},
    #    {"type":"CDS","label":"IS10 transposase","start":1413,"end":2621,"strand":1}]
    # 坐标为 1-based 含端点（与 GenBank 显示一致）；CDS 自动补 /translation。
    if a.extra:
        for e in json.load(open(a.extra)):
            a0, b0 = int(e['start']) - 1, int(e['end'])
            strand = int(e.get('strand', 1))
            typ = e.get('type', 'misc_feature')
            q = {'label': [e['label']]}
            if e.get('note'):
                q['note'] = [e['note']]
            if e.get('mobile_element_type'):
                q['mobile_element_type'] = [e['mobile_element_type']]
            if typ == 'CDS':
                aa, sh, complete = translate_cds(seq, a0, b0, strand)
                cs = codon_start_for(seq, a0, b0, strand, aa)
                q['codon_start'] = [str(cs + 1)]
                q['translation'] = [aa]
                if cs:
                    q['note'] = q.get('note', []) + [
                        'codon_start=%d: annotation boundary is not a codon boundary, '
                        'reading frame starts %d nt downstream' % (cs + 1, cs)]
                if not complete:
                    q['note'] = q.get('note', []) + [
                        'partial CDS / no clean ORF: %d aa' % len(aa.rstrip('*'))]
            rec.features.append(SeqFeature(loc_for(a0, b0, L, strand), type=typ,
                                           qualifiers=clean_quals(q)))
            n += 1
            print('  补(extra) %s %s: %d-%d (%d bp)' % (typ, e['label'], a0 + 1, b0, b0 - a0))

    # ---------- 交付前自检 ----------
    problems = []
    for f in rec.features:
        tr = f.qualifiers.get('translation', [None])[0]
        if not tr:
            continue
        frag = str(f.extract(rec.seq))
        cs0 = int(f.qualifiers.get('codon_start', ['1'])[0]) - 1
        frag = frag[cs0:] if cs0 > 0 else frag
        calc = str(Seq(frag[:len(frag) // 3 * 3]).translate())
        if calc != tr:
            problems.append(f.qualifiers.get('label', ['?'])[0])
    raw = str(next(SeqIO.parse(a.assembly, 'fasta')).seq).upper()
    is_rotation = any(raw[k:] + raw[:k] == str(rec.seq).upper() for k in range(len(raw)))
    assert is_rotation, '输出序列不是 flye 组装的纯旋转'
    if problems:
        print('  !! 翻译与注释不一致的特征(检查 frame shift): %s' % problems)
    assert all(ord(c) < 128 for c in str(rec.seq)), '序列含非 ASCII'

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, 'w') as fh:
        SeqIO.write(rec, fh, 'genbank')
    txt = open(a.out, encoding='utf-8').read()
    bad = sorted({c for c in txt if ord(c) > 127})
    if bad:
        print('  !! .gb 里仍有非 ASCII 字符: %s' % bad)
    print('  -> %s  (%d features + source, circular, %d bp)' % (a.out, n, L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sample', required=True)
    ap.add_argument('--assembly', required=True, help='flye assembly.fasta')
    ap.add_argument('--vendor-ref', required=True,
                    help='公司 BAM 反推的参考(recon_from_bam.py 输出)')
    ap.add_argument('--features', required=True,
                    help='extract_bokeh_annotations.py 输出的 json')
    ap.add_argument('--key', default=None, help='json 里的样本键(默认取第一个)')
    ap.add_argument('--out', required=True)
    ap.add_argument('--design', default=None, help='可选: 设计图(.dna/.gb), 用来补缺失特征+写坐标系偏移')
    ap.add_argument('--extra', default=None,
                    help='可选: json 列表, 手工追加特征(1-based 含端点), 设计图不存在/公司漏标时用')
    ap.add_argument('--date', default=None)
    ap.add_argument('--provenance', choices=['flye', 'bam-recon'], default='flye',
                    help='快捷方式: bam-recon = 公司 BAM 逐位多数投票反推（没跑 flye），'
                         '自动把 --method 改成真实溯源文本，并在序列含 N 时追加"未覆盖、未从'
                         '其他样本补入"的警告。与 --method 同时给时以 --method 为准。')
    ap.add_argument('--method', default='de novo assembly with Flye (--nano-hq)',
                    help='写进 DEFINITION/COMMENT 的序列来源描述。走公司 BAM 多数碱基反推时'
                         '传 "sequence reconstructed per-base (majority base, depth>=3) from the '
                         'vendor *.1.sort.bam alignments; no de novo assembler was used"，'
                         '否则 .gb 里会留下假的溯源说明（SKILL.md 坑 128）')
    build(ap.parse_args())


if __name__ == '__main__':
    main()
