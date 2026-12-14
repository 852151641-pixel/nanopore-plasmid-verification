#!/usr/bin/env python3
"""生成「参考 vs 实测」线性差异图(自包含单文件 HTML, 双击即开, 离线可用)。
只画插入/基因区; 替换/缺失/插入分别配色(马卡龙低饱和); 含概览条+缩放+差异清单表。
用法: python3 gen_diff_html.py <参考.fa> <实测共识纯序列文件> <输出.html> [区间起 区间止 样本名]
  区间为参考序列 0-based half-open (即插入区)。
"""
import os, sys, json, difflib

ref_fa, qry_txt, out_html = sys.argv[1], sys.argv[2], sys.argv[3]
INS_START = int(sys.argv[4]) if len(sys.argv) > 4 else 0
INS_END   = int(sys.argv[5]) if len(sys.argv) > 5 else 10**9
SAMPLE    = sys.argv[6] if len(sys.argv) > 6 else os.path.basename(ref_fa)

ref = "".join(l.strip() for l in open(ref_fa) if not l.startswith(">")).upper()
qry = open(qry_txt).read().strip().upper()

sm = difflib.SequenceMatcher(a=ref, b=qry, autojunk=False)
cols = []  # (ref_char, qry_char, ref_pos|None, qry_pos|None)
for tag, i1, i2, j1, j2 in sm.get_opcodes():
    if tag == "equal":
        for k in range(i2 - i1): cols.append((ref[i1+k], qry[j1+k], i1+k, j1+k))
    elif tag == "replace":
        for k in range(max(i2-i1, j2-j1)):
            r = ref[i1+k] if k < i2-i1 else "-"
            q = qry[j1+k] if k < j2-j1 else "-"
            cols.append((r, q, i1+k if k < i2-i1 else None, j1+k if k < j2-j1 else None))
    elif tag == "delete":
        for k in range(i2-i1): cols.append((ref[i1+k], "-", i1+k, None))
    elif tag == "insert":
        for k in range(j2-j1): cols.append(("-", qry[j1+k], None, j1+k))

first = next(i for i, c in enumerate(cols) if c[2] is not None and c[2] >= INS_START)
last  = max(i for i, c in enumerate(cols) if c[2] is not None and c[2] < INS_END)
ins = cols[first:last+1]

subs = [c for c in ins if c[0] != '-' and c[1] != '-' and c[0] != c[1]]
dels = [c for c in ins if c[0] != '-' and c[1] == '-']
inss = [c for c in ins if c[0] == '-' and c[1] != '-']
ident = round((len(ins) - len(subs) - len(dels) - len(inss)) / len(ins) * 100, 2) if ins else 0

payload = {
    "sample": SAMPLE,
    "insert": [c[0] for c in ins], "query": [c[1] for c in ins],
    "refpos": [c[2] for c in ins], "qrypos": [c[3] for c in ins],
    "insStart": INS_START, "insEnd": min(INS_END, len(ref)), "plasmidLen": len(ref),
    "stats": {"sub": len(subs), "del": len(dels), "ins": len(inss), "len": len(ins), "ident": ident},
}

HTML = r"""<!DOCTYPE html><html lang="zh"><head><meta charset="utf-8">
<title>参考 vs 实测 - __SAMPLE__</title><style>
:root{--bg:#faf9f7;--card:#fff;--ink:#3a3a3a;--muted:#9a958e;--sub:#f3b6c2;--del:#f6d29b;
--ins:#a9d8c0;--accent:#8fb8de;--line:#e7e2da;}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);
font-family:-apple-system,"Segoe UI","PingFang SC","Microsoft YaHei",sans-serif;}
.wrap{max-width:1180px;margin:0 auto;padding:26px 20px 60px}
h1{font-size:19px;font-weight:600;margin:0 0 4px}.sub{color:var(--muted);font-size:13px;margin-bottom:20px}
.card{background:var(--card);border:1px solid var(--line);border-radius:14px;padding:18px 20px;margin-bottom:16px}
.cards{display:flex;gap:12px;flex-wrap:wrap;margin-bottom:16px}
.metric{flex:1;min-width:120px;background:var(--card);border:1px solid var(--line);border-radius:12px;padding:12px 14px}
.metric .n{font-size:22px;font-weight:650}.metric .l{font-size:12px;color:var(--muted);margin-top:2px}
.legend{display:flex;gap:16px;flex-wrap:wrap;font-size:12.5px;color:#5a564f;margin:6px 0 14px}
.legend span{display:inline-flex;align-items:center;gap:6px}.chip{width:13px;height:13px;border-radius:3px}
.bar{position:relative;height:34px;background:#f1ede7;border-radius:8px;overflow:hidden;border:1px solid var(--line)}
.bar .ins-region{position:absolute;top:0;bottom:0;background:rgba(143,184,222,.28)}
.bar .lbl{position:absolute;top:50%;transform:translateY(-50%);font-size:11px;color:#6b6660}
.track{font-family:"SF Mono",Consolas,monospace;font-size:13px;line-height:16px;white-space:pre;
overflow-x:auto;padding:10px 8px;background:#fcfbfa;border:1px solid var(--line);border-radius:10px}
.track .ruler{color:#b0aaa2}.sub{background:var(--sub);border-radius:2px;color:#7d2b3b;font-weight:600}
.del{background:var(--del);border-radius:2px;color:#7a5215;font-weight:600}
.ins{background:var(--ins);border-radius:2px;color:#1f6b46;font-weight:600}
.zoom{display:flex;align-items:center;gap:10px;font-size:13px;color:#6b6660;margin-bottom:8px}
input[type=range]{flex:1;accent-color:var(--accent)}.hint{font-size:12px;color:var(--muted);margin-top:8px}
table.diff{border-collapse:collapse;font-size:12.5px;width:100%}
table.diff th,table.diff td{border-bottom:1px solid var(--line);padding:5px 8px;text-align:left}
table.diff th{color:var(--muted);font-weight:500}.mono{font-family:"SF Mono",Consolas,monospace}
</style></head><body><div class="wrap">
<h1>参考 vs 实测 · 插入区线性比对</h1>
<div class="sub">样品 __SAMPLE__ ｜ 参考(设计插入片段) ⇄ 测序reads实测共识 ｜ 仅显示插入区</div>
<div class="cards">
<div class="metric"><div class="n" id="m_ident">-</div><div class="l">插入区一致率</div></div>
<div class="metric"><div class="n" style="color:#b5566a" id="m_sub">-</div><div class="l">替换</div></div>
<div class="metric"><div class="n" style="color:#b07d2a" id="m_del">-</div><div class="l">缺失(参考有/实测无)</div></div>
<div class="metric"><div class="n" style="color:#2f8b5f" id="m_ins">-</div><div class="l">插入(参考无/实测有)</div></div>
<div class="metric"><div class="n" id="m_len">-</div><div class="l">比对长度(bp)</div></div></div>
<div class="card"><div style="font-size:13px;color:#6b6660;margin-bottom:8px">整条质粒概览(蓝=插入区)</div>
<div class="bar" id="bar"><div class="ins-region" id="insr"></div>
<span class="lbl" style="left:8px" id="lb1"></span><span class="lbl" style="right:8px" id="lb2"></span></div></div>
<div class="card"><div class="legend">
<span><i class="chip" style="background:var(--sub)"></i>替换</span>
<span><i class="chip" style="background:var(--del)"></i>缺失</span>
<span><i class="chip" style="background:var(--ins)"></i>插入</span></div>
<div class="zoom"><span>每行显示</span><input type="range" id="w" min="50" max="400" value="120" step="10">
<span id="wv">120 bp/行</span></div><div class="track" id="track"></div></div>
<div class="card"><div style="font-size:13px;color:#6b6660;margin-bottom:4px">差异清单</div>
<div id="dtable"></div></div></div>
<script>
const D=__DATA__;
document.getElementById('m_ident').textContent=D.stats.ident+'%';
document.getElementById('m_sub').textContent=D.stats.sub;
document.getElementById('m_del').textContent=D.stats.del;
document.getElementById('m_ins').textContent=D.stats.ins;
document.getElementById('m_len').textContent=D.stats.len;
document.getElementById('lb1').textContent=D.plasmidLen+' bp 全长质粒';
document.getElementById('lb2').textContent='插入区 '+D.insStart+'-'+D.insEnd+' bp';
const bp=i=>i/D.plasmidLen*100;
document.getElementById('insr').style.left=bp(D.insStart)+'%';
document.getElementById('insr').style.width=bp(D.insEnd-D.insStart)+'%';
function render(){const w=+document.getElementById('w').value;
document.getElementById('wv').textContent=w+' bp/行';
const R=[],Q=[],C=[];
for(let i=0;i<D.insert.length;i++){R.push(D.insert[i]);Q.push(D.query[i]);
C.push(D.insert[i]!=='-'&&D.query[i]!=='-'&&D.insert[i]!==D.query[i]?1:
D.insert[i]!=='-'&&D.query[i]==='-'?2:D.insert[i]==='-'&&D.query[i]!=='-'?3:0);}
let out='';for(let i=0;i<R.length;i+=w){const end=Math.min(i+w,R.length);
const sp=(D.refpos[i]!==null?D.refpos[i]:(i>0&&D.refpos[i-1]!==null?D.refpos[i-1]+1:0));
let hr='',hq='';for(let k=i;k<end;k++){const cl=C[k]===1?'sub':C[k]===2?'del':C[k]===3?'ins':'';
hr+=cl?`<span class="${cl}">${R[k]}</span>`:R[k];hq+=cl?`<span class="${cl}">${Q[k]}</span>`:Q[k];}
out+=`<div style="color:#c3bdb5">pos ${sp+1}</div><div><span class="ruler">参考 </span>${hr}</div>`+
`<div><span class="ruler">实测 </span>${hq}</div>\n`;}
document.getElementById('track').innerHTML=out;}
document.getElementById('w').addEventListener('input',render);
let rows='<table class="diff"><tr><th>类型</th><th>参考位置</th><th>实测位置</th><th>参考</th><th>实测</th></tr>';
for(let i=0;i<D.insert.length;i++){const r=D.insert[i],q=D.query[i];
if(r!=='-'&&q!=='-'&&r!==q)rows+=`<tr><td>替换</td><td class="mono">${D.refpos[i]+1}</td><td class="mono">${D.qrypos[i]+1}</td><td class="mono">${r}</td><td class="mono">${q}</td></tr>`;
else if(r!=='-'&&q==='-')rows+=`<tr><td>缺失</td><td class="mono">${D.refpos[i]+1}</td><td class="mono">-</td><td class="mono">${r}</td><td class="mono">-</td></tr>`;
else if(r==='-'&&q!=='-')rows+=`<tr><td>插入</td><td class="mono">-</td><td class="mono">${D.qrypos[i]+1}</td><td class="mono">-</td><td class="mono">${q}</td></tr>`;}
rows+='</table>';document.getElementById('dtable').innerHTML=rows;render();
</script></body></html>"""

open(out_html, "w").write(HTML.replace("__DATA__", json.dumps(payload, ensure_ascii=False)).replace("__SAMPLE__", SAMPLE))
print("written:", out_html, "| stats:", payload["stats"])
