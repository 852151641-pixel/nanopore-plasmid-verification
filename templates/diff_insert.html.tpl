<!DOCTYPE html>
<html lang="zh"><head><meta charset="utf-8">
<title>参考 vs 实测 线性比对 - __SAMPLE__</title>
<style>
  :root{
    --bg:#faf9f7; --card:#ffffff; --ink:#3a3a3a; --muted:#9a958e;
    --sub:#f3b6c2; --del:#f6d29b; --ins:#a9d8c0; --accent:#8fb8de;
    --line:#e7e2da;
  }
  *{box-sizing:border-box}
  body{margin:0;background:var(--bg);color:var(--ink);
       font-family:-apple-system,"Segoe UI","PingFang SC","Microsoft YaHei",sans-serif;}
  .wrap{max-width:1180px;margin:0 auto;padding:26px 20px 60px;}
  h1{font-size:19px;font-weight:600;margin:0 0 4px;}
  .sub{color:var(--muted);font-size:13px;margin-bottom:20px;}
  .card{background:var(--card);border:1px solid var(--line);border-radius:14px;
        padding:18px 20px;margin-bottom:16px;box-shadow:0 1px 3px rgba(0,0,0,.03);}
  .cards{display:flex;gap:12px;flex-wrap:wrap;margin-bottom:16px;}
  .metric{flex:1;min-width:120px;background:var(--card);border:1px solid var(--line);
          border-radius:12px;padding:12px 14px;}
  .metric .n{font-size:22px;font-weight:650;}
  .metric .l{font-size:12px;color:var(--muted);margin-top:2px;}
  .legend{display:flex;gap:16px;flex-wrap:wrap;font-size:12.5px;color:#5a564f;margin:6px 0 14px;}
  .legend span{display:inline-flex;align-items:center;gap:6px;}
  .chip{width:13px;height:13px;border-radius:3px;display:inline-block;}
  .bar{position:relative;height:34px;background:#f1ede7;border-radius:8px;overflow:hidden;border:1px solid var(--line);}
  .bar .ins-region{position:absolute;top:0;bottom:0;background:rgba(143,184,222,.28);}
  .bar .lbl{position:absolute;top:50%;transform:translateY(-50%);font-size:11px;color:#6b6660;}
  .track{font-family:"SF Mono",Consolas,"Cascadia Code",monospace;font-size:13px;
         line-height:16px;white-space:pre;overflow-x:auto;padding:10px 8px;background:#fcfbfa;
         border:1px solid var(--line);border-radius:10px;}
  .track .ruler{color:#b0aaa2;}
  .sub{background:var(--sub);border-radius:2px;color:#7d2b3b;font-weight:600;}
  .del{background:var(--del);border-radius:2px;color:#7a5215;font-weight:600;}
  .ins{background:var(--ins);border-radius:2px;color:#1f6b46;font-weight:600;}
  .zoom{display:flex;align-items:center;gap:10px;font-size:13px;color:#6b6660;margin-bottom:8px;}
  input[type=range]{flex:1;accent-color:var(--accent);}
  .hint{font-size:12px;color:var(--muted);margin-top:8px;}
  table.diff{border-collapse:collapse;font-size:12.5px;width:100%;margin-top:6px;}
  table.diff th,table.diff td{border-bottom:1px solid var(--line);padding:5px 8px;text-align:left;}
  table.diff th{color:var(--muted);font-weight:500;}
  .mono{font-family:"SF Mono",Consolas,monospace;}
</style></head>
<body><div class="wrap">
  <h1>参考 vs 实测 · 插入区线性比对</h1>
  <div class="sub">样品 __SAMPLE__ ｜ 比对面：设计插入片段(参考) ⇄ 测序reads实测共识 ｜ 仅显示插入区</div>

  <div class="cards">
    <div class="metric"><div class="n" id="m_ident">–</div><div class="l">插入区一致率</div></div>
    <div class="metric"><div class="n" style="color:#b5566a" id="m_sub">–</div><div class="l">替换</div></div>
    <div class="metric"><div class="n" style="color:#b07d2a" id="m_del">–</div><div class="l">缺失(参考有/实测无)</div></div>
    <div class="metric"><div class="n" style="color:#2f8b5f" id="m_ins">–</div><div class="l">插入(参考无/实测有)</div></div>
    <div class="metric"><div class="n" id="m_len">–</div><div class="l">比对长度(bp)</div></div>
  </div>

  <div class="card">
    <div style="font-size:13px;color:#6b6660;margin-bottom:8px;">整条质粒概览（蓝=插入区）</div>
    <div class="bar" id="bar">
      <div class="ins-region" id="insr"></div>
      <span class="lbl" style="left:8px" id="lb1"></span>
      <span class="lbl" style="right:8px" id="lb2"></span>
    </div>
    <div class="hint">点击概览条任意位置跳到比对图对应处</div>
  </div>

  <div class="card">
    <div class="legend">
      <span><i class="chip" style="background:var(--sub)"></i>替换</span>
      <span><i class="chip" style="background:var(--del)"></i>缺失</span>
      <span><i class="chip" style="background:var(--ins)"></i>插入</span>
      <span style="color:var(--muted)">滑动滑块缩放；左右滚动查看</span>
    </div>
    <div class="zoom">
      <span>每行显示</span>
      <input type="range" id="w" min="50" max="400" value="120" step="10">
      <span id="wv">120 bp/行</span>
    </div>
    <div class="track" id="track"></div>
    <div class="hint">参考 = 设计插入片段；实测 = Nanopore reads 共识。差异碱基已高亮。</div>
  </div>

  <div class="card">
    <div style="font-size:13px;color:#6b6660;margin-bottom:4px;">差异清单</div>
    <div id="dtable"></div>
  </div>
</div>
<script>
const D = __DATA__;
document.getElementById('m_ident').textContent = D.stats.ident + '%';
document.getElementById('m_sub').textContent = D.stats.sub;
document.getElementById('m_del').textContent = D.stats.del;
document.getElementById('m_ins').textContent = D.stats.ins;
document.getElementById('m_len').textContent = D.stats.len;
document.getElementById('lb1').textContent = D.plasmidLen + ' bp 全长质粒';
document.getElementById('lb2').textContent = '插入区 ' + D.insertStart + '–' + D.insertEnd + ' bp';
const bp = (i)=> i/D.plasmidLen*100;
document.getElementById('insr').style.left  = bp(D.insertStart)+'%';
document.getElementById('insr').style.width = bp(D.insertEnd-D.insertStart)+'%';

function render(){
  const w = +document.getElementById('w').value;
  document.getElementById('wv').textContent = w + ' bp/行';
  const R=[],Q=[],P=[],C=[];
  for(let i=0;i<D.insert.length;i++){
    R.push(D.insert[i]); Q.push(D.query[i]);
    const isSub = D.insert[i]!=='-' && D.query[i]!=='-' && D.insert[i]!==D.query[i];
    const isDel = D.insert[i]!=='-' && D.query[i]==='-';
    const isIns = D.insert[i]==='-' && D.query[i]!=='-';
    C.push(isSub?1:isDel?2:isIns?3:0);
  }
  let out='';
  for(let i=0;i<R.length;i+=w){
    const end=Math.min(i+w,R.length);
    const startPos = (D.refpos[i]!==null?D.refpos[i]: (i>0&&D.refpos[i-1]!==null?D.refpos[i-1]+1:0));
    let html_r='',html_q='',html_c='';
    for(let k=i;k<end;k++){
      const cls = C[k]===1?'sub':C[k]===2?'del':C[k]===3?'ins':'';
      const rr=R[k],qq=Q[k];
      html_r += cls?`<span class="${cls}">${rr}</span>`:rr;
      html_q += cls?`<span class="${cls}">${qq}</span>`:qq;
    }
    out += `<div style="color:#c3bdb5">pos ${startPos+1}</div>`;
    out += `<div><span class="ruler">参考 </span>${html_r}</div>`;
    out += `<div><span class="ruler">实测 </span>${html_q}</div>\n`;
  }
  document.getElementById('track').innerHTML = out;
}
document.getElementById('w').addEventListener('input',render);
// 差异表
let rows='<table class="diff"><tr><th>类型</th><th>参考位置</th><th>实测位置</th><th>参考</th><th>实测</th></tr>';
for(let i=0;i<D.insert.length;i++){
  const r=D.insert[i],q=D.query[i];
  if(r!=='-'&&q!=='-'&&r!==q) rows+=`<tr><td>替换</td><td class="mono">${D.refpos[i]+1}</td><td class="mono">${D.qrypos[i]+1}</td><td class="mono">${r}</td><td class="mono">${q}</td></tr>`;
  else if(r!=='-'&&q==='-') rows+=`<tr><td>缺失</td><td class="mono">${D.refpos[i]+1}</td><td class="mono">–</td><td class="mono">${r}</td><td class="mono">–</td></tr>`;
  else if(r==='-'&&q!=='-') rows+=`<tr><td>插入</td><td class="mono">–</td><td class="mono">${D.qrypos[i]+1}</td><td class="mono">–</td><td class="mono">${q}</td></tr>`;
}
rows+='</table>';
document.getElementById('dtable').innerHTML=rows;
render();
</script>
</body></html>