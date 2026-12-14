<!DOCTYPE html>
<html lang="zh"><head><meta charset="utf-8">
<title>reads 堆叠 - __SAMPLE__</title>
<style>
  :root{--bg:#faf9f7;--card:#fff;--line:#e7e2da;--ink:#3a3a3a;--muted:#9a958e;--accent:#8fb8de;}
  *{box-sizing:border-box}
  body{margin:0;background:var(--bg);color:var(--ink);
       font-family:-apple-system,"Segoe UI","PingFang SC","Microsoft YaHei",sans-serif;}
  .head{padding:16px 22px 6px;}
  h1{font-size:18px;font-weight:600;margin:0 0 4px;}
  .sub{color:var(--muted);font-size:13px;}
  .bar{padding:6px 22px 14px;display:flex;gap:10px;align-items:center;flex-wrap:wrap;}
  button{background:var(--card);border:1px solid var(--line);border-radius:9px;padding:6px 12px;
         font-size:13px;color:#5a564f;cursor:pointer;}
  button:hover{border-color:var(--accent);color:var(--ink);}
  #igv{background:#fff;border-top:1px solid var(--line);}
  .note{font-size:12px;color:var(--muted);padding:8px 22px 30px;}
</style></head>
<body>
  <div class="head">
    <h1>reads 堆叠查看 · __SAMPLE__</h1>
    <div class="sub">参考 = 按指定起点线性化的设计序列（__LEN__ bp）｜ 拖动/滚轮缩放 ｜ 数据已内嵌，双击即开，无需服务器</div>
  </div>
  <div class="bar">
    <button onclick="igv.browser.search('design_linear:__START__-__END__')">跳到插入区</button>
    <button onclick="igv.browser.search('design_linear')">看全长</button>
  </div>
  <div id="igv"></div>
  <div class="note">比对: minimap2 map-ont。蓝色系=reads（按链着色）。</div>

__IGV_TAG__
<script>
const FASTA_URL = "__FASTA_URI__";
const BAM_URL   = "__BAM_URI__";
const INDEXED    = __INDEXED__;
const options = {
  reference: { id: "design_linear", name: "设计序列", fastaURL: FASTA_URL, indexed: !INDEXED },
  locus: "design_linear:__START__-__END__",
  showNavigation: true, showRuler: true, showIdeogram: false,
  tracks: [{
    name: "reads vs 设计", url: BAM_URL, indexed: INDEXED,
    type: "alignment", format: "bam", height: 460,
    displayMode: "EXPANDED", colorBy: "strand"
  }]
};
igv.createBrowser(document.getElementById("igv"), options);
</script>
</body></html>
