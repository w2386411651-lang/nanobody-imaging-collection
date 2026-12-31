"""Build a single offline chart from the aggregate result. No web dependencies."""
from pathlib import Path
import json
import sys
from fractions import Fraction as F

ROOT = Path(__file__).resolve().parent
KEYS = ['pooled','within','cross','drop_only_mono_N']


def extract(result):
    vals = {}
    for key in KEYS:
        rows = []
        for sign in ('-1','0','1'):
            item=result['imaging'][sign]
            rows.append([float(F(x)) for x in [
                item['delta'][key]['auc'], *item['hypothetical_tps_tie_breaking'][key]]])
        vals[key]=rows
    return json.dumps(vals, separators=(',',':'))


HTML = r"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>NM-01 的排序优势来自哪些比较？</title>
<style>
:root{--ink:#122f3b;--quiet:#45616a;--cool:#007f78;--rust:#ae4723;--line:#d3dfdf}
*{box-sizing:border-box}
body{margin:0;background:#f6f8f6;color:var(--ink);font:16px/1.65 "Segoe UI","Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main{width:min(1020px,94%);margin:30px auto}
header{display:flex;align-items:center;justify-content:space-between;border-bottom:1px solid #93acaf;padding:0 0 12px;font-size:13px;color:var(--quiet);letter-spacing:.04em}
header b{letter-spacing:.09em;color:var(--cool)}
h1{font-size:clamp(25px,4vw,38px);letter-spacing:-.035em;line-height:1.3;margin:24px 0 10px}
p{margin:8px 0} .intro{max-width:920px;color:var(--quiet)}
.lead{display:grid;grid-template-columns:1fr 1fr;gap:32px;margin:22px 0 20px}
.lead div{border-left:4px solid var(--cool);padding-left:16px}
.lead div:last-child{border-color:var(--rust)}
.lead b{display:block;line-height:1.25;font-size:22px;margin-bottom:5px}
.lead span{font-size:14px;color:var(--quiet)}
section{background:white;border:1px solid var(--line);border-radius:8px;padding:20px 28px}
.tools{display:flex;flex-wrap:wrap;gap:15px 38px;border-bottom:1px solid var(--line);padding-bottom:16px}
fieldset{padding:0;border:0;margin:0;min-width:0}
legend{font-size:14px;font-weight:600;padding:0 0 7px}
.options{display:flex;flex-wrap:wrap;gap:5px}
label{position:relative;cursor:pointer}
label input{opacity:0;position:absolute;margin:0}
label span{display:block;padding:5px 13px;font-size:14px;border-radius:4px;background:#edf3f3;color:#304c56}
label input:checked+span{background:var(--ink);color:white}
label input:focus-visible+span{outline:3px solid #e3a966;outline-offset:2px}
.key{display:flex;gap:6px;align-items:center;justify-content:space-between;color:var(--quiet);font-size:13px;margin:14px 0 3px}
.key strong{font-size:15px;color:var(--ink)}
.row,.axis{display:grid;grid-template-columns:194px 1fr 172px;gap:14px;align-items:center}
.row{border-bottom:1px solid #edf0f0}
.row b{font-size:15px}
.row small{display:block;font-size:12px;color:var(--quiet)}
.plot{height:62px;position:relative;background:linear-gradient(to right, #fff6f1 0 40%,#eff8f6 40% 100%)}
.tick{position:absolute;background:#dbe6e5;height:100%;width:1px;top:0}
.zero{background:#6d8187;width:1.5px}
.track{position:absolute;height:7px;top:calc(50% - 3.5px);background:currentColor}
.track:after,.track:before{content:"";width:11px;height:11px;position:absolute;border-radius:50%;background:currentColor;top:-2px}
.track:before{left:-5.5px}.track:after{right:-5.5px}
.axis{margin:4px 0 12px}
.scale{position:relative;font:13px/1.4 "Segoe UI",sans-serif;color:var(--quiet);height:19px}
.scale i{position:absolute;transform:translateX(-50%);font-style:normal}
output{text-align:right;font-size:16px;font-weight:600;white-space:nowrap}
#explain{background:#f0f5f5;border-radius:4px;padding:12px 14px;font-size:15px;min-height:68px}
.note,footer{color:var(--quiet);font-size:13px}
footer{margin:13px 0} a{color:var(--cool)}
@media(max-width:760px){
 main{margin:17px auto;width:92%}header{font-size:11px;letter-spacing:0}header b{letter-spacing:0}
 section{padding:16px 14px}.lead{grid-template-columns:1fr;gap:14px;margin:18px 0}
 .lead b{font-size:18px}.lead div{padding-left:12px}
 .row{grid-template-columns:1fr auto;gap:6px;padding:10px 0 0}
 .row b{font-size:14px}output{grid-column:2;grid-row:1;font-size:14px}
 .plot{grid-column:1/-1;grid-row:2;height:38px;margin:0 11px}
 .axis{display:block;margin:4px 11px 12px}.key{flex-wrap:wrap}.scale{font-size:11px}
 label span{font-size:13px;padding:6px 10px}.intro{font-size:15px}.key strong{display:block;width:100%}
}
@media print{body{background:white}main{width:100%;margin:0}*{print-color-adjust:exact}.tools label:not(:has(:checked)){display:none}}
</style></head>
<body><main>
<header><b>PECan　/　NM-01</b><span>探索性二次分析　·　2026.12.24</span></header>
<h1>NM-01 的排序优势来自哪些比较？</h1>
<p class="intro">在 13 名可评估患者中，10 人在第 9 周出现代谢应答，3 人未应答。将应答者与未应答者两两比较，基线评分较高的是应答者就记 1 分，同分记半分。总分除以比较数即为 AUC。</p>
<div class="lead">
<div><b>30 对比较中，影像多得 4 至 5 分</b><span>按论文公布的整数评分，NM-01 得 25 至 26 分，组织 PD-L1 评分（TPS）得 21 分。</span></div>
<div><b>其中 4 分来自 6 对比较</b><span>6 名联合治疗应答者分别与同一名单药未应答者比较。影像得 5 分，组织得 1 分。</span></div>
</div>
<section aria-label="排序比较">
<div class="tools">
<fieldset><legend>影像图中一对近乎重合的读数</legend><div class="options">
<label><input type="radio" name="sign" value="all" checked><span>全部可能</span></label>
<label><input type="radio" name="sign" value="0"><span>应答者低</span></label>
<label><input type="radio" name="sign" value="1"><span>相同</span></label>
<label><input type="radio" name="sign" value="2"><span>应答者高</span></label>
</div></fieldset>
<fieldset><legend>组织评分的 6 对同分比较</legend><div class="options">
<label><input type="radio" name="ties" value="exact" checked><span>按原文同分</span></label>
<label><input type="radio" name="ties" value="free"><span>假设可分出高低</span></label>
</div></fieldset></div>
<div class="key"><strong>AUC 差值　NM-01 减去 TPS</strong><span>← 组织排序较好　　　影像排序较好 →</span></div>
<div id="chart" aria-live="polite"></div>
<div class="axis"><div></div><div class="scale"></div></div>
<p id="explain" aria-live="polite"></p>
<p class="note">圆点表示单一结果，横线连接所选假设下的上下界，区间内不一定每个值都能取得。范围不代表置信区间。前两条摘要始终按论文公布的整数评分计算。</p>
</section>
<footer>治疗分为帕博利珠单抗单药和联合化疗两大类。30 对比较共用患者。分层及删除分析为事后探索，不足以判定临床优越性。<br>数据来源为 <a href="https://www.nature.com/articles/s41416-025-02991-w#Fig3" rel="noreferrer">Hughes 等，British Journal of Cancer，2025</a> 图 3、补图 2 和补表 1。</footer>
<noscript>请打开同目录的研究结果.md 查看完整静态结果。</noscript>
</main>
<script>
const data=__VALUES__;
const labels=[
 ['pooled','合并全部患者','30 对'],
 ['within','同一治疗大类','16 对 · 按比较数加权'],
 ['cross','跨治疗大类','14 对'],
 ['drop_only_mono_N','去掉单药未应答者','20 对 · 剩余 12 人']
];
const el=s=>document.querySelector(s);
const level=x=>40+200*x;
const ticks=[-0.2,-0.1,0,0.1,0.2,0.3];
const fmt=(v,k=4)=>v===0?'0':(v<0?'−':'+')+Number(Math.abs(v).toFixed(k));
el('.scale').innerHTML=ticks.map(t=>'<i style="left:'+level(t)+'%">'+fmt(t)+'</i>').join('');
function render(){
 const ix=el('input[name=sign]:checked').value;
 const free=el('input[name=ties]:checked').value==='free';
 const ranges={};
 el('#chart').innerHTML=labels.map(([k,name,n])=>{
  const pts=data[k].filter((v,i)=>ix==='all'||Number(ix)===i).flatMap(v=>free?v.slice(1):v.slice(0,1));
  const a=Math.min(...pts),b=Math.max(...pts);
  ranges[k]=[a,b];
  const color=a>=0?'var(--cool)':b<=0?'var(--rust)':'var(--ink)';
  const title=a===b?fmt(a):fmt(a)+' 至 '+fmt(b);
  const grid=ticks.map(t=>'<span class="tick '+(t===0?'zero':'')+'" style="left:'+level(t)+'%"></span>').join('');
  return '<div class="row"><div><b>'+name+'</b><small>'+n+'</small></div><div class="plot" aria-hidden="true">'+grid+
   '<span class="track" style="color:'+color+';left:'+level(a)+'%;width:'+((b-a)*200)+'%"></span></div><output style="color:'+color+'">'+title+'</output></div>';
 }).join('');
 const [a,b]=ranges.drop_only_mono_N;
 const part=b<0?'去掉单药组唯一未应答者后，组织评分排在前面。':a===0&&b===0?'去掉单药组唯一未应答者后，两项评分持平。':'去掉单药组唯一未应答者后，影像至多与组织评分持平。';
 el('#explain').textContent=free?'假设这 6 对同分可以任意分出高低，合并比较仍有利于影像，但同类治疗内及删去单药未应答者后的结果均可反向。这是为检验结论而作的假设，原文没有提供更细评分。':part+'跨治疗大类贡献了合并净增分的 '+['100%','88.9%','80%','80% 至 100%'][ix==='all'?3:Number(ix)]+'。不能据此推断是哪种治疗造成了差异。';
}
document.querySelectorAll('input').forEach(x=>x.addEventListener('change',render));render();
</script></body></html>"""


def build():
    return HTML.replace('__VALUES__',extract(json.loads((ROOT/'results.json').read_text(encoding='utf-8'))))+'\n'


if __name__ == '__main__':
    target=ROOT/'index.html'
    if '--check' in sys.argv:
        if target.read_text(encoding='utf-8')!=build():
            raise ValueError('The chart differs from the computed version.')
        print('PASS. Chart matches aggregate results.')
    else:
        target.write_text(build(),encoding='utf-8')
