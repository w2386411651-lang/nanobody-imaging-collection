"""Build an offline figure. All interactive states use computed counts."""
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parent
HTML=r"""<!DOCTYPE html>
<html lang="zh-CN">
<head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>APN09 影像与组织 PD-L1 分档</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f4f5f1;color:#162e38;font:16px/1.65 "Segoe UI","Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}main{width:min(990px,92%);margin:24px auto 46px}header{color:#475e65;border-bottom:1px solid #bccdcd;font-size:13px;display:flex;justify-content:space-between;padding:0 0 12px;gap:10px}header b{color:#006961;letter-spacing:.07em}
h1{font-size:clamp(25px,3.6vw,36px);line-height:1.34;margin:22px 0 10px;letter-spacing:-.03em}h2{font-size:21px;margin:0 0 5px;line-height:1.4}p{margin:5px 0}.muted,footer{font-size:14px;color:#465e68}
.evidence{margin:20px 0 24px;display:grid;grid-template-columns:1fr 1.1fr;gap:34px;align-items:center}
.graph{border-top:3px solid #173e47;padding-top:10px}.number{font-weight:700;font-size:28px;line-height:1.2}
.stack{display:flex;gap:2px;margin:10px 0;color:white;text-align:center;font-size:14px;font-weight:600}
.stack div{padding:11px 0}.known{background:#4e6079;flex:244}.part{background:#047067;flex:134}
.calc{display:grid;grid-template-columns:1fr 1fr;gap:15px}.calc div{border-left:2px solid #89a5aa;padding-left:15px}.calc b{color:#006961;font-size:28px;display:block;line-height:1.4}
.box{border:1px solid #ccd8d7;border-radius:8px;background:white;padding:21px 27px}
.control{margin:12px 0 6px;display:flex;gap:16px;align-items:center;flex-wrap:wrap}
label{font-size:15px}label b{font-size:22px;color:#026961}input{accent-color:#006961}
input[type=range]{flex:1;min-width:142px;min-height:30px;cursor:pointer}
button{border-radius:4px;background:#edf3f3;color:#16414b;border:1px solid #d6e4e4;font:inherit;font-size:14px;padding:5px 10px;cursor:pointer}
button:hover{background:#daeaea}button[aria-pressed=true]{background:#16414b;color:white}
.buttons{display:flex;gap:7px;flex-wrap:wrap} .stress{display:flex;gap:6px;align-items:center;color:#3f555e;font-size:14px}input[type=checkbox]{width:17px;height:17px}
.row,.axis{display:grid;grid-template-columns:154px 1fr 127px;align-items:center;gap:12px}
.row{margin:14px 0}.row b{font-size:15px}.row small{display:block;color:#4c666e;font-size:12px}
output{font-size:18px;text-align:right;font-weight:bold}
.rail{position:relative;height:30px;background:repeating-linear-gradient(to right,#f2f5f5 0,#f2f5f5 calc(11.11111% - 1px),#d9e5e5 calc(11.11111% - 1px),#d9e5e5 11.11111%);border-left:1px solid #d9e5e5}
.bar,.range{position:absolute;inset:0 auto 0 0;background:currentColor}
.range{background:repeating-linear-gradient(115deg,currentColor 0 3px,transparent 3px 6px);opacity:.6}
.ticks{position:relative;height:20px}.ticks span{position:absolute;transform:translateX(-50%);font-size:12px;color:#445c64}
#note{padding:12px 16px;font-weight:600;background:#e9f4f1;color:#006159;margin:13px 0 10px;border-radius:4px}
#note.uncertain{color:#684a24;background:#fbf2e4}
#scale{display:grid;grid-template-columns:repeat(40,1fr);gap:2px;padding:8px 0 6px}
#scale button{height:19px;padding:0;background:#dce4e6;border:0;border-radius:2px}
#scale .yes{background:#00776a}#scale .current{outline:2px solid #162e38;outline-offset:1px}
footer{font-size:13px;margin-top:15px}a{color:#006a62}strong{color:#006961}
@media(max-width:730px){.evidence{grid-template-columns:1fr;gap:16px;margin:18px 0}header{font-size:12px}header b{letter-spacing:0}.box{padding:18px 14px}.row{grid-template-columns:1fr auto;gap:6px}.rail{grid-column:1/-1;grid-row:2;height:24px}.axis{display:block;margin:0 4px}.control{gap:7px}.stack{font-size:13px}.calc{gap:10px}.calc div{padding-left:10px}.calc b{font-size:24px}output{font-size:16px}.muted{font-size:13px}.buttons{width:100%;margin-bottom:4px}#scale{gap:1px}h2{font-size:19px}}
@media print{*{print-color-adjust:exact}body{background:white}main{margin:0;width:100%}}
</style></head>
<body><main>
<header><b>APN09　/　PD-L1</b><span>北京队列　·　探索性二次分析</span></header>
<h1>同一组织分档里，影像还能区分病理缓解吗？</h1>
<p>41 人接受手术，其中 27 人达到主要病理缓解（MPR），14 人未达到。从两组各取一人，缓解者的影像评分更高记 1 分，相同记半分。总分除以比较数就是 AUC。</p>
<div class="evidence">
<div class="graph"><span class="number">378</span> 对比较
<div class="stack"><div class="known">244 对跨档</div><div class="part">134 对同档</div></div>
<p class="muted">同档比较中，阴性 8 对，低阳性 78 对，高阳性 48 对。不同的比较会重复用到同一个人。</p></div>
<div><div class="calc"><div>影像至少得<b>331 分</b></div><div>同档至少得<b>87 分</b></div></div>
<p class="muted">假设论文的 0.88 是按这 41 人计算、四舍五入的经验 AUC。即使跨档 244 对全部排对，同档得分仍至少有 331 − 244 = 87 分，占 <strong>64.9%</strong>。这个结论对三档合计成立。</p></div>
</div>
<div class="box"><h2>两种方法都选前 <span id="titleN">16</span> 人，能选中几名缓解者？</h2>
<p class="muted">分别按基线 APN09 影像分和组织 PD-L1 档次从高到低排列。范围包含同分时所有可能的取舍。</p>
<div class="control"><label for="n">名额　<b id="slots">16</b> / 41</label>
<input type="range" min="1" max="40" step="1" value="16" id="n">
<div class="buttons"><button id="high">高阳性人数 16</button><button id="both">两档阳性人数 35</button></div>
</div>
<label class="stress"><input id="err" type="checkbox">允许每根影像柱的顶端上下偏移 6 像素</label>
<div aria-live="polite" id="plot"></div>
<div class="axis"><div></div><div class="ticks"></div></div>
<p id="note" aria-live="polite"></p>
<p class="muted">实色表示至少选中的人数，斜纹表示可能增加的人数。下方每格代表一种名额，点击即可查看。深绿色格表示影像下限高于组织上限。</p>
<div id="scale" role="group" aria-label="切换名额"></div>
<p class="muted" id="bands"></p></div>
<footer><b>解释范围</b>　手术患者的样本内排序。固定名额不一定对应单一检测界值。像素压力测试只用图形信息。9 人未手术，纳入全体 50 人后无法保证对“完成手术且达到 MPR”仍有排序优势。不能用作治疗选择依据。<br>数据来自 <a rel="noreferrer" href="https://link.springer.com/article/10.1007/s00259-025-07115-3">Zhou 等，2025</a> 的摘要、补表 1 和补图 3。</footer>
</main>
<script>
const rows=__DATA__;
const el=s=>document.querySelector(s);
const n=el('#n'),err=el('#err');
el('.ticks').innerHTML=Array.from({length:10},(_,i)=>'<span style="left:'+(i*100/9)+'%">'+(3*i)+'</span>').join('');
function select(k){n.value=k;render()}
function range(r){return err.checked?[r[4][0],r[5][1]]:r[1].slice(0,2)}
function draw(title,desc,vals,color){
 const [a,b]=vals;
 return '<div class="row" style="color:'+color+'"><div><b>'+title+'</b><small>'+desc+'</small></div><div class="rail"><div class="bar" style="width:'+a*100/27+'%"></div><div class="range" style="left:'+a*100/27+'%;width:'+(b-a)*100/27+'%"></div></div><output>'+(a===b?a:a+' 至 '+b)+' 人</output></div>';
}
const cells=rows.map(([k])=>{let btn=document.createElement('button');btn.addEventListener('click',()=>select(k));el('#scale').appendChild(btn);return btn});
function render(){
 const k=Number(n.value),row=rows[k-1],img=range(row),org=row[2];
 el('#slots').textContent=el('#titleN').textContent=k;
 el('#high').setAttribute('aria-pressed',k===16);el('#both').setAttribute('aria-pressed',k===35);
 el('#plot').innerHTML=draw('APN09 纳米抗体',err.checked?'原图 ±6 像素':'按图示精度',img,'#00756c')+draw('组织 PD-L1','阴性、低阳性、高阳性',org,'#4e6079');
 const lo=img[0]-org[1],hi=img[1]-org[0];
 el('#note').textContent=lo>0?'即使同分时最有利于组织评分，影像也至少多选中 '+lo+' 名缓解者。':lo===0?(hi===0?'两个名单选中的缓解者人数相同。':'影像可能多选中缓解者，也可能与组织评分持平。'):'只靠这些资料，无法保证影像在这个名额下选中更多缓解者。';
 el('#note').className=lo>0?'':'uncertain';
 const seg=[];
 rows.forEach((r,i)=>{
  const ok=range(r)[0]>r[2][1],b=cells[i];
  b.className=(ok?'yes ':'')+(k===i+1?'current':'');
  b.title='前 '+(i+1)+' 人'+(ok?'，影像至少多 1 人':'，无严格差距保证');
  b.setAttribute('aria-label',b.title);b.setAttribute('aria-pressed',i+1===k);
  if(ok){let tail=seg[seg.length-1];if(tail&&tail[1]===i)tail[1]++;else seg.push([i+1,i+1])}
 });
 el('#bands').textContent='能保证影像多选中缓解者的名额为 '+seg.map(([a,b])=>a===b?a:a+'–'+b).join(' 和 ')+' 人。';
}
n.addEventListener('input',render);err.addEventListener('change',render);
el('#high').onclick=()=>select(16);el('#both').onclick=()=>select(35);render();
</script></body></html>"""
def build():
    raw=json.loads((ROOT/'results.json').read_text(encoding='utf8'))['quotas']
    return HTML.replace('__DATA__',json.dumps(raw,separators=(',',':')))+'\n'
if __name__=='__main__':
    f=ROOT/'index.html'
    if '--check' in sys.argv:
        if f.read_text(encoding='utf8')!=build():raise ValueError('Chart differs')
        print('PASS: chart')
    else:f.write_text(build(),encoding='utf8')
