from paths import read,Path,json,F
def build():
 D=read('display');S=read('summary');W=read('resolution')
 a=S['main_raw_mix']['labels'];b=S['main_raw_single']['labels']
 assert len(a)==len(b)==5 and len(set(a)&set(b))==1
 matrix=[]
 for name in ['D12','T2a','T27','T4','T8','G3a']:
  line=['<tr><td>'+name+'</td>']
  for tag in 'BC':
   for j in range(1,4):
    k=f'A_{name}_{j}_{tag}'
    col,t={0:('off','—'),1:('m','仅混合'),2:('s','仅单条'),3:('ms','两者')}[(k in a)+2*(k in b)]
    line.append(f'<td class="{col}">{t}</td>')
  matrix.append(''.join(line)+'</tr>')
 rr=[]
 for v in D['main_raw_mix']:
  if v['name']not in a:continue
  _,label,j,t=v['name'].split('_')
  rows=lambda p:'、'.join(str(v['series'][i]['sheet'])for i in p)
  outcome='<b>仍错开</b>'if v['name']!=W['nesting_counterexample']else '<span class="res">可消除</span>'
  rr.append(f"""<tr><td>{label}　{j} / {t}</td><td>{rows(v['first'])}</td><td>{rows(v['pair'][0])}</td><td>{v['gap']:.6f}</td><td>{outcome}</td></tr>""")
 h=Path('layout.html').read_text(encoding='utf8')
 h=h.replace('%%round%%',''.join(rr)).replace('%%matrix%%',''.join(matrix)).replace('%%data%%',json.dumps(D,separators=(',',':')))
 assert '%%' not in h
 Path('index.html').write_bytes(h.encode('utf-8'))
if __name__=='__main__':build()
