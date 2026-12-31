"""Summarise only certified interval enclosures; preserve all unresolved labels."""
from pathlib import Path
from decimal import Decimal as D
from statistics import median
import json,csv
from collections import Counter
def read(p):
 with open(p+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def save(p,rows):
 with open(p+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def data(p):return json.loads(Path(p).read_bytes(),parse_float=D)
def box(a):
 if a.get('empty'):return None
 l,r=a['sides']
 return [l['outer'],l['inner']['m'],r['inner']['m'],r['outer']]
def gap(a,b):
 l=max(D(0),a[0]-b[1],b[2]-a[3]);r=max(D(0),a[1]-b[0],b[3]-a[2])
 return l,r
def width(q):return [q[2]-q[1],q[3]-q[0]]
def classify(w,k=1):
 return 'yes'if w[0]>=k else ('no'if w[1]<k else 'uncertain')
def main():
 ref=data('source/observations.json');G=data('grid.json')
 checked=read('checked');ck={(v['model'],int(v['id'])):v for v in checked}
 assert len(ck)==376
 pp=read('portable_bounds');rows=[];obs=[];fixed=[]
 old=read('source/compression')
 baseline={int(a['id'])for a in read('source/widths') if a['limits']=='main' and a['mode']=='F' and a['status']=='ok'}
 for i,v in enumerate(ref,1):
  assert v['id']==G[i-1]['id']==int(old[i-1]['id'])==i
  full,sel,nine,fix=[box(data('final/'+t+str(i)+'.json'))for t in ['full','sel','nine','fixed']]
  rc=pp[i-1]
  assert list(map(D,[rc[k]for k in 'min_outer min_inner max_inner max_outer'.split()]))==full
  assert int(rc['saved'])==int(ck['full',i]['readings'])
  q=G[i-1]
  oldpair=[D(old[i-1][a])for a in ('low','high')]
  jdiff=max(abs(q[k][b]['m']-oldpair[b])for k in ('oldsel','oldfull') for b in (0,1))
  st=gap(full,sel);sn=gap(full,nine);w=width(full)
  ex=gap([oldpair[0],oldpair[0],oldpair[1],oldpair[1]],full)
  label='incompatible' if not fix else 'feasible'
  prev=i in baseline
  assert not prev or fix is not None
  f=width(fix)if fix else ('','')
  rows.append(dict(id=i,group=v['group'],tol=v['tol'],edge=v['edge'],H0=v['H0'],old_saved=len(v['sel']),saved=rc['saved'],baseline_replay=jdiff,
    full_min_outer=full[0],full_min_inner=full[1],full_max_inner=full[2],full_max_outer=full[3],width_lower=w[0],width_upper=w[1],width2=classify(w,2),
    sel_min_outer=sel[0],sel_min_inner=sel[1],sel_max_inner=sel[2],sel_max_outer=sel[3],loss_lower=st[0],loss_upper=st[1],loss1=classify(st),
    nine_min_outer=nine[0],nine_min_inner=nine[1],nine_max_inner=nine[2],nine_max_outer=nine[3],nine_loss_lower=sn[0],nine_loss_upper=sn[1],nine1=classify(sn),
    expansion_lower=ex[0],expansion_upper=ex[1],fixed1_prior=int(prev),fixed1_grid=int(all(q['fixed'])),fixed1_status=label,fixed1_width_lower=f[0],fixed1_width_upper=f[1],
    fixed1_width2=classify(f,2)if fix else 'empty'))
  if fix:fixed.append(f)
 save('results',rows)
 for key in ('loss1','width2','nine1','fixed1_width2'):
  a=[v for v in rows if v[key]=='yes'];n=Counter(v['group']for v in a)
  print(key,len(a),Counter(n.values()),'undecided',sum(v[key]=='uncertain'for v in rows))
 keys=['id','group','tol','edge','old_saved','saved','loss_lower','loss_upper','loss1','nine_loss_lower','nine_loss_upper','width_lower','width_upper','width2','fixed1_status','fixed1_width2']
 save('结果速查',[dict(zip('归档号 组号 主容差 边界标志 旧留存数 新留存数 旧选点损失下界 旧选点损失上界 是否至少1度 等距损失下界 等距损失上界 完整宽度下界 完整宽度上界 宽度是否至少2度 固定百分之一 固定百分之一宽度至少2度'.split(),[{'no':'否','yes':'是','uncertain':'未决','empty':'不适用','feasible':'相容','incompatible':'不相容'}.get(v[k],v[k])for k in keys]))for v in rows])
 print('Full 1%:',len(fixed),'before',len(baseline),'additional',[v['id']for v in rows if not v['fixed1_prior'] and v['fixed1_status']=='feasible'])
 print('Max fixed difference',max(v['baseline_replay'] for v in rows))
 print('Old fixed subset prior:',sum(v['fixed1_width2']=='yes'and v['fixed1_prior']for v in rows))
 print('old/nine count',Counter((v['loss1'],v['nine1'])for v in rows))
 print('parts',sum(int(v['parts'])for v in checked),'new saved',sum(int(v['saved'])for v in rows))
 print('notes',[(v['id'],v['saved'])for v in rows if v['id']in (33,36,47)])
if __name__=='__main__':main()
