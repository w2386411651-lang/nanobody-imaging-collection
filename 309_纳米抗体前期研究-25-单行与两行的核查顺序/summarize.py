"""Derive reader-facing summaries and min-max paths, preserving proof endpoints."""
from paths import read,dump,Path,F,unpack
from refine import table
import csv,json,io
from collections import Counter
def fr(z):return float(F(z))
def report(k,tab,result,rows,model):
 n=len(rows);p={unpack(s):[F(z[model][t])for t in ['lo','hi']]for s,z in tab.items()}
 delta=F(result['span'])
 def best(keys):
  return [min(p[s][u]for s in keys)for u in (0,1)]
 d1,d2=[[F(v)for v in result[t]]for t in ['one','two']]
 series=[];plans=[]
 for i in range(n):
  a=p[i,];pairs=[v for v in p if i in v and len(v)==2]
  b=best(pairs)
  costs=[max(F(0),a[j]-d1[1-j],b[j]-d2[1-j])for j in (0,1)]
  plans.append(costs)
  series.append(dict(sheet=rows[i][1],x=float(F(rows[i][0])),p=float(a[1]),q=float(b[1]),h=float(costs[1]),
                  companions=[next(t for t in s if t!=i)for s in pairs if p[s][0]<=b[1]]))
 def positions(ids):return [rows[i][1]for i in ids]
 z=result
 lo,hi=map(F,z['H']);penlo,penhi=map(F,z['penalty'])
 possible=[j for j,a in enumerate(plans) if a[0]<=hi]
 if not possible:raise ValueError(k)
 if z['status']=='split':
  assert len(z['first'])==1 and len(z['pair'])==1
  assert lo>0 and penlo>0
 x=dict(series=series,name=k,state=z['status'],first=[s[0]for s in z['first']],pair=z['pair'],both=possible,
    base=fr(z['base'][1]),one=fr(d1[1]),two=fr(d2[1]),span=float(delta),gap=fr(penlo),H=fr(lo),lock=fr(z['lock'][1]),
    percent=fr(lo/delta)*100,guarantee=int(lo*500>delta)+int(lo*50>delta))
 return x
def main():
 D=read('estimates');out={};summary={}
 f=io.StringIO();c=csv.writer(f)
 c.writerow(['分析','系列','位置数','错开','全保留误差上界','一行最优上界','两行最优上界','坚持首选上界','坚持首选增量下界','两步折衷代价下界','折衷占原始读数跨度百分比','可能最优单行工作表行号','可能最优两行工作表行号','折衷首选候选行号'])
 order=['main_raw','main_mean','main_base','extra_raw','journal_raw','shen_raw','repo_raw','old_raw']
 for tag in order:
  proof=read('proof/'+tag);group,mode=tag.split('_');src=table(group)
  for m in ('mix','single')if mode=='raw'else ('mix',):
   name=tag+'_'+m
   block=out[name]=[]
   for k,v in D[tag].items():
    a=report(k,proof[k],v[m],src[k],m)
    block.append(a)
    def rows(s):return ' + '.join(str(src[k][i][1])for i in s)
    c.writerow([name,k,len(src[k]),'是'if a['state']=='split'else '否',*[a[key]for key in ['base','one','two','lock','gap','H','percent']],
       rows(a['first']), ' / '.join(rows(p)for p in a['pair']),rows(a['both'])])
   yes=[v for v in block if v['state']=='split'];assert not any(v['state']=='open'for v in block)
   summary[name]=dict(curves=len(block),split=len(yes),at_0_1_pct=sum(q['guarantee']>=1 for q in yes),
                    at_1_pct=sum(q['guarantee']==2 for q in yes),labels=[v['name']for v in yes])
 dump('summary.json',summary);dump('display.json',out)
 Path('overview.csv').write_bytes(f.getvalue().encode('utf-8-sig'))
 for v in out['main_raw_mix']:
  if v['state']=='split':
   print(v['name'],v['both'],[v['series'][i]['sheet']for i in v['both']],v['series'][v['first'][0]]['companions'],1-v['H']/v['gap'])
if __name__=='__main__':main()
