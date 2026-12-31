"""Earlier, fixed tab selections. No nonlinear curve fits are used in extraction."""
from extract import dump,Path,sha256,json,sheet,curve,series
from read_cftr import load
from itertools import combinations
from fractions import Fraction as F
from string import ascii_uppercase as AZ
def get(n):return json.loads(Path(n+'.json').read_bytes())
def prepare():
 assert __debug__
 jobs=[];groups={};raw={}
 def pair(g,x,y):jobs.append((g,x,y))
 def allp(g,ids):
  for a,b in combinations(ids,2):pair(g,a,b)
 U=[curve('52947','Fig 1b','U'+str(i),'A',4,9,c)for i,c in enumerate(['BCD','EFG','HIJ','KLM','NOP'])]
 for k in U[:4]:pair('target',U[4],k)
 allp('background',U[:4])
 groups['all_U']=U;groups['background_U']=U[:4];groups['three_and_target']=U[1:]
 for n,m in enumerate('ABCDeFGH'):
  j=2 if m not in 'CD'else 3
  ids=[curve('72093','Sup Figure 5'+m,'M'+m.upper()+lab,'A',j,j+(5 if n<4 else 11),cols)for lab,cols in zip('TV',['BC','DE'])]
  pair('blank'if m in 'DH'else 'vector',*ids)
 def put(k,data):
  assert k not in raw
  assert len(data)>=5 and F(data[0][0])==0 and [F(x)for x,j,y in data]==sorted(set(F(x)for x,j,y in data))
  raw[k]=data
 direct=list(series)
 pos=[curve('49000','Figure1d','P'+str(i),'B',5,12,c,1,True)for i,c in enumerate('CFILOR')]
 allp('positive',pos);groups['P']=pos
 for k,v in series.items():
  put(k,[(x,i,list(d.values()))for x,i,d in v['points']])
  if k in direct:
   ids=[]
   for c in v['ys']:
    put(k+c,[(x,i,[d[c]])for x,i,d in v['points']if c in d])
    ids.append(k+c)
   allp('repeat',ids)
   if len(ids)==3:groups['cols_'+k]=ids
 data,mapping=load()
 for k in ['D12','T2a','T27','T4','T8','G3a']:
  ids=[]
  for s in 'BC':
   a=[k+j+s for j in '123'];ids.extend(a)
   for j,n in zip('123',a):put(n,data[f'A_{k}_{j}_{s}'])
   groups[k+'_'+s]=a;allp('cftr_repeat',a)
  groups[k+'_all']=ids
  for j in '123':pair('cftr',k+j+'B',k+j+'C')
 assert len(jobs)==118 and len(groups)==27
 dump('cohort.json',dict(series=raw,jobs=jobs,groups=groups,columns={k:{x:v[x]for x in ['source','sheet','ys','log']}for k,v in series.items()}))
 print(len(raw),len(jobs),len(groups))
if __name__=='__main__':prepare()
