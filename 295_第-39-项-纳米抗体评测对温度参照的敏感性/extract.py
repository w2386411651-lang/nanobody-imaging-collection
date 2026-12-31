"""Read only pinned public grading records. No source program is imported."""
from pathlib import Path
import csv,json,sys,hashlib,gzip
import numpy as np
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,obj):
 buf=json.dumps(obj,separators=(',',':'),allow_nan=False).encode()
 Path(p).write_bytes(gzip.compress(buf,compresslevel=6,mtime=0))
def grouping(groups):
 # Labels already in order of first occurrence. This shuffle restarts within each group.
 R=[]
 for seed in (0,42,100):
  y=np.empty(640,int);start=0
  for k in sorted(set(groups)):
   ix=[j for j,g in enumerate(groups)if g==k]
   t=np.sort(np.arange(start,start+len(ix))%3)
   np.random.RandomState(seed).shuffle(t);y[ix]=t;start+=len(ix)
  assert sorted(np.bincount(y))==[213,213,214] and start==640
  R.append(y.tolist())
 return R
def extract(d):
 manifest=json.loads(Path('source/manifest.json').read_bytes())
 def path(name):
  p=d/name;assert digest(p)==manifest[name]['sha256'],name
  return p
 def rows(name,cols=None):
  with path(name).open(encoding='utf-8-sig') as f:return [r if cols==None else {k:r[k]for k in cols}for r in csv.DictReader(f)]
 tab=rows('dataset_640.csv',['id','tm','exp_method','name','source'])
 strat='expmeth_clust_kmedoids_blosum'
 fig=rows('results_pred_ens_indiv_exp.csv',['id','tm','exp_method',strat,'pred'])
 assert len(set(v['id']for v in tab))==len(tab)==len(fig)==640
 groups={};G=[];Y=[];pred=[];names=[];ref=[]
 for a,b in zip(tab,fig):
  i,t=b['id'].rsplit('_',1);assert a['id']==i and float(t)==float(a['tm'])==float(b['tm'])and a['exp_method']==b['exp_method']
  G.append(groups.setdefault(b[strat],len(groups)));Y.append(float(t))
 def match(V):
  assert len(V)==640 and all(a['id']==b['id']and float(a['tm'])==float(b['tm'])for a,b in zip(V,fig))
 def add(name,V,c,score):
  P=np.array([s[c].split('_')for s in V],float)
  assert P.shape==(640,3)and np.isfinite(P).all()
  names.append(name);pred.append(P.T.tolist());ref.append(score)
 metrics=['spearman','mae','pearson','sdr']
 for reg in ['GPR','LightGBM','RF','SVR','elasticnet','huber','ridge']:
  V=rows(reg+'_pred.csv');match(V)
  R=[r for r in rows(reg+'_perf.csv')if r['strat_method']==strat]
  assert len(R)==8 and len(set(r['embeddings']for r in R))==8
  for r in R:
   e=r['embeddings']
   add(reg+'/'+e,V,e+'_'+strat,[float(r[p+k+'_test'])for p in ['mean_','std_']for k in metrics])
 for group,count in [('div_emb',8),('div_reg',7),('true_top',8)]:
  for typ in ['ave','stack']:
   f='ens_no_mean_spearman_'+('ave_'if typ=='ave'else '')+group+'.csv'
   P=rows('pred_'+f);R=rows(f)
   assert len(P)==640 and len(R)==count
   if typ=='ave':match(P)
   for i,r in enumerate(R,1):
    if typ=='ave':
     c='ave_top_'+str(i);assert r['method']==c
     score=[float(r[p+k])for p in ['','std_']for k in metrics]
    else:
     c='ridge_tm_'+str(i);assert r['method']+'_'+r['trial']==c
     score=[float(r[p+('std_ratio'if k=='sdr'else k)+'_test'])for p in ['fin_','std_']for k in metrics]
    add(typ+'/'+group+'/'+str(i),P,c,score)
    if group=='div_emb'and typ=='stack'and i==4:
     assert max(abs(np.mean(pred[-1],axis=0)-np.array([float(b['pred'])for b in fig])))<1e-9
 alt=[];T=[]
 for line,j,x,y,status in json.loads(path('other.json').read_bytes()):
  if status!='ok':continue
  assert tab[line-1]['id'].endswith('/NbThermo.'+j)and tab[line-1]['source']=='stAbPred_patrick'and x==Y[line-1]
  alt.append(line-1);T.append(y)
 assert len(alt)==47
 for r in json.loads(path('raw.json').read_bytes()):
  ix=[i for i,t in enumerate(tab)if t['name']==r['old']and t['id'].endswith('/NbThermo.'+r['nbi'])]
  assert len(ix)==1 and Y[ix[0]]==r['NM']
  alt.append(ix[0]);T.append(r['NB'])
 assert len(set(alt))==53
 assert len(names)==len(set(names))==102
 print('different labels',sum(Y[i]!=t for i,t in zip(alt,T)),len(G),len(groups),len(pred))
 out=dict(names=names,groups=G,Y=Y,F=grouping(G),P=pred,ref=ref,ix=alt,T=T)
 dump('source/numbers.json.gz',out)
 print(digest(Path('source/numbers.json.gz')))
if __name__=='__main__':extract(Path(sys.argv[1]))
