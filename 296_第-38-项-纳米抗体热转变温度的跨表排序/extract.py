"""Rebuild anonymous numerical inputs from pinned sources, without running notebooks."""
from pathlib import Path
import json,csv,hashlib,sys,numpy as np
import openpyxl
def fixed(p,sha):
 assert hashlib.sha256(p.read_bytes()).hexdigest()==sha,p
 return p
def get(base):
 f=Path(base)
 W=fixed(f/'Prom_2deg_Patricks.xlsx','8efef4e77e15c04abfd3a3250e97e608bcc10e7ed58c2ef54faf6fb0e6976569')
 F=fixed(f/'patrick_ratio_fitting.csv','de0299dd6588393170818982d157dc3f8b75cac32e188f62e3cb7289c721d308')
 G=fixed(f/'dataset_640.csv','30be533c262acea2575f385c87656dd9b4956abaea1c1a9e7817fe7e926eb059')
 J=fixed(f/'NbThermo_database.json','e13694e66b6cde9983eacbaad4cbfeeecfc9a6f9ce4790f7eb2e00b609caebab')
 P=fixed(f/'numeric.npz','9aa7adcd79c52ceae7c4c1029de6a8039527998611cdb638db901ee268653cfc')
 from_db=f/'database.json'
 if from_db.exists():
  other=json.loads(fixed(from_db,'034ca70c553680690310b03fafc891dea3ed547483f200460a443d264bafdae8').read_bytes())
  def keys(table):
   return {v['id']:(v['Info'],v['Tm'])for v in table if str(v['Info']['Reference']['DOI']).endswith('26338-z')}
  assert keys(other)==keys(json.loads(J.read_bytes()))and len(keys(other))==67
  print('67 Kunz IDs checked across both snapshots')
 w=openpyxl.load_workbook(W,read_only=True,data_only=True)
 rows=list(csv.reader(F.open(encoding='utf-8-sig')))[1:]
 tab=list(csv.DictReader(G.open(encoding='utf-8-sig')))
 db=json.loads(J.read_text(encoding='utf-8-sig'))
 z=np.load(P,allow_pickle=False)
 Q=[list(w[n].values) for n in ['330nm','350nm','Ratio']]
 assert all(q[:2]==Q[0][:2]for q in Q)
 labels=list(Q[0][1][2:])
 assert len(set(labels))==len(rows)==6 and [r[0]for r in rows]==labels and len(set(r[1] for r in rows))==6
 m=np.array([q[3:] for q in Q],float)
 assert m.shape==(3,865,8) and np.all(np.isfinite(m)) and np.all(m>0)
 assert np.all(m[:,:,:2]==m[0,:,:2])and min(np.diff(m[0,:,1]))>0
 x=m[0,:,1];out=[]
 for i,(a,b,t,y) in enumerate(rows):
  v=[r for r in tab if r['name']==b];assert len(v)==1
  v=v[0];assert v['source']=='stAbPred_patrick'
  j=v['id'].split('.')[-1]
  q=[r for r in db if r['id']==j];assert len(q)==1
  q=q[0];assert q['Info']['Name']['value']==b and '26338-z'in q['Info']['Reference']['DOI']
  A,B,R=m[:,:,i+2]
  pred=[]
  for k in range(1,95):
   old=z['r'+str(k)]
   vals=np.array([np.interp(x,old[0],ch)for ch in old[1:3]])
   delta=np.max(np.abs(vals/vals.mean(1,keepdims=True)-np.array([A/A.mean(),B/B.mean()])))
   pred.append(float(delta))
  out.append(dict(id=i+1,new=a,old=b,nbi=j,cap=int(Q[0][0][i+2]),reported=float(t),S2=float(y),NM=float(v['tm']),NB=float(q['Tm']['nanoDSF']['value']),r_gap=float(np.max(abs(B/A/R-1))),nearest=min(pred),near_id=int(np.argmin(pred)+1),X=x.tolist(),A=A.tolist(),B=B.tolist(),R=R.tolist()))
  print({k:v for k,v in out[-1].items()if k not in 'XABR'})
 rest=[]
 for num,v in enumerate(tab,1):
  if v['source']!='stAbPred_patrick'or v['name']in {r['old']for r in out}:continue
  key=v['id'].split('.')[-1] if '/NbThermo.'in v['id']else None
  hits=[q for q in db if q['id']==key]
  if key==None:
   rest.append([num,'',None,None,'no_ID']);continue
  assert len(hits)==1
  q=hits[0]
  assert q['Info']['Name']['value']==v['name'] and q['Info']['Reference']['DOI'].endswith('26338-z')
  y=q['Tm']['nanoDSF']['value']
  rest.append([num,key,float(v['tm']) if y!=None else None,y,'ok' if y!=None else 'missing'])
 assert len(rest)==58 and len({k for _,k,*a in rest})==58
 aux=Path('source/other.json')
 aux.write_text(json.dumps(rest,separators=(',',':')),encoding='utf8')
 print(hashlib.sha256(aux.read_bytes()).hexdigest())
 path=Path('source/raw.json')
 path.write_text(json.dumps(out,allow_nan=False,separators=(',',':')),encoding='utf8')
 print(hashlib.sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':get(sys.argv[1])
