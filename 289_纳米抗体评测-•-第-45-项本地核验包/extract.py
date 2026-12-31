"""Offline record-ordinal and score-only extraction. Do not export molecular fields."""
import csv,io,sys,hashlib
from decimal import Decimal as D
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
def load(p,h):
 b=p.read_bytes();assert hashlib.sha256(b).hexdigest()==h,p
 return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def out(path,names,rows):
 s=io.StringIO();w=csv.writer(s,lineterminator='\n');w.writerow(names.split());w.writerows(rows)
 p=Path(path);b=s.getvalue().encode('utf-8-sig')
 if '--generate'in sys.argv:p.write_bytes(b)
 else:assert p.read_bytes()==b
def check(root,archive):
 order=load(Path('source/ordinals.csv'),'e105889ffbcb17437d151896fbce956ec09dc53ea65049aa34165ea5e7b7168a')
 ext=load(Path('source/external.csv'),'ed3746bb638e858f784cbd5847cd92fc3d9e25a67cd92af2868c513f760f68ee')
 meta=load(archive/'map.csv','90d7adeed7771af2fb2161d83af50762eb21a54552c3013ae2e49bcd82f878c7')
 shared=sorted({p for r in meta for p in r['measured'].split('|')if p.startswith('10.')})
 assert len(shared)==60
 out('source/reference.csv','doi',[(p,)for p in shared])
 e=load(root/'third_export.csv','0e30bb10381536df69ded4b664db3c743b9e2e7a17ec339a11667fb4b60230ce')
 a=load(root/'third_comparison.csv','2a6a656f6a6863b43d8806e4bac00b6daa38bf3a7cd0a92ed37b3b17e36d5212')
 b=load(root/'third_bayesian.csv','077a9e811a28b2e28435c3974ef16b82c7839adaab5c1d4ac543b1dc05387345')
 assert len(a)==len(b)==len(e)==len(ext)==len(order)==83
 rows=[];vals=[]
 for i,(r,s,q,t) in enumerate(zip(a,b,order,ext),1):
  j=int(q['ordinal_in_export_with_this_ID'])
  assert int(q['ordinal_in_comparison'])==i==int(t['row'])
  assert int(order[j-1]['export_ID_ordinal_at_same_position'])==i
  assert r['Source']==s['Source'] and (r['Source'].lower().removeprefix('https://doi.org/')==t['source']or r['Source']==t['source'])
  assert r['Technique']==s['Technique']
  y=D(r['Melting_Temperature ']);assert y==D(s['Melting_Temperature '])
  p=D(r['Prediction']);assert p==D(e[i-1]['NanoMelt Tm (C)'])
  n=D(e[j-1]['NanoMelt Tm (C)']);u=D(s['predicted_mean'])
  assert all(x.is_finite()for x in [y,p,n,u])
  vals.append((y,p,n,u));rows.append((i,t['source'],r['Technique']))
 ranks=[{x:i for i,x in enumerate(sorted(set(v)),1)} for v in zip(*vals)]
 out('source/ranks.csv','row source method y position keyed bayes',[(*row,*[m[x]for m,x in zip(ranks,v)])for row,v in zip(rows,vals)])
 # Aggregate check only, on the final sample rosters.
 A=[]
 for size in (64,76,83):
  mask=[i for i,q in enumerate(order)if size==83 or (int(q['kept_in_compatible_76'])and(size==76 or q['name_literal']==q['input_field_literal']=='1'))]
  assert len(mask)==size
  A.append([size,*[str(sum(abs(vals[i][k]-vals[i][0])for i in mask)/size)for k in (1,2,3)]])
 print('Aggregate means',[(r[0],*[round(float(n),3)for n in r[1:]])for r in A])
 out('source/mae.csv','n position keyed bayes',A)
if __name__=='__main__':check(Path(sys.argv[1]),Path(sys.argv[2]))
