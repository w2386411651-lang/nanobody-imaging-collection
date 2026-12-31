"""Export a portable fixed-objective outer certificate.
The archive is for verification, not for re-estimation or changed settings."""
from pathlib import Path
import json
from fractions import Fraction
def read(p):return json.loads(Path(p).read_bytes())
def write(p,v):Path(p).write_text(json.dumps(v,separators=(',',':'),allow_nan=False),encoding='utf8')
if __name__=='__main__':
 samples=[]
 for a in read('source/observations.json'):
  v=read('final/full'+str(a['id'])+'.json')
  n=a['n']
  used=sorted(set((j//(2*n),j%n)for side in v['sides']for cut,u,w,rows in side['parts']for j,f,g in rows))
  data=[]
  for k,i in used:
   if k==2:
    r=Fraction(str(a['B'][i]))/Fraction(str(a['A'][i]))
    value=[r.numerator,r.denominator]
   else:value=a['AB'[k]][i]
   data.append([k,i,a['X'][i],value])
  record={k:a[k] for k in ['id','group','n','tol','H0']}
  record['left']=a['X'][0];record['right']=a['X'][-1]
  record['points']=data
  for side in v['sides']:
   # no full array or fitting quantities retained beyond endpoint witnesses and dual data
   side.pop('nodes',None)
   for k in ('active','err','full'):side['inner'].pop(k,None)
  samples.append([record,v])
 write('portable.json',samples)
 print('Exported',len(samples),'records;',sum(len(t[0]['points'])for t in samples),'selected scalar values.')
