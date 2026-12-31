"""Read source identifiers and archived statistics only."""
from pathlib import Path
from decimal import Decimal as D
import csv,io,zipfile,hashlib,sys,re
import openpyxl
if not __debug__:raise RuntimeError('Enable assertions')
def sha(b,h):
 assert hashlib.sha256(b).hexdigest()==h
 return b
def csvrows(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def save(p,h,r):
 s=io.StringIO();w=csv.writer(s,lineterminator='\n');w.writerow(h.split());w.writerows(r)
 f=Path('source')/(p+'.csv');b=s.getvalue().encode('utf-8-sig')
 if '--generate'in sys.argv:f.write_bytes(b)
 else:assert f.read_bytes()==b,f
def col(w,c,start=2,end=None):
 return [r[0]for r in w.iter_rows(min_row=start,max_row=end,min_col=c,max_col=c,values_only=True)]
def clean(k):return k.strip().casefold().lstrip('>')
def fetch(zpath,inputs,trace):
 links=csvrows(Path(trace).read_bytes())
 z=zipfile.ZipFile(io.BytesIO(sha(Path(zpath).read_bytes(),'03eb0fcf989f28dc883523f76eafadf8ac2c77cea97d386f2858f13766b77cbd')))
 def blob(f):return z.read('paper_results - Copy/'+f)
 def book(f):return openpyxl.load_workbook(io.BytesIO(blob(f+'.xlsx')),read_only=True,data_only=True).active
 x=book('sdab_data')
 ids=[clean(t)for t in col(x,1)]
 assert len(set(ids))==len(ids)==567
 catalog=[D(str(t))for t in col(x,4)]
 comp=csvrows(blob('tm_comparison_datasets/all_tm_comparisons.csv'))
 H=csvrows(blob('tm_predictions/individual results/DL_ESM15B.csv'))
 assert len(H)==114 and len(comp)==567 and [clean(t['id'])for t in comp]==ids
 assert all(abs(D(t['Actual_Tm'])-y)<=D('1e-8')for t,y in zip(comp,catalog))
 save('held','ordinal actual archived',[(j,r['Actual_Tm'],r['ESM15B_Predicted'])for j,r in enumerate(H,1)])
 p=Path(inputs)
 ext=list(csv.reader(io.StringIO(sha((p/'NanoMelt_83_external_dataset.csv').read_bytes(),'d6e74f91dab98beacfe87413c4a194995adda322473b8b67aa137f22e3f9e52f').decode('utf-8-sig'))))[4:]
 assert sum('TEMPRO training'in t[10]for t in ext)==57 and sum('TEMPRO ext test'in t[10]for t in ext)==2
 w=openpyxl.load_workbook(io.BytesIO(sha((p/'acs_61202867.xlsx').read_bytes(),'c81cf4a2f564607b1ee8da243c4dc7a7df5149b27582a5097bf75c3a0eb2864e')),read_only=True,data_only=True)
 def series(tab,c):return col(w['Table S'+str(tab)],c,3,120)
 v=[clean(t)for t in series(8,2)]
 scores=list(zip(series(8,3),series(8,4),series(11,11),series(12,11),series(10,5)))
 L={int(t['catalog_row']):t for t in links}
 J={int(t['row118']):int(t['catalog_row'])for t in links if t['row118']}
 assert len(J)==59 and set(J)=={j for j,t in enumerate(v,1)if t in ids}
 assert len(L)==65
 def one(i,r):
  t=L.get(i,{})
  a,b=t.get('row83',''),t.get('row118','')
  c=int(t.get('tier')=='core');d=int(t.get('doi')=='10.1016/j.bbagen.2017.06.014')
  ok=''
  if b:
   assert v[int(b)-1]==ids[i-1]
   ok=int(abs(D(r['TEMPRO'])-D(str(scores[int(b)-1][2])))<=D('0.005'))
  if a:
   e=ext[int(a)-1]
   assert clean(e[0]).split('.')[0]==ids[i-1]and 'TEMPRO training'in e[10]
   assert abs(D(e[2])-catalog[i-1])<=D('1e-10')
   if d:assert e[3]=='DSF'
  return [i,r['Actual_Tm'],r['TEMPRO'],a,b,c,d,ok]
 save('panel','id actual archived row83 row118 core key16 agree',[one(i,r)for i,r in enumerate(comp,1)])
 save('external','row118 catalog actual NBsTem TEMPRO NanoMelt DeepSTABp other',[[j,J.get(j,''),*s,catalog[J[j]-1]if j in J else '']for j,s in enumerate(scores,1)])
 return z,book,links
if __name__=='__main__':
 fetch(*sys.argv[1:4])
 print('Rechecked three archived tables, row numbers and earlier crosswalk.')
