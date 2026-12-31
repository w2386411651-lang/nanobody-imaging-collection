"""Only public table identifiers, bibliographic fields and archived numerical columns.
The earlier 46-row crosswalk is an input. No new molecular matching is performed."""
import json,hashlib,csv,io,sys,re
from collections import Counter,defaultdict
from pathlib import Path
from decimal import Decimal as D
from zipfile import ZipFile
import openpyxl
if not __debug__:raise RuntimeError('Assertions required')
def sha(b,h):
 assert hashlib.sha256(b).hexdigest()==h
 return b
def book(b):return openpyxl.load_workbook(io.BytesIO(b),data_only=True,read_only=True)
def save(p,h,r):
 a=io.StringIO();w=csv.writer(a,lineterminator='\n');w.writerow(h.split());w.writerows(r)
 write(p+'.csv',a.getvalue().encode('utf-8-sig'))
def write(p,b):
 f=Path('source')/p
 if '--generate'in sys.argv:f.write_bytes(b)
 else:assert f.read_bytes()==b,p
def norm(x):return str(x).casefold().strip()
def doi(x):return re.search(r'10\.\d{4,9}/[^\s,;]+',norm(x))[0].rstrip('.')
def sdab(x):
 k=norm(x).lstrip('>').split('.')[0]
 return k if re.fullmatch('sdab[0-9]+',k)else None
def col(w,n,i,m=118):
 return [q[0]for q in w['Table S'+str(n)].iter_rows(min_row=3,max_row=m+2,min_col=i,max_col=i,values_only=True)]
def dec(q):return D(str(q))
def fmt(x):
 if x==None:return ''
 return format(x.normalize(),'f') if x else '0'
def fetch(d,zfile):
 z=sha(Path(zfile).read_bytes(),'03eb0fcf989f28dc883523f76eafadf8ac2c77cea97d386f2858f13766b77cbd')
 assert hashlib.sha1(b'blob '+str(len(z)).encode()+b'\0'+z).hexdigest()=='1516671676b3c1c628d14ae83843c1d7589c1b85'
 Z=ZipFile(io.BytesIO(z));base='paper_results - Copy/'
 raw=book(sha(Z.read(base+'raw_nrl_data.xlsx'),'cee102fd3d09a77281f491a41ea68d0f74e9c575bd20677cf3fcce14ca115944')).active
 proc=book(sha(Z.read(base+'sdab_data.xlsx'),'7769cfb39da0d4e76506b562b6ac5e20f454a9eed74cf7b4714bffe51770af46')).active
 T={};V=defaultdict(list)
 for j,r in enumerate(proc.iter_rows(min_row=2,max_col=5,values_only=True),1):
  assert sdab(r[0])and sdab(r[0])not in T
  T[sdab(r[0])]=(j,norm(r[1]),doi(r[4]),dec(r[3]))
 for j,r in enumerate(raw.iter_rows(min_row=2,max_col=6,values_only=True),1):
  V[norm(r[0]),doi(r[5])].append((j,dec(r[4])if isinstance(r[4],(int,float))else None))
 assert len(T)==567 and sum(map(len,V.values()))==166
 w=book(sha((d/'inputs/acs_61202867.xlsx').read_bytes(),'c81cf4a2f564607b1ee8da243c4dc7a7df5149b27582a5097bf75c3a0eb2864e'))
 raw83=sha((d/'inputs/NanoMelt_83_external_dataset.csv').read_bytes(),'d6e74f91dab98beacfe87413c4a194995adda322473b8b67aa137f22e3f9e52f')
 X=list(csv.reader(io.StringIO(raw83.decode('utf-8-sig'))))[4:]
 B={i+1:r for i,r in enumerate(X)}
 assert len(B)==83
 if (d/'provenance/table_check.json').is_file():
  old=json.loads(sha((d/'provenance/table_check.json').read_bytes(),'34889c1c2d3e221e2893d07a8b8579a43cc00b67f82322a1004a077bdbea7b7f'))['workbook']
  oldlinks={j:i for i,j,_ in old['ordinal_pairs_Tm83_Tm118_same_NanoMelt']}
 else:
  with open('source/prior.csv',encoding='utf-8-sig')as f:oldlinks={int(r['row118']):int(r['row83'])for r in csv.DictReader(f)}
  with open('source/matches.csv',encoding='utf-8-sig')as f:old={'equal_float_ordinals':[int(r['row118'])for r in csv.DictReader(f)if int(r['exact'])]}
 assert len(oldlinks)==len(set(oldlinks.values()))==46
 save('prior','row83 row118',[(i,j)for j,i in sorted(oldlinks.items())])
 titles=col(w,8,2)
 for k,l in [(10,2),(11,8),(12,8)]:
  for e in range(3):assert col(w,k,l+e)==col(w,8,2+e)
 assert [dec(r[2])for r in X]==[dec(h)for h in col(w,12,3,83)]
 A={i:sdab(r[0])for i,r in B.items() if sdab(r[0])in T}
 M={j:norm(k)for j,k in enumerate(titles,1)if norm(k)in T}
 assert len(A)==len(set(A.values()))==57 and len(M)==len(set(M.values()))==59
 assert all(T[k][2]==doi(B[i][9])for i,k in A.items())
 ia={k:i for i,k in A.items()};im={k:j for j,k in M.items()}
 Y={i:dec(v)for i,v in enumerate(col(w,8,3),1)}
 P={label:{j:dec(x)for j,x in enumerate(col(w,k,c),1)}for label,k,c in [('NBsTem',8,4),('NanoMelt',12,11),('DeepSTABp',10,5),('TEMPRO',11,11)]}
 equal=[j for j,x in Y.items() if x==P['NBsTem'][j]]
 assert equal==old['equal_float_ordinals']
 assert all(P['NBsTem'][j]==dec(col(w,12,4,83)[i-1])for j,i in oldlinks.items())
 save('matches','row118 exact',[(j,int(j in equal))for j in Y])

 ref={};trace=[]
 for k in sorted(set(A.values())|set(M.values()),key=lambda k:T[k][0]):
  idx,name,source,y=T[k];i=ia.get(k);j=im.get(k)
  if j:ref[j]=y
  cand=V[name,source]
  rr,rval=cand[0]if len(cand)==1 else ('',None)
  prior=oldlinks.get(j)
  tier='core' if j and i and prior==i else 'id' if i and j else 'different' if prior else 'only118' if j else 'only83'
  trace.append([idx,i or '',j or '',prior or '',source,tier,fmt(dec(B[i][2])-y if i else None),fmt(Y[j]-y if j else None),int(j in equal)if j else '',len(cand),rr,fmt(rval-y if rval!=None else None)])
 save('trace','catalog_row row83 row118 prior83 doi tier delta83 delta118 equal_prediction raw_candidates raw_row delta_raw',trace)
 print('Link layers',Counter(x[5]for x in trace))
 print('Raw checks',Counter((x[9],x[-1])for x in trace if x[2]))
 U=set(Y);scale=10**13
 def integer(x):
  q=scale*x;assert q==int(q);return int(q)
 def stats(I):
  def terms(S):return [sum(S),sum(i*i for i in S)]
  def f(y,p):return [p,p*p,y*p,abs(y-p),(y-p)**2]
  y={i:integer(Y[i])for i in I}
  s={'n':len(I),'y':terms(list(y.values()))}
  for k,v in P.items():
   s[k]=[sum(a)for a in zip(*(f(y[i],integer(v[i]))for i in I))]
  return s
 data=dict(scale=scale,full=stats(U),rest=stats(U-set(M)))
 write('moments.json',(json.dumps(data,indent=2)+'\n').encode())
 change=[]
 for i in sorted(M):
  y,t=integer(Y[i]),integer(ref[i]);r=[i,t-y,t*t-y*y]
  for k,h in P.items():
   v=integer(h[i]);r.extend(((t-y)*v,abs(t-v)-abs(y-v),(t-v)**2-(y-v)**2))
  change.append(r)
 save('changes','row118 sy sy2 '+' '.join(f'{k}_{h}'for k in P for h in ('xy','ae','se')),change)
 return T,V,M,A,B,Y,P
if __name__=='__main__':fetch(Path(sys.argv[1]),Path(sys.argv[2]))
