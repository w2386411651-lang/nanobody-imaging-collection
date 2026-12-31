import xml.etree.ElementTree as ET
from extract import *
from pathlib import Path
cases=[('4118376','t1-sensors-14-10846','10.3390/s140610846','86b5b661e0af4c21c5337956a7f11a3ae96af2b45e801f0587b0a0dd29d4f6cd'),('5466252','tbl0005','10.1016/j.btre.2015.01.001','8807cd383a507560631529c4c6a461da405681ee740ad29d0f02b0c259063b62')]
def original(folder,case):
 pid,ident,paper,h=case
 root=ET.fromstring(sha((folder/(pid+'.xml')).read_bytes(),h))
 assert root.find('.//article-id[@pub-id-type="doi"]').text.strip().lower()==paper
 tb=root.find('.//table-wrap[@id="'+ident+'"]/table')
 def txt(n):return ''.join(n.itertext()).strip()
 d={}
 for i,r in enumerate(tb.findall('tbody/tr'),1):
  cells=r.findall('td')
  if len(cells)<3:continue
  d[i]=[norm(txt(cells[0]))]+[D(txt(x))if re.fullmatch('[0-9.]+',txt(x))else None for x in cells[1:3]]
 return d
def compare(folder,d):
 T,V,M,A,B,Y,P=fetch(d,folder/'paper_results.zip');inv={k:j for j,k in M.items()}
 details=[];over=[];df=[]
 # Maximum number of absolute-distance matches in sorted one-dimensional lists.
 def align(x,y,e):
  x=sorted(x);y=sorted(y);i=j=r=0
  while i<len(x) and j<len(y):
   if abs(x[i]-y[j])<=e:i+=1;j+=1;r+=1
   elif x[i]<y[j]:i+=1
   else:j+=1
  return r
 for case in cases:
  g=original(folder,case);pid,ident,src,_=case
  u={i:k for i,k in A.items()if T[k][2]==src}
  z=Counter(T[k][1]for k in u.values())
  for i,k in sorted(u.items()):
   q=T[k][3];j=inv.get(k);r=[n for n,o in g.items()if o[0]==T[k][1]]
   if len(r)!=1:continue
   row=r[0];_,a,b=g[row]
   assert B[i][3]=='DSF'
   a1=dec(B[i][2]);assert a1==q
   assert norm(B[i][0].partition('.')[2])==T[k][1]
   tag='either' if a1==a==b else 'CD' if a1==b else 'dye' if a1==a else 'neither'
   details.append([i,j or '',T[k][0],row,z[T[k][1]],tag,fmt(a1-a),fmt(a1-b),fmt(Y[j]-b)if j else '',fmt(Y[j]-a)if j else ''])
  for col,m in [(1,'CD'),(2,'TFA')]if pid=='4118376'else [(1,'dye'),(2,'CD')]:
   xx=[p[col]for p in g.values()if p[col]!=None]
   for k1,yy in [('83',[dec(B[i][2])for i in u]),('83_common',[dec(B[i][2])for i,k in u.items()if k in inv]),('118_common',[Y[inv[k]]for k in u.values()if k in inv])]:
    over.append([pid,m,k1,len(xx),len(yy),*[align(xx,yy,D(t))for t in ['0','0.05','0.1','0.5','1']]])
 assert len(details)==11
 save('original','row83 row118 catalog_row xml_row multiplicity compatible d83_dye d83_cd d118_cd d118_dye',details)
 save('capacity','pmc method source published queried exact t005 t01 t05 t1',over)
 print(Counter(r[5]for r in details),[r for r in over if r[2]!='83'])
if __name__=='__main__':compare(Path(sys.argv[1]),Path(sys.argv[2]))
