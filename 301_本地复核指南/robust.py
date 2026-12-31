"""Common template for all real completions with exact row means and SD.
Use tight rational enclosures. The input absolute tolerances are fixed."""
from cert import *
from pair import roots
def model(p,style,outer):
 H,d=STYLES[style]
 source=[(F(x),j,list(map(F,y)))for x,j,y in p['rows']]
 Y=[v for _,_,y in source for v in y]
 D=max(Y)-min(Y);e=D*d
 b=mean(source[0][2])if H else F(0)
 # Model handles fixed b via H; insert b at x=0, unchanged e.
 rows=[(0,0,[b,b])] if H else []
 reasons=[];viol=[];outside=[]
 for x,j,y in source:
  if not x:continue
  m=len(y);v=var(y);a=mean(y);d2=v*(m-1)**2/m
  delta=roots(d2)[int(not outer)]
  if d2>e**2:outside.append(j)
  rows.append((x,j,[a-delta,a+delta]))
  if H:
   if a+e-b<=0 or (a+e-b)**2<=d2:reasons.append([j,'positive'])
   right=(H-1)*(a-b)+(H+1)*e
   if right<0 or right**2<v*(m-1)*(1+H**2-(1-H)**2/m):reasons.append([j,'ratio'])
 yy=[v for _,_,y in rows for v in y]
 m=Model(dict(rows=rows),style,'all',d=e/(max(yy)-min(yy)))
 assert m.e==e
 m.edges=[edge for edge in m.edges if edge[0]!=edge[1]]
 # Re-evaluate without treating +/- extremes of a single row as simultaneously attainable.
 m.impossible=bool(reasons)or any(i<j and l>=u for i,j,l,u in m.edges)
 return m,outside,reasons
def run(P):
 records={};rows=[];cc=Counter()
 for k,p in P.items():
  if k.startswith('C'):continue
  for st,(H,d) in STYLES.items():
   if H and F(p['rows'][0][0])!=0:continue
   old=Model(p,st,'all')
   file=Model(p,st,'file')
   def prior(m):
    if any(m.box(h,h)for h in [ONE,TWO]):return True
    cover(m);return False
   A,B=prior(file),prior(old)
   a,ex,reason=model(p,st,False)
   l=next((h for h in [ONE,TWO] if a.box(h,h)),None)
   reject=None
   if l is None:
    q,_,_=model(p,st,True)
    try:reject=cover(q)
    except AssertionError:print('check interior',k,st);raise
   code=''.join(str(int(v))for v in (A,B,bool(l)))
   assert code in ['000','100','110','111']
   cc[code]+=1
   records[k+' '+st]=dict(code=code,h=l,s=a.box(l,l)if l else None,excluded=reject,wide=ex,reason=reason)
   rows.append([k,st,int(A),int(B),int(bool(l)),','.join(map(str,ex))or '-',str(l or '-')])
 print(cc,[(k,v['wide'],v['reason'])for k,v in records.items()if v['code']=='110'])
 dump('robust',records)
 write('robust','key style file all_permutations all_completions wide_rows witness_h',rows)
if __name__=='__main__':run(get('panels'))
