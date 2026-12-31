from common import *
def earlier():
 stats=[]
 for code in ['V','E','D','KA','KB']:
  vals=[r for r in read('source/earlier')if r['study']==code]
  g=[(float(t['tm']),float(t['response']),float(t['tm_pm']or 0),float(t['pm']or 0))for t in vals if 'ND' not in (t['tm'],t['response'])]
  for use in [0,1]:
   counts=[0,0,0];gap=0
   for i,j in combinations(g,2):
    (x,y,s,t),(a,b,u,v)=sorted([i,j])
    if a-x<=use*(u+s):counts[2]+=1;continue
    if b-y>use*(t+v):counts[0]+=1
    elif y-b>use*(t+v):counts[1]+=1
    else: counts[2]+=1
    gap=max(gap,(y-b-use*(t+v))/2)
   stats.append((code,len(vals),len(g),vals[0]['type'],use,*counts,gap))
 emit('prior','study rows complete endpoint use_pm agree reverse unclear_tied lower',stats)
def proxy():
 results=[];pairs0=[];level=[]
 for scope in ['G','H','I','GHI']:
  for s in ('S','D','both'):
   for e in [2,5,10]:
    marks=[];n=0
    for p in scope:
     for i in pos(p):
      for v in ('SD'if s=='both'else s):
       n+=1;x=point(p,i,'P'+v,e);y=point(p,i,'B'+v,e)
       if ''in x+y:continue
       marks.append((p,i,v,x,y))
    if not marks:continue
    # Enzyme x, binding y. A forced strict comparison yields a lower bound.
    def witness(z):
     return max([(0.,'','')]+[((a[4][0]-b[4][1])/2,a[:3],b[:3])for a,b in itertools.permutations(z,2)if a[3][1]<=b[3][0]],key=lambda r:r[0])
    val,t,u=witness(marks)
    row=lambda t:'-'.join(map(str,t)) if t else ''
    results.append((scope,s,e,n,len(marks),val,row(t),row(u),min(witness(marks[:j]+marks[j+1:])[0]for j in range(len(marks)))))
    if e==2:
     for p,j,v,x,y in marks:
      if s=='both'and scope=='GHI':pairs0.append((p,j,v,*x,*y))
 for p in panel:
  for j in pos(p):
   for e in (2,5,10):
    A=diff(p,j,'BS','BD',e);B=diff(p,j,'PS','PD',e)
    if ''in B:continue
    level.append((p,j,e,*A,*B,int((A[0]>0 and B[1]<0)or(B[0]>0 and A[1]<0))))
 emit('reporter','panels group px total readable lower first second drop_one',results)
 emit('reporter_pairs','panel pos series P_low P_high B_low B_high',pairs0)
 emit('paired_signals','panel pos px binding_low binding_high enzyme_low enzyme_high opposite',level)
def scale():
 rows=[]
 for j,p in [(2,'H'),(7,'I')]:
  for e in (2,5,8):
   for name,series in [('binding',blue),('both',blue+['PS','PD'])]:
    ratios=[]
    for s in series:
     a,b=point('G',j,s,e);x,y=point(p,1,s,e)
     if ''in (a,b,x,y):continue
     ratios.append((max(0,x/b),y/a if a>0 else math.inf))
    l=max(a for a,b in ratios);h=min(b for a,b in ratios)
    rows.append((j,p,e,name,len(ratios),l,h,int(l<=h)))
 emit('intersection','G_pos panel px series count necessary_low necessary_high overlap',rows)
if __name__=='__main__':earlier();proxy();scale()
