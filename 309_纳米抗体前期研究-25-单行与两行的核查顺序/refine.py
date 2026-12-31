"""Replace near-zero numerical fits with exact feasible witnesses where possible."""
from paths import read,unpack,F,Path,dump,combinations
def table(group):
 src=read('source/'+({'main':'cftr','extra':'cftr','old':'earlier'}.get(group,group)))
 if group=='repo':
  for r in src.values():
   for rec in r:rec[2]=[str(F('929.479610268114')-F(y))for y in rec[2]]
 if group=='main':return {k:v for k,v in src.items()if k.startswith('A_')}
 if group=='extra':return {k:v for k,v in src.items()if k.startswith('F')or k.startswith('S_') and k.endswith('_C')}
 if group=='old':return {k:v for k,v in src.items()if k not in ['G1','G2']}
 return src

def coords(rows,omit,mean):
 x=[];l=[];u=[]
 for i,(t,h,vs)in enumerate(rows):
  if i in omit:continue
  y=list(map(F,filter(lambda q:q!=None,vs)))
  x.append(F(t))
  if mean:y=[sum(y)/len(y)]
  l.append(min(y));u.append(max(y))
 return x,l,u
def rref(mat,initial):
 a=[row[:]for row in mat];n=len(initial);line=0;pos=[]
 for i in range(n):
  p=next((j for j in range(line,len(a))if a[j][i]),None)
  if p==None:continue
  a[line],a[p]=a[p],a[line];y=a[line];z=y[i]
  y=a[line]=[t/z for t in y]
  for j,b in enumerate(a):
   if j!=line and b[i]:a[j]=[q-b[i]*v for q,v in zip(b,y)]
  pos.append(i);line+=1
 sol=initial[:]
 for i,b in zip(pos,a):
  sol[i]=b[-1]-sum(v*t for j,(v,t)in enumerate(zip(b,sol))if i!=j)
 return sol

def repair(entry,x,l,u,pos=False):
 if F(entry['lo'])>0 or F(entry['hi'])==0:return False
 t=entry['terms'];init=[F(entry['base'])]+[F(a)for k,a in t]
 M=[[F(1)]+[v if k=='inf'else v/(v+F(k))for k,a in t]for v in x]
 eq=[];tol=(max(u)-min(l))/10**8
 for v,a,b in zip(M,l,u):
  q=sum(g*j for g,j in zip(v,init))
  if min(abs(a-q),abs(b-q))<=tol:eq.append([*v,min([a,b],key=lambda d:abs(q-d))])
 if pos and abs(init[0])<tol:eq.insert(0,[F(1)]+[F(0)]*len(init))
 for a in [eq,eq[::-1]]:
  sol=rref(a,init)
  if min(sol[int(not pos):],default=0)<0:continue
  if not all(p<=sum(y*w for y,w in zip(z,sol))<=q for z,p,q in zip(M,l,u)):continue
  entry.update(hi='0',base=str(sol[0]),terms=[[k,str(m)]for (k,_),m in zip(t,sol[1:])])
  return True
def refine(tag):
 g,mode=tag.split('_');src=table(g)
 p='proof/'+tag;d=read(p);cnt=0;remain=0
 for k,t in d.items():
  for s,sub in t.items():
   x,l,u=coords(src[k],unpack(s),mode=='mean')
   for m,b in sub.items():
    if repair(b,x,l,u,mode=='base'):cnt+=1
    elif F(b['hi']) and not F(b['lo']):remain+=1
 dump(p+'.json',d)
 print(tag,cnt,remain)
if __name__=='__main__':
 for p in sorted(Path('proof').glob('*.json')):refine(p.stem)
