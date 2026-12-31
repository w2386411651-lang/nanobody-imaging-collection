"""Integer upper tests for shared-reference reversal counts."""
from base import *
import numpy as np
def audit():
 hashes={'source/limits47.csv':'6f0644769674233157019ffb8603771bfba92ef912cc4418816c31c318a2d6b8','source/limits53.csv':'9075d457c364d67a16bf93a2638889fa77e2f840c70822389621e6f241f97afa','base.py':'28bd273880fbbadcdebaca223310e71c5469f60586e5f1b0f3685f4e747f3fe6'}
 for f,h in hashes.items():assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==h
def build(K,mode,info,lower=False):
 scores,errors,mae,U,_=info
 metric='mae' if mode=='mae' else 'rho'
 cut=9*S//1000 if mode=='gap' else 0
 A=scores if metric=='rho'else mae
 factor=1 if metric=='rho'else 10**12
 pairs=[]
 for r in csv.DictReader(open('source/limits'+str(K)+'.csv',encoding='utf-8-sig')):
  if r['metric']!=metric:continue
  i,j=int(r['i']),int(r['j']);t=int(r['start']);err=errors[i]+errors[j] if metric=='rho'else 0
  assert abs(t)>err and err==int(r['error']) and (9*S if metric=='rho'else U)==int(r['scale'])
  if r['status']!='both':assert r['status']=='fixed';continue
  if abs(t)+err<=cut:continue
  assert abs(t)-err>cut
  gain=int(r['approx_max']) if t<0 else -int(r['approx_min'])
  if gain+err<=cut:continue
  assert gain-err>cut
  c=diff(A[i],A[j]);assert c[()]==t and sum(c.values())==int(r['end'])
  h={k:-sgn(t)*v for k,v in c.items()}
  h[()]+=(-err if lower else err)-cut
  h={k:(v//factor if lower else ceil(v,factor))for k,v in h.items()}
  h={k:v for k,v in h.items()if v or len(k)<=1}
  assert sum(map(abs,h.values()))<2**55
  pairs.append((i,j,h))
 return pairs
def weights(K,pairs):
 a=[]
 for i,j,c in pairs:
  w=[abs(c[k,])+sum(abs(v)*.5 for g,v in c.items()if len(g)==2 and k in g)for k in range(K)]
  x=np.array(w,float)
  a.append(x/x.sum())
 return np.array(a)
def layout(K,pairs,order):
 g=[set()for _ in range(K)]
 for i,j,c in pairs:
  for k in c:
   if len(k)==2:
    x,y=k;g[x].add(y);g[y].add(x)
 w=[]
 for i in order[::-1]:
  w.append(len(g[i]))
  for j in g[i]:g[j]=(g[j]|g[i])-{i,j}
 return w[::-1]
def write_tables(K,mode,pairs):
 import struct
 n=len(pairs)
 order=[int(i)for i in (-weights(K,pairs).mean(0)).argsort(kind='stable')]
 v=lambda key:np.array([c.get(tuple(sorted(key)),0)for i,j,c in pairs],dtype=np.int64)
 root=v(())
 children=[[]for _ in range(K)]
 entries=[None]*K
 for k in reversed(range(K)):
  terms={j:v((order[j],order[k]))for j in range(k)}
  terms={j:x for j,x in terms.items()if x.any()}
  scope=sorted(set(terms).union(*(set(g[:-1])for g,u in children[k])))
  B=1<<len(scope)
  a=np.arange(B);pos={j:(a>>t)&1 for t,j in enumerate(scope)}
  q0=np.zeros((B,n),np.int64)
  q1=q0+v((order[k],))
  for j,x in terms.items():q1+=pos[j][:,None]*x
  for g,u in children[k]:
   assert g[-1]==k
   j0=sum((pos[j]<<t for t,j in enumerate(g[:-1])),np.zeros(B,np.int64))
   q0+=u[j0];q1+=u[j0+(1<<(len(g)-1))]
  entries[k]=(scope,q1-q0)
  g=np.maximum(q0,q1)
  if scope:children[scope[-1]].append((scope,g))
  else:root+=g[0]
 assert min(root)>0
 # Reconstruct fixed choices by telescoping and check actual integer expressions.
 import random
 rng=random.Random(K)
 for bits in [0,(1<<K)-1]+[rng.getrandbits(K) for _ in range(31)]:
  val=root.copy()
  for k,(scope,delta) in enumerate(entries):
   z=sum((bits>>order[j]&1)<<t for t,j in enumerate(scope))
   val-=np.maximum(0,delta[z]*(1-2*(bits>>order[k]&1)))
  assert val.tolist()==[value(c,bits)for i,j,c in pairs]
 path=Path('tmp')/(mode+str(K)+'.bin')
 with path.open('wb')as f:
  def integers(*a):f.write(struct.pack('>'+str(len(a))+'i',*a))
  integers(K,n);f.write(root.astype('>i8').tobytes())
  for k,(scope,delta) in enumerate(entries):
   integers(order[k],len(scope),*scope);f.write(delta.astype('>i8').tobytes())
 print(path,n,path.stat().st_size,flush=True)
if __name__=='__main__':
 Path('tmp').mkdir(exist_ok=True)
 audit()
 for K in [47,53]:
  info=make(K)
  for mode in ['rho','mae','gap']:
   write_tables(K,mode,build(K,mode,info))
   write_tables(K,mode+'lo',build(K,mode,info,True))
