"""Tight counterexample for the selected lines, not all original sensorgrams."""
from response import read,rows,save,math
def high(key,cut=220,e=4):
 r=next(t for t in rows('hd')if t['id']==key and int(t['cut'])==cut)
 z=float(r['zero']);u=float(r['scale'])
 w=3+2*e
 return (z-int(r['bottom'])-w)/u,(z-int(r['top'])+w)/u
def get(key,source,cut,e):
 return high(key,cut,e)if source=='png'else read(key,0,e,cut)
def coefficients(source,cut=220,e=4):
 def r(k):return get(k,source,cut,e)
 out={}
 for h in ('A3','A7','B3','B7'):
  ref=h[0]+'0'
  ref2=r(ref+'aL')[1];ref3=r(ref+'aD')[1];post=r(h+'aD')[0]
  f0=post/ref2;flo=post/ref3
  out[h]=dict(lo=post,ref2=ref2,ref3=ref3,alpha=f0,g_lo=flo)
  if ref=='A0':
   ref7=r(ref+'bU')[0];upper=r(h+'bE')[1];f1=upper/ref7
   out[h].update(beta=f1,g_hi=f1,ref7=ref7,up=upper)
   if f0>1>f1:
    p=math.log(f0/f1)/math.log((200/400)/(6.3/13))
    q=(6.3/13)*f0**(1/p)
    out[h].update(p=p,q=q,q_alpha_proportional=f0*6.3/13,q_beta_proportional=f1*.5)
 return out
def interpolate(samples,p):
 # smallest nondecreasing log-Lipschitz function attaining all lower bounds
 knots=[]
 for label,x,(lo,hi) in sorted(samples,key=lambda t:t[1]):
  y=max(b[0]*min(1,(x/t)**p)for _,t,b in samples)
  assert lo-1e-8<=y<=hi+1e-8,(label,x,y,lo,hi)
  knots.append(dict(label=label,x=x,y=y,band=[lo,hi]))
 slopes=[math.log(b['y']/a['y'])/math.log(b['x']/a['x'])for a,b in zip(knots,knots[1:])]
 assert min(slopes)>-1e-8 and max(slopes)<p+1e-8
 return dict(knots=knots,slopes=slopes)
def witness(source):
 c=coefficients(source)
 p=max(c[k]['p']for k in ['A3','A7'])
 q={'A0':1.,'A3':c['A3']['q'],'A7':c['A7']['q']}
 a=[];b=[]
 for k in q:
  for x,t in [(6.3,'aL'),(13,'aD'),(100,'bJ'),(200,'bU'),(400,'bE')]:
   if t in ('bJ','bU')and k!='A0':continue
   (a if t[0]=='a'else b).append((k+t,x*q[k],get(k+t,source,220,4)))
 return dict(p=p,q=q,alpha=interpolate(a,p),beta=interpolate(b,p))
def analyze():
 return {s:{'main':coefficients(s),'counter':witness(s),'variants':{str(t):coefficients(s,t)for t in [195,235]},'width':{str(e):coefficients(s,220,e)for e in [0,2,6,8]}}for s in ('pdf','png')}
if __name__=='__main__':save('shape',analyze())
