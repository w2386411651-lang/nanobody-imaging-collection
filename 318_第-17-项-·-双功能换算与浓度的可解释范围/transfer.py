"""Post hoc check: what happens when only H has extra allowance? No out-of-sample data."""
from readouts import *
def curve(z,f):
 # continuous nondecreasing H(R) visiting every measurement rectangle
 rect={i:(l/f,u*f,a,b) for i,((l,u),(a,b))in z.items()}
 gap,i,j=max([(F(1),0,0)]+[(a/h,i,j)for i,(l,u,a,b)in rect.items()
              for j,(w,p,m,h)in rect.items()if u<=w])
 y=min(a for l,u,a,b in rect.values())
 steps={}
 for x in sorted({x for l,u,a,b in rect.values()for x in (l,u)}):
  y=max([y]+[a for l,u,a,b in rect.values()if u<=x])
  steps[x]=y
 assert all(steps[l]<=gap*b and steps[u]>=a for l,u,a,b in rect.values())
 return dict(s=sqrt(gap),pair=[i,j],knots=[[x,float(v)/sqrt(gap)]for x,v in steps.items()])
def transfer():
 d={}
 for t in ('2','6'):
  d[t]={int(r['id']):(box(r['R'+t]),box(r['H'+t]))for r in data('dual')}
 ratios={t:{i:div(y,x)for i,(x,y)in z.items()}for t,z in d.items()}
 def fit(z):
  r=ratio(z,1)
  return sqrt(r['max_lower']*r['min_upper'])
 best={k:fit(z) for k,z in ratios.items()}
 best['pooled']=fit({(t,i):u for t,z in ratios.items()for i,u in z.items()})
 def check(z,scale):
  return max(max(l/scale,scale/h,1)for l,h in z.values())
 out={'best':best,'H_only':{t:{k:check(z,a)for k,a in best.items()}for t,z in ratios.items()}}
 # R is held at the printed centre specifically for this monotone comparison.
 for t,z in d.items():
  vals=sorted((sum(x)/2,i,y)for i,(x,y)in z.items())
  assert len({x for x,i,y in vals})==len(vals)
  v,i,j=max((l/h,i,j)for x,i,(l,u)in vals for w,j,(m,h)in vals if x<=w)
  s=sqrt(v);y=0;witness={}
  for x,k,(l,h)in vals:
   y=max(y,float(l)/s);assert y<=float(h)*s+1e-12
   witness[k]=y
  out['monotone_'+t]=dict(s=s,worst=[i,j],H=witness)
  out['curve_'+t]={pct:curve(z,1+F(pct)/100)for pct in ['0','0.00001','0.1','0.5','1','2','3','4','5','10']}
  out['frontier_'+t]=[]
  for i,((l,u),(a,b))in z.items():
   for j,((w,p),(m,h))in z.items():
    if u<=w and a>h:
     out['frontier_'+t].append(dict(pair=[i,j],R_max=sqrt(w/u),H_min=sqrt(a/h)))
 return out
if __name__=='__main__':save('transfer',transfer())
