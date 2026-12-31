"""Re-evaluate candidate parameters by the original two-state expression.
No optimizer or numerical solver imported. Reads all points in numeric.npz.
"""
from pathlib import Path
import csv,json,hashlib
import numpy as np
from statistics import median
from collections import Counter
src=Path('source/numeric.npz')
assert hashlib.sha256(src.read_bytes()).hexdigest()=='9aa7adcd79c52ceae7c4c1029de6a8039527998611cdb638db901ee268653cfc'
z=np.load(src,allow_pickle=False)
def read(f):
 with open(f+'.csv',encoding='utf-8-sig')as h:return list(csv.DictReader(h))
def data(i,full=False):
 g,l,h,v,b=z['m'+str(i)]
 f=z['r'+str(i)]
 t,a,c,r=f if full else f[:,max(l,v):min(h,b)+1]
 return t,a/a.mean(),c/c.mean(),r*a.mean()/c.mean()
def evaluate(v,full):
 t,y,w,rr=data(v['id'],full)
 p=np.array([float(v[k])for k in 'abcdefgh'])
 if v['limits']=='main':
  assert min(p)>0
  p=np.maximum(1e-7,p)
 else:
  a,b={'wide':(.1,3),'narrow':(.25,2)}[v['limits']]
  assert min(p)>a and max(p)<b
 T,H,d=map(float,[v['mid'],v['H'],v['tol']])
 assert t[0]<=T<=t[-1]
 rate=np.exp(H*(1/(273.15+T)-1/(273.15+t)))
 def pred(a,b,c,e):
  base1=a+(b-a)*(t-t[0])/(t[-1]-t[0])
  base2=c+(e-c)*(t-t[0])/(t[-1]-t[0])
  return (base1+base2*rate)/(1+rate)
 f=pred(*p[:4]);g=pred(*p[4:])
 mode=v.get('mode','C')
 ref=rr if mode=='O'else w/y
 er=max(abs(g/f/ref-1))
 if mode in 'FC':ea=max(max(abs(f/y-1)),max(abs(g/w-1)))
 else:
  j=[0,len(t)-1] if mode=='A'else [0,round((len(t)-1)/3),round(2*(len(t)-1)/3),len(t)-1]
  ea=max(abs(f[j]/y[j]-1))
 assert max(er,ea)<d and abs(er-float(v['ratio_error']))<1e-9 and abs(ea-float(v['intensity_error']))<1e-9
 return d-max(er,ea)
q=read('strict');ls=read('widths');fg=read('fullwindow')
assert len(q)==94*14*2 and len(ls)==94*14
assert set(v['status']for v in q+fg)=={'ok','empty'}
margins=[evaluate(v,full)for full,rows in [(False,q),(True,fg)]for v in rows if v['status']=='ok']
print('Checked strict endpoints',len(margins),'min slack',min(margins))
for u,l,h in zip(ls,q[::2],q[1::2]):
 for key in ('id','limits','mode','tol','status'):assert u[key]==l[key]==h[key]
 if u['status']=='ok':
  assert u['low']==l['mid'] and u['high']==h['mid']
  assert 0<=float(u['width'])==float(h['mid'])-float(l['mid'])
def width(v):return float(v['width'])
def stats(sub):
 a=[u for u in sub if u['status']=='ok']
 return dict(n=len(sub),ok=len(a),wide=sum(width(u)>=2 for u in a),median=median(map(width,a)),pairs=sum(k==2 for k in Counter(u['group']for u in a if width(u)>=2).values()),paired=sum(k==2 for k in Counter(u['group']for u in a).values()))
S={a+'_'+m:stats([v for v in ls if v['mode']==m and v['limits']==a])for a,m in dict.fromkeys((v['limits'],v['mode'])for v in ls)}
for m in 'ABC':
 for name,f in [('noedge',lambda x:x['edge']=='0'),('both',lambda x:x['edge']=='0' and float(x['tol'])<=.05),('at5',lambda x:float(x['tol'])<=.05)]:
  S[name+'_'+m]=stats([v for v in ls if v['mode']==m and v['limits']=='main'and f(v)])
s=json.load(open('sparse.json'));D=read('decoded');C=read('compression');REF=read('reference')
assert len(s)==len(D)==len(C)==len(REF)==94
W=[v for v in ls if v['mode']=='C' and v['limits']=='main']
inner=[];dual=[];uniform=[];re=[];counts=[];used=[]
for i,(o,c,d,v,e)in enumerate(zip(s,C,D,W,REF),1):
 x,a,b,r=data(i)
 assert i==int(c['id'])==int(d['id'])==int(v['id'])==o['id']==int(e['id'])
 for k in ('t','H','left','right','tol'):assert o[k]==float(e[k])
 assert len(o['points'])==int(c['saved'])<=18
 for j,h,t,zv in o['points']:assert x[h]==t and [b[h]/a[h],a[h],b[h]][j]==zv
 for k,m in [('low','lower'),('high','upper')]:
  dx=(float(v[k])-float(d[m]))*(1 if k=='low'else -1)
  assert 0<=dx<.001,(i,dx)
  inner.append(dx);dual.append(abs(float(c[k])-float(d[m])))
 re.append(max(abs(float(c[k])-float(c['stored_'+k]))for k in ['low','high']))
 uniform.append(max(abs(float(c[k])-float(c['uniform_'+k]))for k in ['low','high']))
 counts.append(len(o['points']));used.append(len(x))
S['compression']=dict(total=sum(counts),median=median(counts),peak=max(counts),empty=counts.count(0),maxinner=max(inner),maxdual=max(dual),maxresolve=max(re),uniform=median(uniform),uniform_ok=sum(v<=.001 for v in uniform),uniform_above1=sum(v>1 for v in uniform),uniform_max=max(uniform),points=sum(used),median_points=median(used))
print(S['compression'])
for u in read('lines'):
 x,a,b,r=data(u['id']);t=(x-x[0])/(x[-1]-x[0])
 l,h,m,n=(float(u[k])for k in 'abcd')
 p=l+(h-l)*t;q=m+(n-m)*t
 err=max(max(abs(p/a-1)),max(abs(q/b-1)),max(abs(q/p/(b/a)-1)))
 assert abs(err-float(u['max_error']))<1e-9
Path('summary.json').write_text(json.dumps(S,indent=2),encoding='utf8')
print('Full checks passed.')
