"""Coordinate reading only. x,y measured in native pixel or point units. Log axes retain log units until analysis."""
from geometry import *
import pdfplumber,pypdfium2 as pp,hashlib
from PIL import Image
dmap={}
def put(n,x,y,decade,e,seed=1.,kind='external'):
 x=np.array(x);y=np.array(y)
 assert len(x)==len(y)and len(x)>10
 assert min(np.diff(x))>=-1e-6
 dmap[n]=dict(x=x.tolist(),y=y.tolist(),decade=decade,e=e,seed=seed,kind=kind,height=float(max(y)-min(y)))
def runs(x):
 ii,=np.where(x);return [g for g in np.split(ii,np.where(np.diff(ii)>1)[0]+1)if len(g)]
def afig():
 d=pp.PdfDocument('source/a.pdf');p=d[2]
 obj=next(k for k in p.get_objects()if k.type==3 and k.get_px_size()==(1311,1243))
 bit=obj.get_bitmap();a=np.asarray(bit.to_pil().convert('L')).astype(float)
 for n,base in [('A',174),('B',790)]:
  columns=range(base-3,base+4)
  values=255-a[150:195,columns].mean(axis=0)
  x0=float(np.average(columns,weights=values))
  y0=float(np.average(np.arange(524,532),weights=255-a[524:532,base+120:base+140].mean(axis=1)))
  ticks=[g.mean()for g in runs(a[533,:]<128)if base<=g[0]<base+385]
  assert len(ticks)==13
  print(n,'axis origin',x0,y0,'ticks',np.round(ticks[::5],2))
  xy=[]
  for x in range(base+9,base+381):
   i=np.where(a[156:517,x]<128)[0]+156
   if len(i)<3 or i.max()-i.min()+1!=len(i)or len(i)>30:continue
   y=np.average(i,weights=255-a[i,x])
   xy.append([x-x0,y0-y])
  put('FcRn_'+n,*np.array(xy).T,0,5)
def oldbli():
 a=np.asarray(Image.open('source/plate.png').convert('L')).astype(float)
 t=[r.mean()for r in runs(a[496,:]<128)if r.min()>1470]
 assert len(t)==4
 s,z=np.polyfit(np.arange(-2,2),t,1)
 yzero=[r.mean()for r in runs(a[:,1470]<128)if len(r)>8]
 for n,top,bottom,idx,first in [('1',25,484,4,.125),('6',1290,1749,13,.125),('7',1935,2394,17,.03125),('13',2580,3037,22,.0625)]:
  y0=yzero[idx];assert abs(bottom-y0)<2
  dots=z+s*np.log10(first*2**np.arange(7))
  xy=[]
  for x in range(int(dots[0])+1,int(dots[-1])):
   if np.min(abs(x-dots))<23:continue
   r=runs(a[top:bottom-10,x]<128)
   if len(r)!=1 or len(r[0])>42:continue
   j=r[0]+top;y=np.average(j,weights=255-a[j,x])
   xy.append([x-z,y0-y])
  put('BLI_'+n,*np.array(xy).T,float(s),9,kind='same_paper')
def boundary(p):
 # Vertical cut at quarter point spacing. Take the midline of the two polygon boundaries.
 g=np.asarray(p['pts']);lo=g[:-1];hi=g[1:];res=[]
 for u in np.arange(123.,258.75,.25):
  mask=(lo[:,0]>u)!=(hi[:,0]>u)
  a,b=lo[mask],hi[mask]
  if len(a)!=2:continue
  f=(u-a[:,0])/(b[:,0]-a[:,0])
  res.append([u,np.mean(a[:,1]+f*(b[:,1]-a[:,1]))])
 return np.array(res)
def sfig():
 with pdfplumber.open(next(Path('source').glob('42003*pdf')))as doc:
  p=doc.pages[7];g=p.curves
  for n,j in [('B_Tb',259),('B_d2',260),('C_Tb',12),('C_d2',13)]:
   B=j>100
   vx=[139,140,141,142]if B else[1,2,3]
   vy=range(144,149)if B else range(5,12)
   tx=np.array([(g[q]['x0']+g[q]['x1'])/2 for q in vx])
   ty=np.array([(g[q]['top']+g[q]['bottom'])/2 for q in vy])
   x0=tx[0];y0=ty[0]
   x,y=(boundary(g[j])if B else np.array(g[j]['pts'])).T
   print(n,'point units per nM, per %',np.mean(np.diff(tx))/(10 if B else 50),-np.diff(ty).mean()/25)
   put('S10_'+n,x-x0,y0-y,0,.7)
def development():
 for n,v in json.loads(Path('source/geometry.json').read_bytes()).items():
  x,y=np.array(v['sample']).T
  x=np.log10(x)*v['xtick']
  i=np.argsort(x)
  put('SPR_'+n,x[i],y[i]*v['yscale'],v['xtick'],.7,{'1':1.183,'5':2.244,'6':1.711,'7':1.760,'13':2.611}[n],'development')
def remaining():
 for fname in ['ben','c1r']:
  with open(fname+'.csv',encoding='utf-8-sig')as f:rows=list(csv.DictReader(f))
  for n in sorted(set(i['panel']for i in rows)):
   xy=np.array([[float(r['x']),float(r['y'])]for r in rows if r['panel']==n])
   s={'ben_A':138.8,'ben_B':113.1,'ben_C':150}.get(n,0.)
   put(n,*xy.T,s,2 if s else 3)
if __name__=='__main__':
 afig();sfig();oldbli();development();remaining()
 print([(n,len(r['x']))for n,r in dmap.items()])
 Path('coordinates.json').write_text(json.dumps(dmap))
