"""Statistical figure geometry and historical labels."""
from extract import *
import logging,numpy as np
from pypdf import PdfReader
axes={'B':(1204,73.5,555,86,427,[1,2,3,4,5,6,7,8]),'C':(147,802,1283.5,815,1142,[1,2,3,4,5,6,7,8]),'D':(1210,796.5,1278,925,1218,[9,10,4,11,1,12])}
def runs(sel):
 v=np.flatnonzero(sel)
 return [(int(g[0]),int(g[-1])) for g in np.split(v,np.flatnonzero(np.diff(v)>1)+1)if len(g)]

def capture(im,k,c,l,h,dx,cut,rgb):
 a=im[l:h,c-9+dx:c+10+dx].astype(int)
 chroma=a[:,:,1]-np.maximum(a[:,:,0],a[:,:,2]) if k=='D' else a[:,:,0]-np.maximum(a[:,:,1],a[:,:,2])
 mask=chroma>(29+rgb if k=='D'else 95+rgb)
 yc,xc=np.where(mask)
 assert len(yc)>0 and (rgb!=0 or len(yc)>=20)
 avg=float(np.mean(yc))+l
 ink=[(r+l,s+l)for r,s in runs((a.max(axis=2)<cut).any(axis=1))if s-r>8]
 assert 1<=len(ink)<=2 and all(l<r<s<h-1 for r,s in ink)
 colored=[t for t in ink if t[0]<=avg<=t[1]]
 assert len(colored)==1
 gray=next((t for t in ink if t!=colored[0]),None)
 full=gray or colored[0]
 g=None if gray is None else (full[0]+full[1])/2
 return [(avg,*colored[0]),(g,*full)]
def build(pdf,zpath,inputs,trace):
 z,book,links=fetch(zpath,inputs,trace)
 raw=book('raw_nrl_data')
 ids=col(raw,1);ys=col(raw,5);sources=col(raw,6)
 rows=[j for j,s in enumerate(sources,1)if '10.1016/j.bbagen.2017.06.014' in s.lower()]
 assert len(rows)==17
 T={int(t['raw_row']):t for t in links if t['doi']=='10.1016/j.bbagen.2017.06.014'}
 assert len(T)==16 and set(T)<set(rows)
 labels={}
 for r in rows:
  m=re.fullmatch(r'nbd(\d+)(_1_5|_nc)?',clean(ids[r-1]).replace(' ',''))
  assert m and m.groups()not in labels
  labels[m.groups()]=r
 im=sha(Path(pdf).read_bytes(),'b17e90867293b9c95a437b7aeb8af9647124d0d7898cf734bd1cd1b07d8ffcf9')
 logging.getLogger('pypdf').setLevel(logging.ERROR)
 im=np.asarray(PdfReader(io.BytesIO(im)).pages[18].images[1].image)
 assert im.shape==(1353,2096,3)
 out=[]
 for key,(x,u,v,l,h,nums)in axes.items():
  y=int(np.ceil(v))
  ticks=[round(x+24+.5*(a+b))for a,b in runs((im[y+2:y+5,x+24:x+856].max(axis=2)<100).sum(axis=0)>=2)]
  assert len(ticks)==len(nums)
  c0=int(u)-5
  yaxis=runs((im[c0:y+4,x-10:x-1].max(axis=2)<120).sum(axis=1)>=6)
  assert len(yaxis)==8 and max(abs((a+b)*.5+c0-w)for (a,b),w in zip(yaxis,np.linspace(u,v,8)))<=1
  for i,(c,ix)in enumerate(zip(ticks,nums)):
   hi=1030 if key=='D'and i==0 else h
   base=capture(im,key,c,l,hi,0,125,0)
   checks=[capture(im,key,c,l,hi,t,d,a)for t in (-1,0,1)for d in (100,125,140)for a in (-8,0,8)]
   for marker,suffix in enumerate(('_nc'if key=='D'else '_1_5',None)):
    r=labels.get((str(ix),suffix))
    if not r:continue
    readings=[q[marker]for q in checks]
    mid,a,b=base[marker]
    u0=[q[0]for q in readings if q[0]!=None]
    assert len(u0)==(len(checks)if mid!=None else 0)
    rg=[f'{q:.8f}'for q in [mid,min(u0),max(u0)]]if u0 else ['','','']
    out.append([key,r,T.get(r,{}).get('row118',''),ys[r-1],u,v,*rg,a,b,min(o[1]for o in readings),max(o[2]for o in readings)])
 assert len(out)==27 and len({r[1]for r in out})==17
 save('geometry','panel raw row118 catalog top bottom center cmin cmax ink0 ink1 extreme0 extreme1',out)
 print('Verified pixel geometry from the published PDF and all 17 archive labels.')
if __name__=='__main__':build(*sys.argv[1:5])
