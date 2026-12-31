"""Published Fig. 6, two equilibrium plots. Image coordinates only.
Run from the study directory: python -B c1r.py [path_to_original_PNG]
"""
import csv, hashlib, sys
from pathlib import Path
import numpy as np
from PIL import Image
DIGEST='50d66e314821bef2c3a13ea535ae3e6c164da3be6485da6933cad4eb815623d2'
def source():
 if len(sys.argv)>1:return Path(sys.argv[1])
 for p in [Path('source/check_c1.png'),Path('tmp/check_c1.png'),*Path('source').glob('*.png')]:
  if p.exists() and hashlib.sha256(p.read_bytes()).hexdigest()==DIGEST:return p
 raise FileNotFoundError('Supply the unmodified 3107 x 4067 Fig. 6 PNG as a positional argument.')
def groups(x):
 l=np.where(x)[0]
 return [i for i in np.split(l,np.where(np.diff(l)>1)[0]+1) if len(i)]

def extract(a,panel,window,shade=128,margin=3):
 x0,x1,y0,y1=window
 patch=a[y0:y1,x0:x1,:]
 g=patch.mean(2);color=np.ptp(patch,axis=2)
 center=[];cover=[]
 for j in range(g.shape[1]):
  v=g[:,j]
  runs=groups((v<shade)&(color[:,j]<50))
  runs=[r for r in runs if len(r)>=3]
  if len(runs)!=1:continue
  r=runs[0]
  ix=range(r.min()-2,r.max()+3)
  if ix[0]<0 or ix[-1]>=len(v):continue
  if (color[max(0,r.min()-margin):r.max()+margin+1,max(j-margin,0):j+margin+1]>=50).any():continue
  weights=255-v[list(ix)]
  center.append((j+x0,y0+np.average(list(ix),weights=weights),np.sum(weights)/255,len(r)))
  cover.append(j)
 keep=np.zeros(g.shape[1],bool);keep[cover]=True
 pts=np.array(center)
 return [pts[(pts[:,0]>=r[0]+x0)&(pts[:,0]<=r[-1]+x0)]for r in groups(keep) if len(r)>=9]
windows={'c1r_A':(158,1220,3285,3885),'c1r_B':(1732,2730,3330,3884)}

def calibrate(a,panel,threshold=180):
 xa,xb,ya,yb,step,ticks=((152,1243,3275,3899,10,np.arange(300,49,-50)) if panel=='c1r_A' else (1729,2760,3303,3898,20,np.arange(140,-1,-20)))
 xx=np.arange(8)*step
 grey=a[ya-8:yb+20,xa-14:xb+8].mean(2)
 xstrip=np.median(grey[yb-ya+8+8:yb-ya+8+13,:],0)
 ystrip=np.median(grey[:,3:6],1)
 uu=np.array([r.mean()+xa-14 for r in groups(xstrip<threshold)])
 vv=np.array([r.mean()+ya-8 for r in groups(ystrip<threshold)])
 assert len(uu)==len(xx) and len(vv)==len(ticks),(uu,vv)
 s,b=np.polyfit(xx,uu,1);t,d=np.polyfit(ticks,vv,1)
 return s,b,t,d,max(abs(uu-s*xx-b)),max(abs(vv-t*ticks-d)),uu,vv

def analyze(a,p):
 w=windows[p]
 s,b,t,d,rx,ry,uu,vv=calibrate(a,p)
 print(p,'units px/nM, px/RU; zero',s,abs(t),b,d,'tick residuals',rx,ry)
 print('tick centers',uu,vv)
 assert rx<1 and ry<1
 segments=extract(a,p,w)
 # Trim independently of any fitted model. This drops end-cap pixels at the steep rise.
 line=np.concatenate([m[4:-4] for m in segments])
 assert np.all(np.diff(line[:,0])>0)
 assert len(line)=={'c1r_A':850,'c1r_B':743}[p]
 print('original x runs',[(int(z[4,0]),int(z[-5,0]))for z in segments])
 # Use the local slope for the normal width, not to smooth the reported center.
 width=np.concatenate([m[4:-4,2]/(2*np.sqrt(1+((m[6:-2,1]-m[2:-6,1])/4)**2)) for m in segments])
 print('normal half-width quantiles',np.percentile(width,[0,1,50,95,99,100]))
 for shade in [85,165]:
  other=dict(np.concatenate(extract(a,p,w,shade))[:,:2])
  common=[abs(other[x]-y)for x,y in line[:,:2] if x in other]
  print('alternate threshold, number shared, max center shift',shade,len(common),max(common))
 # Label position is read only after axis and line extraction.
 x0,x1,y0,y1=w
 patch=a[y0:y1,x0:x1]
 red=patch[:,:,0]-patch[:,:,1]
 rr=np.where((red>65).sum(0)>350)[0]
 assert len(rr)==2 and np.diff(rr)[0]==1
 redx=x0+np.average(rr,weights=np.maximum(0,red[:,rr]).sum(0))
 label={'c1r_A':8.64,'c1r_B':78.55}[p]
 print('red x, x predicted by printed label, displacement (px), red position on axis (nM)',redx,b+s*label,redx-b-s*label,(redx-b)/s)
 # Post hoc arithmetic check only. This does not establish what the red line represents.
 mean,sd={'c1r_A':(8.64,.07),'c1r_B':(78.5,13.8)}[p]
 print('red x minus position predicted by mean + sample SD/sqrt(2), px',redx-b-s*(mean+sd/np.sqrt(2)))
 for k in [145,165,195,205]:
  sk,bk,tk,dk,*_=calibrate(a,p,k)
  print('axes threshold, max shift in px of x and y, red displacement',k,
   np.max(np.abs((line[:,0]-b)/s*sk+bk-line[:,0])),
   np.max(np.abs((line[:,1]-d)/t*tk+dk-line[:,1])),
   redx-bk-sk*label)
 return [(p,f'{x-b:.8f}',f'{d-y:.8f}')for x,y,_,_ in line]
def main():
 src=source()
 assert hashlib.sha256(src.read_bytes()).hexdigest()==DIGEST
 a=np.asarray(Image.open(src).convert('RGB'),dtype=np.int16)
 assert a.shape==(4067,3107,3)
 rows=[row for p in windows for row in analyze(a,p)]
 with Path('c1r.csv').open('w',encoding='utf8',newline='')as f:
  w=csv.writer(f);w.writerow(['panel','x','y']);w.writerows(rows)
 print(len(rows),'rows')
if __name__=='__main__':main()
