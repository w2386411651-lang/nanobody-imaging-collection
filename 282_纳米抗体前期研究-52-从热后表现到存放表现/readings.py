"""Consolidate two readings of the same plots. No fitting or signal direction selection."""
from freeze import *
def read(p):return inp('source/'+p+'.csv')
def dec(x):return round(float(x),8)
def mid(x):return (x[0]+x[1])/2
def axis(p):
 return {'F':(Q('3101.5'),Q(2062),40,120),'J':(Q('574.5'),Q('63.8'),0,100),
 'O':(Q('1234.414'),Q('68.452'),0,Q('3.5')),'WA':(Q(471),Q(96),0,120),'WB':(Q(471),Q(96),0,120)}[p]
def conv(p,y):
 a,b,l,h=axis(p)
 return l+(h-l)*(a-y)/(a-b)
def prepare():
 own={(r['panel'],int(r['pos']),r['series']):Q(r['y'])if r['y']else None for r in read('review')}
 pts={};rows=[];diff=[]
 for pn,n in [('F','independent'),('J','other'),('O','opt'),('W','wang')]:
  for rec in read(n):
   p=pn+rec.get('panel','');i=int(rec.get('day',rec.get('pos')));k=rec['series']
   key=p,i,k
   a,b=Q(rec['low']),Q(rec['high'])
   v=own[key]
   if v is not None:
    a,b=min(v,a),max(v,b)
    if rec['y']:diff.append((p,i,k,dec(abs(v-Q(rec['y'])))))
   assert a<=b and key not in pts
   pts[key]=[a,b]
 assert pts.keys()==own.keys() and len(pts)==148
 # Merge unresolved points symmetrically. J11B is absent in every analysis.
 def fuse(p,i,k,h):
  vals=pts[p,i,k]+pts[p,i,h]
  pts[p,i,k]=pts[p,i,h]=[min(vals),max(vals)]
 for k in labels[1:]:fuse('F',0,'LS',k)
 for i,k,h in [(5,'LD','BS'),(14,'BD','BS')]:fuse('F',i,k,h)
 for j in (1,3):fuse('WA',j,'A','B')
 for j in (1,2,3,4,6):fuse('WB',j,'A','B')
 for (p,i,k),(a,b)in pts.items():
  missing=(p,i,k)==('J',11,'B')
  ref=(p=='F'and i==0)or(p in ('O','WA','WB')and i==1)
  rows.append((p,i,k,dec(a),dec(b),'missing' if missing else 'baseline' if ref else 'used',
       '' if missing else dec(conv(p,b)),''if missing else dec(conv(p,a)),''if missing else dec(conv(p,mid([a,b])))))
 put('points.csv','panel pos series y_lo y_hi status value_lo value_hi center',rows)
 put('differences.csv','panel pos series abs_centers_px',diff)
 print('Two reads, absolute pixel differences:',[(p,len(d),max(d))for p in ('F','J','O','WA','WB')if(d:=[r[-1]for r in diff if r[0]==p])])
if __name__=='__main__':prepare()
