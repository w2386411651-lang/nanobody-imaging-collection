from analysis import *
def read(file):
 with open(file,encoding='utf8')as f:return list(csv.DictReader(f))
def broad():
 data={}
 for r in read('contrast.csv'):
  n=int(r['figure'])
  low,high,y0,y1=map(float,[r['low_value'],r['high_value'],r['axis_bottom'],r['axis_top']])
  val=lambda y:low+(high-low)*(y0-y)/(y0-y1)
  for m in ('0','3','6'):
   if not r['band'+m]:continue
   a,b=map(int,r['band'+m].split('-'))
   data.setdefault(str(int(n>=6)+1)+'/'+m,{})[r['series']]=[max(low,val(b+1.5)),val(a-1.5)]
 result={}
 for k in ('1','2'):
  seq=[(t['R'],t['H'],[int(k),int(z[2:]),0])for z,t in data.items()if z[0]==k and 'R'in t and 'H'in t]
  w=fit(seq)
  if w['s']==1:
   g=sqrt(w['lo']*w['hi'])
   example=[]
   for (l,h),(a,b),(_,m,_)in seq:
    r=max(l,a/g)
    assert l-1e-8<=r<=h+1e-8 and a-1e-8<=r*g<=b+1e-8
    example.append([m,r,r*g])
   w['example']=example
  result[k]=w
 return dict(envelopes=data,test=result)
def history():
 vals={}
 for h in [0,1,2]:
  src=read('dual.csv');rows=[]
  for r in src:
   if r['month']=='0':continue
   def band(k):
    m=float(r[k]);w=float(r['pm_'+k])*h+.0005
    return m-w,m+w
   rows.append((band('R'),band('H'),[int(r['table']),int(r['month']),1]))
  z=graph(rows)
  monthly={}
  for t in (1,2,3,6,9,12):
   q=fit([v for v in rows if v[-1][1]==t]);monthly[t]=q
  vals[h]=dict(fixed=fit(rows),month_only=max(w['s']for w in monthly.values()),months=monthly,both=z,drop=[graph(rows[:i]+rows[i+1:])['s']for i in range(len(rows))])
 return vals
def tab():
 source=[('N',0,4.56,2.08,9.48),('P1',1.77,3.95,1.57,6.18),('P2',3.09,4.51,1.74,7.87),('P3',9.06,4.18,1.86,7.75)]
 out=[]
 for n,agg,k,a,b in source:
  l=(b-.005)/(a+.005);h=(b+.005)/(a-.005)
  out.append(dict(panel=n,aggregate_pct=agg,K=k,ratio=b/a,rounded_compatible=max(l,k-.005)<=min(h,k+.005)))
 return out
if __name__=='__main__':save('contrast',dict(earlier=history(),independent=broad(),published=tab()))
