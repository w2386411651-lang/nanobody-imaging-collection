"""Rebuild deidentified numerical extracts from a folder with the four source files.
No unpickling. Only inspect data tokens of a fixed, hash-verified archive."""
import csv,sys,struct,hashlib,json,pickletools
from collections import defaultdict
from bisect import bisect_left
from pathlib import Path
from xml.etree import ElementTree as ET
SHA=['c2678e9221a6625b93a5c7ac48946323cacaabfc7c7ce42c9dbf9263a9cea000',
'c129be7c24ffe46188835d45e569bb01cfc3edc3c1390dddc86f9990a3150bb6',
'decea9e949d5175c4f558c4fa42aa97abec29064a754fbd7ba61ddb89ed6e751',
'140fcea10da09c53dc957a84182ca9a851deb86d1f70f1fdcebe3eb02978bae7']
FILES=['manually_selected_full_study_all_temps.csv','nanomelt_fitted_results.pkl','nanodsf_plots.ipynb','PMC11730357.1.xml']
def static(buf):
 group=defaultdict(list);i=0
 for o,a,pos in pickletools.genops(buf):
  op=o.name
  if op=='EMPTY_DICT':names=[];values={};arrays=[];i+=1
  elif op=='SHORT_BINUNICODE':names.append(a)
  elif op=='BYTEARRAY8':arrays.append(a)
  elif op=='SHORT_BINBYTES' and len(arrays)in (7,10):
   # the first float64 scalar directly after each pair of single-wavelength fit arrays
   values.setdefault(len(arrays),struct.unpack('<d',a)[0])
  elif op=='SETITEMS':
   if i==1:
    label=names[names.index('label')+1]
    assert 'Tm_single_350_fitting' in names and 'Tm_single_330_fitting'in names and names[0]=='parameters_fitted'
   else:
    assert len(names)==1;label=names[0]
   assert len(arrays)==10 and len(arrays[0])==48
   t,h,a,b,c,d=struct.unpack('<6d',arrays[0])
   x,y=(struct.unpack('<3000d',v)for v in arrays[2:4])
   j=bisect_left(x,t);assert 0<j<len(x)and x[j]>x[j-1]
   y0=y[j-1]+(y[j]-y[j-1])*(t-x[j-1])/(x[j]-x[j-1])
   err=abs(y0-(a+b+t*(c+d))/2)
   group[label].append([i,values[10],values[7],t,err])
 assert i==94 and len(group)==47 and all(len(g)==2 for g in group.values())
 return group
def write(name,head,rows):
 with open(Path('source')/name,'w',encoding='utf-8',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(rows)
def run(p):
 buf=[]
 for i,name in enumerate(FILES):
  path=p/name
  if not path.exists() and i in (1,3):path=p/('fitted.bin'if i==1 else 'source.xml')
  b=path.read_bytes();assert hashlib.sha256(b).hexdigest()==SHA[i];buf.append(b)
 rr=list(csv.reader(buf[0].decode('utf-8-sig').splitlines()))
 head=rr.pop(0);assert len(rr)==129 and len(set(r[0]for r in rr))==129
 assert [head[j]for j in (4,6,11,13,15,16)]==['D1 Tm Fit 350nm','D1 Tm Fit 330nm','D2 Tm Fit 350nm','D2 Tm Fit 330nm','Avg Tm','Std Tm']
 write('readings.csv','row p1 ratio1 steep1 b1 unused1 a1 unused2 p2 ratio2 steep2 b2 unused3 a2 unused4 avg sd',[[i,*r[1:17]]for i,r in enumerate(rr,1)])
 group=static(buf[1]);output=[]
 for j,row in enumerate(rr,1):
  if row[0]not in group:continue
  for k,d in enumerate(group[row[0]],1):output.append([j,k,*d])
 assert len(output)==70
 write('paired_fits.csv','row position archive_index a b f0 midpoint_residual',output)
 nb=json.loads(buf[2]);code='\n'.join(''.join(c['source'])for c in nb['cells']if c['cell_type']=='code')
 tokens=['data/'+FILES[0],"database['Std Tm']","database['Avg Tm']",'yerr=stds','figure2b.png','np.mean(stds)']
 assert all(s in code for s in tokens)
 xml=ET.fromstring(buf[3])
 caption=next(''.join(t.itertext()) for t in xml.findall('.//fig')if '129' in ''.join(t.itertext()))
 assert 'separate runs' in caption and '0.26'in caption and 'standard deviation'in caption
 evidence=dict(hashes=dict(zip(FILES,SHA)),rows=len(rr),plots=tokens,figure_caption_mean=0.26,records=94,labels=len(group),exact_ids=len(output)//2,duplicates_per_label=2)
 Path('source/check.json').write_bytes((json.dumps(evidence,indent=1)+'\n').encode())
 print(evidence)
if __name__=='__main__':
 assert __debug__
 run(Path(sys.argv[1]))
