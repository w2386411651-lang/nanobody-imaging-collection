from sources import *
from collections import defaultdict
from itertools import combinations,product
def images():
 p=Path('source/Zenodo14945366_S2.xlsx')
 assert sha256(p.read_bytes()).hexdigest()=='ed41244fc3a8922fe67ebfd5dd656ea52e6484d75fce6950e63f4a05125d67dd'
 output={};audit=[]
 with ZipFile(p)as z:
  heads=E.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet')
  rels={s.get('Id'):s.get('Target')for s in E.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
  ss=[''.join(v.text or ''for v in item.findall('.//{*}t'))for item in E.fromstring(z.read('xl/sharedStrings.xml'))]
  for tag in 'ABCDEFGH':
   sheet='SFig E'if tag=='E'else 'SFig 2'+tag+(' 'if tag=='G'else '')
   head,=[h for h in heads if h.get('name')==sheet]
   rid=next(v for k,v in head.attrib.items()if k.endswith('}id'));target=rels[rid]
   root=E.fromstring(z.read(target.lstrip('/')if target.startswith('/')else 'xl/'+target))
   groups=defaultdict(list)
   for row in root.findall('.//{*}row'):
    r=int(row.get('r'))
    vals=[]
    for c in row.findall('{*}c'):
     t=c.findtext('{*}v');assert c.find('{*}f')is None and t is not None
     assert c.get('r')==col(len(vals)+1)+str(r)
     vals.append(ss[int(t)]if c.get('t')=='s'else F(t))
    if r==1:
     assert vals[1:]==['Replicate','AF647_detections','AF488_detections','Coincident_detections'];continue
    x,rep,c,d,e=vals
    assert d>0 and 0<=e<=d and rep in ('1','2','3')
    groups[rep,x].append((d,e,r))
   for (rep,x),lst in sorted(groups.items()):
    q=sum(e/d for d,e,r in lst)/len(lst)
    pooled=sum(e for d,e,r in lst)/sum(d for d,e,r in lst)
    key='Z_'+tag+'_'+rep+'_B'
    output.setdefault(key,[]).append([str(x),[i for _,_,i in lst],[str(q),str(pooled)]])
    audit.append([sheet,rep,str(x),len(lst),str(q),str(pooled)])
 assert sum(r[3]for r in audit)==4298
 assert len(output)==24 and len(audit)==174
 return output,audit
def dataset(mode):
 if mode in ('field','pool'):
  v,audit=images()
  curves={k:tocurve([[x,idx,[y[int(mode=='pool')]]]for x,idx,y in t])for k,t in v.items()}
 else:
  v=raw()[0]
  if mode=='means':v={k:[[x,i,[str(sum(map(F,y))/len(y))]] for x,i,y in r]for k,r in v.items()}
  curves={k:tocurve(t)for k,t in v.items()}
 gr={}
 for k,c in curves.items():
  g,i,side=k.rsplit('_',2);gr.setdefault(g,{})[i+side]=c
 return gr
def pairs(group):
 labels=sorted(group,key=lambda tag:tag[::-1])
 for i,j in combinations(labels,2):
  yield i+':'+j,'null'if i[1]==j[1]else 'paired'if i[0]==j[0]else 'cross',group[i],group[j]
if __name__=='__main__':
 assert __debug__
 v,a=images();dump('source/imaging.json',v);print(len(a),min(r[3]for r in a),max(r[3]for r in a))
 for mode in ('native','means','field','pool'): print(mode,sum(1 for g in dataset(mode).values()for t in pairs(g)))
