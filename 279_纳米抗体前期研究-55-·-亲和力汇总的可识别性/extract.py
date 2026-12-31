from pathlib import Path
import xml.etree.ElementTree as ET
import sys, csv, hashlib
p=Path(sys.argv[1]if len(sys.argv)>1 else "tmp/Fridy24.xml")
t=ET.fromstring(p.read_bytes())
table=t.find(".//table-wrap[@id='tbl1']")
flat=lambda z:"".join(z.itertext()).strip()
rows=table.findall('.//tbody/tr')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='8e16b026daa7f5787826615a081f94723ef44cac9c866e74b8abc0c4eef9425b'
assert len(rows)==40
out=[];scope=[];caps=[]
for i,r in enumerate(rows,1):
    c=[flat(x)for x in r]
    block='A'if i<=12 else 'B'if i<=21 else 'C'if i<=29 else 'D'
    if i in [34,35,38,39]:
        assert len(c)==4 or r[0].find('.//xref') is not None or c[0].endswith('a')
        reason='multistate'
    elif '<'in ''.join(c[1:]) or 'n/a' in c[1:]:
        reason='bound'
        assert c[2].startswith('<')and c[3].startswith('<')and c[5]=='n/a'
        caps.append((i,c[1],c[2][1:],c[3][1:],c[4],c[6]))
    else:
        assert len(c)==8 and all('E'in x for x in c[1:7])
        reason='included';out.append((i,block,*c[1:]))
    scope.append((i,block,reason))
def write(name,labels,rows):
    with Path('source/'+name+'.csv').open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(labels.split());w.writerows(rows)
write('reported','row block X Y Z u v w n',out)
write('limits','row X Y Z u w',caps)
write('scope','row block status',scope)
print('Table 1:',len(rows),'rows,',len(out),'included')
