"""Verify the two supplemental tables with original article XML files, no network."""
from rebuild import *
def txt(e):return ' '.join(''.join(e.itertext()).split())
extra=[]
for k,path,ix,sha in [('P',sys.argv[1],-4,'4674c83c721ab4d33965f61b07682f5b00b0351d3ef0fa775fbe038ce150c71f'),('L',sys.argv[2],-2,'dba199beb5bfd134db7ccedc15496bed00f450e39c7da6def239b1076e293dac')]:
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha
    tab=ET.parse(path).find('.//table-wrap')
    v=[]
    for row in tab.findall('.//tr')[1:]:
        w=[txt(f).split('±')[0].strip().strip('%')for f in row.findall('./td')]
        if 'n.d.'in w[ix]:continue
        v.append(pair(w[ix],w[ix+1]))
    extra.append([k,*mom(v)])
seen=list(csv.reader(Path('source/external.csv').read_text().splitlines()))[1:]
assert seen==[list(map(str,a))for a in extra]
print('Two external paper tables verified.')
