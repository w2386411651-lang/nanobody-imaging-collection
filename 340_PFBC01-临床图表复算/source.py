"""Check source bytes and extract only the relevant clinical figures."""
from collections import Counter
from pathlib import Path
from hashlib import sha256
from openpyxl import load_workbook
from ranks import require,cor

HASHES={'pfbc.xlsx':'6194b05736ed650c38d328629bf7e665cb302cb7e2d2429996c08844b51d48c1',
        'PFBC01.pdf':'eb87a220a2c63620f50580e065a6950b794da7ab40f46af8bbf94abe886a0fae',
        'supplement.pdf':'0f33f281445f2761db3199e2a7020cabaaef7c37b7b343f0fdf254f61a479294'}
PET=['68Ga-BCMA','18F-FDG']

def verify(path,key):
    require(sha256(Path(path).read_bytes()).hexdigest()==HASHES[key],'Source mismatch '+key)

def read(path):
    verify(path,'pfbc.xlsx')
    book=load_workbook(path,read_only=True,data_only=False)
    out={}
    for name in ['3D','4B','4C','4D','4E','5C','5D','5E','5G','5H','5I','5J','7B','7C']+['6'+v for v in 'ABCDEF']:
        rows=list(book['Fig. '+name].values)
        require(not any(x is None or str(x).startswith('=') for row in rows for x in row),name)
        if name=='6E':require(rows[0]==('Overall burden','PET','BM % plasma cells'),name)
        if name=='7B':require(rows[0]==('Site','reader 1','reader 2','reader 3','PET'),name)
        if name=='3D':require(rows[0]==('Overall burden','PET','BCMA staining'),name)
        out[name]=rows[1:]
    book.close()
    return out

def paper(root):
    from pypdf import PdfReader
    def pages(key):
        verify(root/key,key)
        return [''.join(p.extract_text().split()) for p in PdfReader(root/key).pages]
    p=pages('PFBC01.pdf');s=pages('supplement.pdf')
    require(len(p)==14 and len(s)==17,'Page counts')
    for page,query in [(1,'including40withpaired'),(4,'Among8patientswithVGPRorPR'),
                       (4,'n=11'),(10,'Figure7.'),(12,'Clopper'),(12,'Spearman'),(12,'majorityconsensus')]:
        require(query in p[page-1],query)
    require('115253746547191121' in s[14],'S2 intervals')
    for f in ['(n=50)','onepatientunderwenttwo','anotherpatientunderwentthree','16(32%)','6(12%)']:
        require(f in s[15],f)
    return True

def series(rows,s,pet):
    if s=='6F':return [(float(x),float(y)) for t,x,y in rows[s] if t==pet]
    return [(float(x),float(y)) for x,t,y in rows[s] if t==pet]

def six(rows):
    reference=[['0.325','0.136'],['0.34','-0.035'],['0.437','0.257'],
               ['0.433','0.352'],['0.682','0.37'],['0.343','0.357']]
    report={}
    for ch,pair in zip('ABCDEF',reference):
        s='6'+ch
        for pet,r in zip(PET,pair):
            z=series(rows,s,pet)
            p,q=cor(z)
            decimal=len(r.split('.')[1])
            require(round(p,decimal)==float(r) and round(q,decimal)!=float(r),'Check printed correlations')
            report[s+' '+pet]=dict(n=len(z),figure=r,pearson=p,spearman=q)
    return report

def scale(rows):
    def units(v):
        u=float(v)*10000
        require(abs(u-round(u))<1e-7,'Precision')
        return round(u)
    out={}
    for pet in PET:
        def column(s,g=None,m=1):
            return [units(x)*m for t,x,c in rows[s] if t==pet and (g is None or c==g)]
        totals={}
        for v,groups,k in [('4BCDE',['Control','sMM','PCL','MM'],1),('5GHIJ',['MM','CR','PR'],2)]:
            for g in groups:
                values=[column(v[0]+letter,g) for letter in v[1:]]
                require(len(set(map(len,values)))==1,'Region lengths')
                sums=list(map(sum,values))
                require(sum(sums[:3])==sums[3]*k,'Group sum')
                totals[v[0]+' '+g]=dict(n=len(values[0]),sum_units=sums,scale=k)
        overall=Counter(column('6F'))
        pelvic=Counter(column('4D')+column('5I','PR'))
        fig3=Counter(units(x)for x,t,_ in rows['3D'] if t==pet)
        fifth=Counter(column('5J'))
        sixth=Counter(units(x)for x,t,_ in rows['6E'] if t==pet)
        inter=lambda h,j:sum((h&j).values())
        require(overall==Counter(column('4E')+column('5J','PR',2)),'Total reconciliation')
        require(sixth<=overall,'6E scale')
        require(fig3<=pelvic and not fig3&overall,'3D scale')
        require(not fifth&overall and Counter(column('5J',m=2))<=overall,'5J scale')
        require(Counter(column('5J','MM',2))==Counter(column('4E','MM')),'MM scale')
        out[pet]=dict(totals=totals,counts_3D_pelvis_total=[sum(fig3.values()),inter(fig3,pelvic),inter(fig3,overall)],
            counts_5J_total_twice_total=[sum(fifth.values()),inter(fifth,overall),inter(Counter(column('5J',m=2)),overall)],
            counts_6E_total=[sum(sixth.values()),inter(sixth,overall)])
    return out
