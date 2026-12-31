from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations, permutations
from collections import Counter
import csv, math, hashlib
from triplicate import moments, from_variances, compare, _relations

def inp(n):
    return list(csv.DictReader(Path(n+'.csv').read_text(encoding='utf-8-sig').splitlines()))
def put(n,fields,rows):
    with open(n+'.csv','w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(fields.split());w.writerows(rows)
def get_raw():
    return {r['id']:tuple(Q(r[k]) for k in ('y1','y2','y3')) for r in inp('source/triplets')}
def pub():
    return {r['id']:(Q(r['mean']),Q(r['sd'])**2) for r in inp('source/published')}
def load_summary():
    return {r['id']:(Q(r['mean']),Q(r['sample_variance']))for r in inp('summaries')}
def aggregate():
    m={k:moments(v) for k,v in get_raw().items()}
    m.update(pub())
    assert len(m)==512
    put('summaries','id mean sample_variance',[(k,*v)for k,v in m.items()])

parts={'Hu_2':['H2','H3'],'Hu_3':['H3D'],'Kabir_4':['K4C','K4D','K4E'],'Kabir_2':['K2C'],
       'Liu':['L1','L2','L3'],'Barykina':['B1c','B1e','B1f'],'B_cross':['B1cX','B1eX','B1fX'],
       'Dal':['DC','DE'],'Dal_controls':['DD','DF']}
def cohort(p):return next(k for k,v in parts.items() if p in v)
def mm(data,a,b):
    x,u=data[a];y,v=data[b]
    return (y,v,x,u)if y>x else (x,u,y,v)
def caps(d,u,v):
    # Input is nonnegative difference of means and two exact sample variances.
    l,h=from_variances(d,u,0,v)
    U,V=max(u,v),min(u,v)
    prob=Q(0) if not d else 9*d*d/(d*d+Q(2,3)*(U+V))
    cant=math.ceil(prob)
    simple=sum(compare(d,i,U,j,V)>0 for i in (2,1,-1) for j in (2,1,-1))
    rel=_relations(d,U,V)
    paired_min=sum(rel[i]>0 for i in (6,3,0))
    paired_max=sum(_relations(-d,U,V)[i]<0 for i in (6,3,0))
    assert max(cant,simple)<=l<=h<=9
    return l,h,cant,simple,max(cant,simple),paired_min,paired_max

def main():
    d=load_summary()
    rows=[]
    for r in inp('source/comparisons'):
        a,b=r['a'],r['b'];m,u,n,v=mm(d,a,b)
        safe=all(z>=0 and 3*z*z>=4*q for z,q in ((m,u),(n,v)))
        s=caps(m-n,u,v)
        pop=from_variances(m,Q(3,2)*u,n,Q(3,2)*v)
        rows.append((r['pair'],cohort(r['panel']),r['panel'],r['flag'],int(m==n),*s,int(safe),*pop))
    put('bounds','pair study panel flag tie low high cantelli coordinate baseline paired_min paired_max nonnegative_all pop_low pop_high',rows)
    print('locked:',len(rows),hashlib.sha256(Path('bounds.csv').read_bytes()).hexdigest())
if __name__=='__main__':
    aggregate()
    main()
