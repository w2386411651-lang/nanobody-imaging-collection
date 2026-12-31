from fractions import Fraction as Q
from itertools import combinations,product
from collections import Counter
from pathlib import Path
import csv, math
def get(n):
    return list(csv.DictReader(Path(n+'.csv').read_text(encoding='utf8').splitlines()))
def put(n,fields,rows):
    with Path(n+'.csv').open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields.split());w.writerows(rows)
def data(p):
    return [{k:Q(v)if v and k not in ('series','table_cell','status','plate_row')else v for k,v in r.items()}for r in get('source/observations')if r['series']==p]
def quantitative(p,allow=False):
    return [r for r in data(p)if r['status']=='value'or allow and r['status']=='approx']
def signal(r,bg=False):
    return r['signal']-int(bg)*r['background']
def sign(x):return (x>0)-(x<0)
def direction(a,b,bg=False):
    return sign((signal(a,bg)-signal(b,bg))*(b['kd']-a['kd']))
def score(L):
    c=Counter(L);n=sum(c.values());return [n,c[1],c[-1],c[0],str(Q(c[1]*2+c[0],2*n)) if n else '']
def pairs(g,bg=False,near=False):
    z=sorted(g,key=lambda r:signal(r,bg))
    return list(zip(z,z[1:])) if near else list(combinations(z,2))
def summary(g,bg=False,near=False):
    return score(direction(a,b,bg)for a,b in pairs(g,bg,near))
def same(g,h):
    return [r for r in g if r['plate_row']in {t['plate_row']for t in h}]
def run():
    measures=[];leave=[];detect=[]
    a=quantitative('I');b=quantitative('II');c=quantitative('II',True)
    assert (len(a),len(b),len(c))==(11,4,5)
    for ident,g in [('I',a),('II',b),('II_approx',c),('I_overlap',same(a,b)),('II_overlap',same(b,a)),('I_overlap_plus',same(a,c)),('II_overlap_plus',same(c,a))]:
        for bg in (False,True):
            for near in (False,True):
                s=summary(g,bg,near)
                measures.append((ident,int(bg),int(near),len(g),*s))
            bydel=Counter(tuple(summary([x for x in g if x!=r],bg)) for r in g)
            leave.extend((ident,int(bg),mult,*k)for k,mult in sorted(bydel.items()))
    for ident,g in [('I',a),('II',b),('II_approx',c)]:
        for bg in (False,True):
            for kind in (['NBD','all_unknown']if ident=='I' else ['NBD','text_NBD']):
                raw=data('I' if ident=='I'else 'II')
                others=[r for r in raw if (r['status']=='NBD' and not(kind=='text_NBD'and r['table_cell']=='F9'))or(kind=='all_unknown' and r['status']=='other')]
                s=score(sign(signal(i,bg)-signal(j,bg)) for i,j in product(g,others))
                v=summary(g,bg)
                ties=math.comb(len(others),2)
                w=Q((s[1]+v[1])*2+s[3]+v[3]+ties,2*math.comb(len(g)+len(others),2))
                detect.append((ident,int(bg),kind,len(g),len(others),*s,ties,w))
    put('observed','series subtract adjacent n pairs agree reverse tied concordance',measures)
    put('leave','series subtract times pairs agree reverse tied concordance',leave)
    put('detection','series subtract missing numeric unknown cross_pairs higher lower equal separation tied_missing bottom_score',detect)
if __name__=='__main__':run()
