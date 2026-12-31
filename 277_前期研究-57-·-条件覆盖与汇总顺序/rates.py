"""Panel, support, weighting, leave-one-out, displayed resolution and crossing checks."""
from edges import *
from itertools import permutations
def bank(src):
    store={}
    for z in inp('source/'+src):
        p=z['panel']
        k= z.get('stratum',z.get('layer'))
        if p=='H':k=str(3-int(k))
        key=p+z.get('sheet_row',z.get('row'))
        store.setdefault(p,[]).append((k,key,*[F(z[c])for c in 'XYZ']))
    return store
def offset(z,e):
    k,key,x,y,v=z
    def shift(u,s):return u+e*last(norm(str(Decimal(u.numerator)/Decimal(u.denominator))))*s
    return k,key,shift(x,-1),shift(y,1),shift(v,1)
def parts(data):
    return {j:[z for z in data if z[0]==j]for j in sorted({z[0]for z in data})}
def block(rows):
    x,y,v=zip(*(r[2:]for r in rows))
    q=[j/i for i,j in zip(x,y)]
    return [avg(map(math.log,v)),avg(v),avg(y),avg(x),avg(map(math.log,q)),avg(q),avg(y)/avg(x)]
def center(sets,p=None):
    q=[block(rows)for rows in sets]
    w=[F(1,len(q))]*len(q) if p is None else [1-p,p]
    assert len(q)==len(w)
    a,b,c,d,e,f,h=[sum(z*t for z,t in zip(col,w))for col in zip(*q)]
    return [math.exp(a),b,c/d,math.exp(e),f,h]
def ratio(a,b):return [x/y for x,y in zip(a,b)]
def valset(a,b,p=None):return ratio(center(a,p),center(b,p))
def both(a,b):
    x,y=parts(a),parts(b);key=sorted(x.keys()&y.keys())
    return [x[k]for k in key],[y[k]for k in key]
def edge(a,b):
    return [(u[2],u[3],v[3],v[2])for u,v in zip(map(block,a),map(block,b))]
def envelope(a,b):
    vals=lambda d:[(v,y/x)for _,_,x,y,v in d]
    return [peak(u)/other(v) for u,v in zip(zip(*vals(a)),zip(*vals(b)))for peak,other in [(min,max),(max,min)]]
def drop(a,b):
    for z in a+b:yield z[1],[t for t in a if t!=z],[t for t in b if t!=z]
pan=bank('visible')|bank('tag')
E,H,A,B,C=[pan[t]for t in 'EHABC']
rows=[];bounds=[];edges=[];paths=[]
fields='G R P Gq Rq layerP'
def add(name,test,key,a,b,p=None):
    rows.append([name,test,key,*map(n,valset(a,b,p))])
def test(name,x,y):
    add(name,'all','-', [x],[y])
    add(name,'own_equal','-',list(parts(x).values()),list(parts(y).values()))
    if name!='EH':
        add(name,'first3','-',[x[:3]],[y])
    else:
        a,b=both(x,y)
        for j in [0,F(1,2),1]:
            add(name,'shared',str(j),a,b,j)
        for k in range(2):
            add(name,'equal_one_label',str(k+1),[a[k]],[b[k]])
        for seq in product(*a,*b):
            add(name,'one_per_layer','|'.join(z[1] for z in seq),[[s]for s in seq[:2]],[[s]for s in seq[2:]])
        for seq in product(*parts(x).values(),*parts(y).values()):
            add(name,'one_per_own','|'.join(z[1] for z in seq),[[s]for s in seq[:3]],[[s]for s in seq[3:]])
    for k,u,v in drop(x,y):
        add(name,'delete_all',k,[u],[v])
        if name=='EH':add(name,'delete_shared',k,*both(u,v))
    for e in [0,F(1,2),1]:
        def moved(t):return [offset(z,t)for z in x],[offset(z,-t)for z in y]
        low=envelope(*moved(-e));high=envelope(*moved(e))
        bounds.append([name,str(e),*map(n,[low[0],high[1],low[2],high[3]])])
        for t in sorted(set([-e,e])):
            u,v=moved(t)
            add(name,'precision_all',str(t),[u],[v])
            if name=='EH':
                a,b=both(u,v)
                add(name,'precision_shared',str(t),a,b)
                add(name,'precision_layer1',str(t),a,b,0)
                add(name,'precision_layer2',str(t),a,b,1)
                z=edge(a,b)
                if not any(line[0]==str(t) for line in edges):
                    edges.append([str(t),*map(n,check(z))])
                # Unique crossing. For P, opposite endpoint signs force one positive root in odds.
                if t==0:
                    for idx,k in enumerate(fields.split()):
                        l,h=F(0),F(1)
                        assert valset(a,b,l)[idx]<100<valset(a,b,h)[idx]
                        for _ in range(46):
                            m=(l+h)/2
                            if valset(a,b,m)[idx]<100:l=m
                            else:h=m
                        paths.append([k,n((l+h)/2)])
test('EH',E,H)
test('AB',A,B)
test('AC',A,C)
add('ABC','pooled_only','-',[A],[B+C])
edges.append(['synthetic',*map(n,check(synthetic()))])
put('rates','pair rule id '+fields,rows)
put('allweights','pair width Z_min Z_max q_min q_max',bounds)
put('edge_check','shift vmin vmax equal min_l min_h max_l max_h T V K',edges)
put('crossings','method p_at_100',paths)
# Plotted data and per-layer effective values for the offline page
a,b=both(E,H)
put('layers','panel k logZ R Y X logq Rq P',[[p,k,*map(n,block(s))]for p,sets in [('E',a),('H',b)]for k,s in enumerate(sets,1)])
put('path','p '+fields,[[n(F(j,100)),*map(n,valset(a,b,F(j,100)))] for j in range(101)])

# Audit of the stored summary formulas. Include blank (ignored), mean (not ignored).
raw=inp('source/tag');stat=inp('source/tag_stats')
results=[]
for p in ['A','BC']:
    for c,key in zip('JKLM',['X','Y','Z','check']):
        arr=[F(z[key])for z in raw if z['panel']in p]
        cache=[F(z['cache'])for z in stat if z['panel']==p and z['address'][0]==c]
        mu=avg(arr);sd=pop(arr);modified=pop(arr+[mu])if p=='A'else sd
        sem=modified/math.sqrt(4 if p=='A' else 3)
        for i,j in zip(cache,[mu,modified,sem],strict=True):assertclose(i,j)
        results.append([p,c,*map(n,[mu,modified,sem,sd,sd*math.sqrt(len(arr)/(len(arr)-1))])])
put('sd_check','set column mean cacheSD next_row pop_entries sample_entries',results)
shifts=[]
for q in permutations(C):
    vals=[(x[4]+y[4])/2 for x,y in zip(B,q)]
    shifts.append(['|'.join(z[1]for z in q),*map(n,[avg(vals),pop(vals),pop(vals)*math.sqrt(1.5)])])
put('pairing','C_order mean popSD sampleSD',shifts)
print('Ratios:',len(rows),'scenarios;',len(shifts),'hypothetical pairings')
