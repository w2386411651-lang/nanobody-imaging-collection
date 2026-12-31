"""Partial identification of paired readouts, not individual folding fractions."""
from itertools import product

def within(n,h,f):
    low=max(h+f-n,0)
    high=min(h,f)
    return {'both':[low,high],'clear_not_restored':[h-high,h-low],
            'symmetric_difference':[h+f-2*high,h+f-2*low]}

def bound(n,r,o,f,g,nested=False):
    # X = orange clear but not red clear, excluding both endpoint recoveries
    # Minimize/maximize |X| over all placements of sets with these margins.
    assert all(0<=k<=n for k in (r,o,f,g))
    if nested:assert r<=o
    lo=max(0,o-r)
    hi=lo if nested else min(o,n-r)
    return [max(0,lo-f-g),min(hi,n-max(f,g))]

def exact(n,r,o,f,g,nested=False):
    # Independent check. All feasible overlaps of clear and recovery sets.
    values=set()
    for shared_clear in range(max(0,r+o-n),min(r,o)+1):
        if nested and shared_clear!=r:continue
        switched=o-shared_clear
        for shared_recovery in range(max(0,f+g-n),min(f,g)+1):
            union=f+g-shared_recovery
            for overlap in range(max(0,switched+union-n),min(switched,union)+1):
                values.add(switched-overlap)
    assert sorted(values)==list(range(min(values),max(values)+1))
    return [min(values),max(values)]

def analyze(fig):
    colors=('red','orange')
    a,b,c=[fig['panels'][key] for key in 'ABC']
    r,o=[a[z]['matches_68'][0] for z in colors]
    f,g=[c[z]['matches_68'][0] for z in colors]
    result={}
    for tag,(i,j) in [('heating',(r,o)),('heating_minus_one',(r,o-1)),
                      ('cooling_visible',tuple(b[z]['visible_baseline'] for z in colors)),
                      ('cooling_grid',tuple(b[z]['columns_to_right'] for z in colors))]:
        result[tag]={'counts':[i,j,f,g],'red':within(68,i,f),'orange':within(68,j,g),
                     'no_link':bound(68,i,j,f,g),'nested':bound(68,i,j,f,g,True)}
        for nested in (True,False):
            assert bound(68,i,j,f,g,nested)==exact(68,i,j,f,g,nested)
    for key in ('grid_2','grid_4'):
        ranges=[panel[z][key] for panel in [a,c] for z in colors]
        valid=list(product(*(range(i,j+1) for i,j in ranges)))
        lower=[bound(68,*v)[0] for v in valid]
        result[key]={'ranges':ranges,'lowest_bound':min(lower),'scenarios':len(valid)}
    return result
