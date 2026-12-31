from public import *
config={
'base':dataset(),'addY':dataset('JCHY'),'five':dataset('JCHYT'),
'fusion':dataset('JCHYTF'),'onlyJ':dataset('J'),'onlyC':dataset('C'),
'onlyH':dataset('H'),'onlyF':dataset('F'),'onlyHF':dataset('HF'),
'onlyY':dataset('Y'),'onlyT':dataset('T'),
'JY':dataset('JY'),'JC':dataset('JC'),'JH':dataset('JH'),'JCY':dataset('JCY'),
'finite': [i for i in dataset() if math.isfinite(i.u)],
'grid3':dataset('JCY',common=True),'grid3_wide':dataset('JCY',common=True,wide=True)}
def clip(x):return min(70,max(40,x))
for key in ['base','five']:
    config[key+'_clip']=[i._replace(l=clip(i.l),u=clip(i.u),branches='clipped') for i in config[key]]
    r=config[key]
    for k in parts(r):config[key+'_no_'+k]=[i for i in r if i.s!=k]
    for a in r:config[key+'_no_'+a.i]=[i for i in r if i.i!=a.i]
if __name__=='__main__':
    save('records','sample id paper tm_lo tm_hi lo hi choices can_recover patterns gaps diff_lo diff_hi',
        ([k,*i,i.l-i.b,i.u-i.a] for k,r in config.items() if k in ['base','addY','five','fusion','grid3','grid3_wide'] for i in r))
    scores=[];edges=[];ineq=[];front=[];fits=[];tests=[];drop=[]
    for label,r in config.items():
        q=paths(r)
        scores.append([label,*stats(r),bound(q,inf),spread(q,2.5),spread(q,5)])
        for i,j,w in pairs(r):
            edges.append([label,i.i,j.i,j.a-i.b,w,max(0,w/2)])
        if label not in ['base','addY','five','fusion','JY','JCY','grid3','five_no_J']:continue
        for item in q:ineq.append([label,*item])
        for d in range(61):
            e=bound(q,d)
            front.append([label,d,e,spread(q,e)])
            for row in witness(r,e):fits.append([label,d,e,*row])
        for s in parts(r):
            tr=[a for a in r if a.s!=s];te=[a for a in r if a.s==s]
            x,a,b=bias(tr)
            y,c,h=bias(te)
            err=max(y,max(i.l-i.b for i in te)-b,a-min(i.u-i.a for i in te))
            tests.append([label,s,x,a,b,err,y,stats(tr)[5]])
        for unit in ['id','paper']:
            attr=(lambda x:x.i) if unit=='id' else (lambda x:x.s)
            ids=sorted(set(map(attr,r)))
            for e in [0,2.5,5,10,15,20]:
                edgeset=[(attr(a),attr(b)) for a,b,w in pairs(r) if w>2*e]
                for n in range(len(ids)):
                    solutions=[c for c in itertools.combinations(ids,n) if all(i in c or j in c for i,j in edgeset)]
                    if solutions:break
                for c in solutions:drop.append([label,unit,e,n,' '.join(c) or '-'])
    save('scores','sample '+cols+' free_offset D_at_2_5 D_at_5',scores)
    save('pairs','sample left right tm_margin diff error',edges)
    save('constraints','sample open count weight route comparisons',ineq)
    save('frontier','sample D error min_D',front)
    save('solutions','sample D error id shift f fitted allowed_point distance',fits)
    save('transfer','sample held train_error shift_lo shift_hi test_best test_in_sample train_mono',tests)
    save('removals','sample level tolerance count removed',drop)
    print('Main analyses:',len(scores),'subsets,',len(fits),'witness rows.')
