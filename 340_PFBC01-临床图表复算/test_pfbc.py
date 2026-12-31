"""Cross-check public summaries, brute-force small inputs, and both search programs."""
from fractions import Fraction as Q
import itertools as it
import unittest,json,sys,subprocess,random
from pathlib import Path
from readers import blocks,study,difference,matched_summary,CYCLE,SITES,FINE,is_split,clinical
from source import read,scale,paper,six,PET,series
from ranks import score,extreme
from matched import joint

ROOT=Path(__file__).resolve().parent
D=json.loads((ROOT/'results.json').read_text(encoding='utf8'))
FOLDER=Path(sys.argv.pop(1)).resolve() if len(sys.argv)>1 else ROOT/'inputs'
X=FOLDER/'pfbc.xlsx'
R=read(X)

def cross(name):
    got=json.loads(subprocess.check_output([sys.executable,'-B',str(ROOT/name),str(X)]))
    baseline=json.loads((ROOT/'checks.json').read_text(encoding='utf8'))[name]
    def comparable(v):
        if isinstance(v,float):return round(v,10)
        if isinstance(v,list):return [comparable(x)for x in v]
        if isinstance(v,dict):return {k:comparable(x)for k,x in v.items()}
        return v
    if comparable(got)!=comparable(baseline):raise ValueError('Independent output mismatch: '+name)
    return got

class Check(unittest.TestCase):
    def test_bibliography(self):
        if (FOLDER/'PFBC01.pdf').exists() and (FOLDER/'supplement.pdf').exists():
            self.assertTrue(paper(FOLDER))
        else:self.skipTest('Optional article and supplement PDF checks')
    def test_disagreements(self):
        x=cross('check.py')
        self.assertEqual(x['verified_kappas'],20)
        for site,j in x['sites'].items():
            z=D['readers']['rows'][site]
            self.assertEqual(z['gap40'],j['delta40']['split'])
            for l,k in enumerate(['PFBC01','FDG']):
                self.assertEqual(z['raw'][l]['split'],j[k]['split'])
                self.assertEqual(z['raw'][l]['majority'],j[k]['majority'])
                self.assertAlmostEqual(z['raw'][l]['kappa'],float(Q(j[k]['kappa'])),8)
        for name,sgn in [('Femur',1),('Femoral_head',-1)]:
            self.assertTrue(all(sgn*Q(k)>0 for k in x['sites'][name]['delta40']['kappa_defined_only']))
        a=x['diagnostic']
        self.assertEqual([a['PFBC01'],a['FDG']],D['accuracy']['diagnostic'])
        for i,t in D['accuracy']['subsets'].items():
            self.assertEqual(t,a['conditional_40'][i])
    def test_bone_granularity(self):
        z=cross('or_check.py')
        for bone in ['Femur','Humerus']:
            for j,pet in enumerate(['PFBC01','FDG']):
                q=z[pet+'_'+bone]
                for label,out in [('hidden','whole_unanimous_any_split'),('no_common_positive_part','whole_all_yes_neither_part_all_yes')]:
                    n=D['readers']['bones'][bone][label]['total'][j]
                    for rule in ['OR_fixed','OR_counts_only','without_OR']:
                        a,b=q[rule][out]
                        self.assertTrue(a<=n<=b)
        self.assertEqual(z['PFBC01_Femur']['OR_fixed']['whole_all_yes_neither_part_all_yes'],[4,8])
        self.assertEqual(z['FDG_Femur']['OR_fixed']['whole_all_yes_neither_part_all_yes'],[0,0])
    def test_cluster_counts(self):
        # At most seven P scans have >3 split sites. At least 19 F scans
        # have >3 after dropping one. This proves a lower bound of 12.
        a,b=blocks(R)
        count=lambda r:sum(is_split(r[k])for k in SITES)
        self.assertEqual([sum(count(r)>3 for r in z) for z in [a,b]],[7,20])
        self.assertEqual(D['readers']['nine']['fewer_per_block'],[12,35])
        self.assertEqual(D['readers']['nine']['gap40'],[-100,-37])
        self.assertEqual(D['readers']['eleven']['gap40'],[-78,1])
        self.assertEqual(sum(len(b) for g in (a,b) for b in g),1316)
    def test_subsets_brute_force(self):
        rng=random.Random(229)
        for _ in range(20):
            a=[0,0,1,1,2,2,3,4];b=[0,1,1,2,3,4]
            rng.shuffle(a);rng.shuffle(b)
            p,f=list(enumerate(a)),list(enumerate(b))
            for k in (4,5,6):
                def all_rows(data):
                    return [(sorted(v for _,v in t),score(t))for t in it.combinations(data,k)]
                x,y=all_rows(p),all_rows(f)
                self.assertEqual(Q(*extreme(p,k,False)[:2]),min(Q(*z)for _,z in x))
                self.assertEqual(Q(*extreme(f,k,True)[:2]),max(Q(*z)for _,z in y))
                gap=min(v[0]-w[0]for u,v in x for t,w in y if u==t)
                self.assertEqual(joint(p,f,k)['worst_gap_pairs'],gap)
    def test_block_brute_force(self):
        a=[0,1,1,3,4];b=[0,2,2,3]
        for n in (2,3,4):
            q=matched_summary([a,b],n)
            combos=[list(zip(x,y)) for x in it.combinations(a,n) for y in it.permutations(b,n)]
            for k,fn in [('fewer_per_block',lambda x,y:x<y),('more_per_block',lambda x,y:x>y),('gap40',lambda x,y:x-y)]:
                v=[sum(fn(i,j)for i,j in c)for c in combos]
                self.assertEqual(q[k],[min(v),max(v)])
    def test_scale(self):
        a=scale(R)
        self.assertEqual(a,D['scales'])
        self.assertEqual([x['counts_3D_pelvis_total'] for x in a.values()],[[25,25,0],[23,23,0]])
        self.assertEqual([x['counts_5J_total_twice_total'] for x in a.values()],[[43,0,43],[32,0,32]])
    def test_correlations(self):
        h=six(R)
        self.assertEqual(h,D['figure6'])
        # Cross-check Spearman with a pairwise midrank calculation
        from math import sqrt
        for suffix in 'ABCDEF':
            for pet in PET:
                rows=series(R,'6'+suffix,pet)
                def center(t):return [sum((x>y)-(x<y)for y in t) for x in t]
                x,y=map(center,zip(*rows))
                rho=sum(i*j for i,j in zip(x,y))/sqrt(sum(i*i for i in x)*sum(j*j for j in y))
                self.assertAlmostEqual(rho,h['6'+suffix+' '+pet]['spearman'],7)
    def test_response(self):
        self.assertEqual(clinical(R)['response'],[[11,6,8,0],[4,6,3,2]])
        self.assertEqual(clinical(R)['nested_response_gain'],[2,8])
    def test_matching_crosscheck(self):
        r=cross('rank_check.py')
        self.assertEqual(r['matched38']['concordant'],D['matched_38']['PFBC01'])
        for row in D['unrestricted']:
            z=r['any_subsets'][str(row['n'])]
            self.assertEqual(Q(*row['p_min']),Q(*z['PFBC01_min']))
            self.assertEqual(Q(*row['f_max']),Q(*z['FDG_max']))
        for row in D['matched']:
            z=r['same_percentages'][str(row['n'])]
            self.assertEqual(z['histograms'],row['histograms'])
            self.assertEqual(z['net'],row['worst_gap_pairs'])
        self.assertEqual([r['worst_gap_pairs'] for r in D['matched']],[65,43,29,17,5,-6])

if __name__=='__main__':unittest.main(verbosity=2)
