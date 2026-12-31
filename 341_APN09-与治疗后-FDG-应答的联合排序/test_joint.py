"""Independent calculations and brute force checks. No network."""
import unittest,sys,json
from pathlib import Path
from itertools import product,combinations,combinations_with_replacement as cwr
from fractions import Fraction as F
from collections import Counter
from core import A,O,u,S,T,exact,check_ct,margins,normal,tables
from ordering import combined,certificates
from examples import record
from run import ROOT

D=json.loads((ROOT/'results.json').read_text(encoding='utf8'))
PDF=None


class Checks(unittest.TestCase):
    def test_inputs(self):
        if PDF:tables(PDF)
        self.assertEqual((len(A),len(O),sum(A+O),S,T),(27,14,13040,F(665,2),F(781,2)))
        self.assertEqual(len(margins()),9)
        possible=[list(x) for x in product([23],range(5),range(5),range(6),range(5)) if check_ct(x)]
        self.assertEqual(D['ct_tables'],possible)

    def test_joint_rule(self):
        # Score all C(14,4) placements independently via integer pair contributions.
        contrib=[int(2*u(A,[i])) for i in O]
        options=[sum(contrib[i] for i in ix) for ix in combinations(range(14),4)]
        self.assertEqual((len(options),min(options),max(options)),(1001,138,216))
        self.assertEqual(sum(contrib),665)
        self.assertEqual((540+min(options),540+max(options)),(678,756))
        self.assertEqual(min(540+k-sum(contrib) for k in options),13)

    def test_lex_and_flip(self):
        # Directly compare ordered pairs (binary result, image rank).
        for a,o in [([0,0,2],[0,1,2,2]),([0,1,1,3],[1,1,2])]:
            for m,k in product(range(len(a)+1),range(len(o)+1)):
                vals=[]
                for miss,ep in product(combinations(range(len(a)),m),combinations(range(len(o)),k)):
                    aa=[(int(i not in miss),x) for i,x in enumerate(a)]
                    oo=[(int(i in ep),x) for i,x in enumerate(o)]
                    vals.append(u(aa,oo))
                self.assertEqual(combined(a,o,m,k),min(vals))
        self.assertEqual(combined(A,O,1,4),335)
        self.assertEqual(combined(A,O,1,5),330)

    def test_lower_envelope(self):
        # Full four-value search for the unknown FDG negatives.
        vals=sorted(set(A+O))
        for key,y,g in [
            ('free',[610]*5,[0,600]+vals+[(a+b)//2 for a,b in zip(vals,vals[1:])]),
            ('tenths_in_observed_range',[590]*5,range(180,591,10)),
            ('tenths_response_median',[340]*2+[590]*3,range(180,591,10))]:
            r=A+O[-4:]+y
            fn=O[:-4]
            values=list({(int(2*u(A,[t])),int(2*u(r,[t]))) for t in g})
            z0=int(2*u(r,fn))
            cost=int(2*u(A,y))
            best=max(z0+sum(t[1] for t in w) for w in cwr(values,4)
                     if cost+sum(t[0] for t in w)<=116)
            self.assertEqual(F(best,2),F(D['interaction'][key]['max_F_for_nonpositive']))

    def test_cost_dp_small(self):
        for a in [[2,2,4],[1,2,3,4],[3,5,9]]:
            for n in [1,2,3]:
                dp=certificates(a,n)
                brute=[min(sum(x) for x in cwr([0]+a,n)
                           if sum(y>=v for v in a for y in x)>=t)
                       for t in range(n*len(a)+1)]
                self.assertEqual(dp,brute)

    def test_mean_certificate(self):
        # Alternative proof by sorted-score ratios. For 184 touches,
        # every positive-cost observation has to attain the best ratio.
        lin=[F(i+1,a-5) for i,a in enumerate(A)]
        self.assertEqual(max(lin),F(23,395))
        self.assertEqual([i+1 for i,v in enumerate(lin) if v==max(lin)],[23])
        self.assertEqual(F(184,1)/max(lin),3160)
        self.assertEqual(D['means']['rows'][5]['cost_for_184'],3160)
        self.assertEqual(D['means']['rows'][5]['extra_min'],73)
        self.assertEqual(D['means']['rows'][5]['delta_min'],'1/46')
        self.assertLess(D['means']['rows'][5]['missing_sum_upper_open'],3160)
        # Direct independent split into a four- and a five-score sum.
        # For a fixed cost, bit k means k touches are feasible.
        choices={(0,0)}|{(x-5,sum(y<=x for y in A)) for x in A}
        layers=[{0:1}]
        for n in range(5):
            nxt={}
            for c,w in choices:
                for total,mask in layers[-1].items():
                    nxt[c+total]=nxt.get(c+total,0)|(mask<<w)
            layers.append(nxt)
        best=max((a.bit_length()+b.bit_length()-2)
             for i,a in layers[4].items() for j,b in layers[5].items() if i+j<3015)
        self.assertEqual(best,170)

    def test_permutation_small(self):
        for v,k in [([0,1,2,2,3],2),([0,0,1,2,4,5,7],3)]:
            mid=F(k*(len(v)-k),2)
            vals=[u([x for i,x in enumerate(v) if i not in ix],[v[i] for i in ix])
                  for ix in combinations(range(len(v)),k)]
            self.assertEqual(exact(v[:-k],v[-k:]),F(sum(abs(z-mid)>=abs(vals[-1]-mid) for z in vals),len(vals)))

    def test_equal_moments(self):
        m=(4300,5000,5200)
        d=(2,-9,7)
        self.assertEqual(sum(d),0)
        self.assertEqual(sum(x*y for x,y in zip(m,d)),0)
        for key in ('wide','moments'):
            x,xm,xs,xr=record(key,True)
            y,ym,ys,yr=record(key,False)
            self.assertEqual(xs,ys)
            self.assertEqual(x['fdg_U'],y['fdg_U'])
            self.assertLess(F(y['total']),T)
            self.assertGreater(F(x['total']),T)
            if key=='moments':
                self.assertEqual(xm,ym)
                self.assertEqual(xr,yr)

    def test_same_features_reversal(self):
        from joint import common,assignment
        rows=common()
        def twice(p,n):
            return sum(1+(x>y)-(x<y) for x in p for y in n)
        feature_tables=[]
        rounded=[]
        for above in (True,False):
            labels=assignment(above)
            pairs=[(c,x,r,t,g) for c,(x,r,t,g) in zip(labels,rows)]
            feature_tables.append(sorted(p[1:] for p in pairs))
            rounded.append(sorted((c,(x+5)//10,r,t,g) for c,x,r,t,g in pairs))
            self.assertEqual(Counter((r,c) for c,x,r,t,g in pairs),
                             {(1,'A'):27,(1,'B'):4,(0,'C'):10,(1,'D'):5,(0,'E'):4})
            self.assertEqual([sum(t for c,x,r,t,g in pairs if c==k) for k in 'ABCDE'],[23,2,2,5,0])
            for group,expected in [('A',(2,13,12)),('BC',(4,6,4)),('ABD',(4,16,16)),('CE',(5,6,3))]:
                self.assertEqual(tuple(sum(g==i and c in group for c,x,r,t,g in pairs) for i in range(3)),expected)
            for fun,expected in [(lambda x,r,g:r,999),(lambda x,r,g:r*10+g,1019),
                              (lambda x,r,g:r*10000+x,1022 if above else 998)]:
                yes=[fun(x,r,g) for c,x,r,t,g in pairs if c=='A']
                no=[fun(x,r,g) for c,x,r,t,g in pairs if c!='A']
                self.assertEqual(twice(yes,no),expected)
        self.assertEqual(feature_tables[0],feature_tables[1])
        self.assertEqual(rounded[0],rounded[1])

    def test_source_crosscheck(self):
        if PDF:
            import subprocess
            alt=json.loads(subprocess.check_output([sys.executable,'-B',str(ROOT/'independent.py'),str(PDF)]))
            self.assertTrue(alt['margins_compatible'])
            self.assertEqual(alt['bounds']['mean_lower_X_rounded'],D['means']['rows'][0]['linear_extra_min'])
            self.assertEqual(alt['bounds']['mean_lower_X_rounded_all_41_half_step'],D['means']['rows'][5]['linear_extra_min'])
            self.assertTrue(any(row['extra_U']<58 for row in alt['witnesses']))
        self.assertGreater(normal(402.5,2892,cc=False),.001)
        self.assertLess(normal(403,2892,cc=False),.001)


if __name__=='__main__':
    if len(sys.argv)>1:PDF=Path(sys.argv.pop(1)).resolve()
    unittest.main(verbosity=2)
