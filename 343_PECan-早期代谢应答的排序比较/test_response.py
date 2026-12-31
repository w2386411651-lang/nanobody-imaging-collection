"""Checks of the computation and its separate figure-based implementation."""
import contextlib
from collections import Counter
from fractions import Fraction as F
import io
from itertools import product
import json
from pathlib import Path
import sys
import unittest

import panels as p
import contrast as c
import run
import view

ROOT=Path(__file__).resolve().parent
FOLDER=ROOT/'inputs'


class ExactTests(unittest.TestCase):
    def test_small_enumeration(self):
        for m in [((0,2),(-2,1)), ((1,0),(-2,1),(2,-1)), ((-1,),(-1,),(2,))]:
            k,n=len(m),len(m[0])
            counts=Counter(sum(m[i][j] for i in rows for j in cols)
                for rows in product(range(k),repeat=k) for cols in product(range(n),repeat=n))
            self.assertEqual(counts,c.distribution(m))

    def test_rank_ties(self):
        self.assertEqual([p.score(i,3) for i in [2,3,4]],[0,1,2])
        self.assertEqual(run.concordance([2,2,3],[1,2,0],0,0),['5/2','5/2'])
        self.assertEqual(run.concordance([1,2],[1,0],1,0),['0','1'])

    def test_all_top_k(self):
        obs=json.loads((ROOT/'results.json').read_text(encoding='utf-8'))
        for r in [obs['tps'],*obs['imaging'].values()]:
            lo,hi=zip(*r['operating']['top_k_responders'])
            self.assertEqual(len(lo),12)
            for k,(a,b) in enumerate(zip(lo,hi),1):
                self.assertTrue(max(0,k-3)<=a<=b<=min(k,10))
            for v in [lo,hi]:
                self.assertTrue(all(t-s in (0,1) for s,t in zip((0,)+v,v+(10,))))

    def test_local_view(self):
        self.assertEqual(view.build(),(ROOT/'index.html').read_text(encoding='utf-8'))
        self.assertIn("default-src 'none'", view.build())


class Inputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.obs=run.study(FOLDER)
        raw=p.source(FOLDER)
        cls.groups=p.imaging(p.vectors(raw))[0]
        cls.tps=p.pathology(raw)[0]
        old=sys.argv
        try:
            sys.argv=['audit_arms.py',str(FOLDER)]
            with contextlib.redirect_stdout(io.StringIO()):
                import audit_arms as alt
                cls.a,cls.b=alt.verify_margins()
                cls.alt=alt
        finally:
            sys.argv=old

    def test_entire_result(self):
        self.assertEqual(self.obs,json.loads((ROOT/'results.json').read_text(encoding='utf-8')))

    def test_extremes(self):
        self.assertEqual(self.obs['chart_checks']['boxes']['4']['outer_credit_delta'][0],1)
        self.assertEqual(self.obs['chart_checks']['boxes']['6']['outer_credit_delta'][0],0)
        self.assertEqual(self.obs['weaker_constraints']['means_0.04'],{'51/2,13,33/2':2})
        self.assertEqual(self.obs['weaker_constraints']['pooled_only']['26,11,20'],1)
        self.assertEqual(self.obs['composite']['possible_difference'],['-3/50','9/25'])

    def test_arm_weights(self):
        for sign,g in self.obs['imaging'].items():
            d=g['delta']
            for i in range(101):
                w=F(i,100)
                z=w*F(d['mono']['auc'])+(1-w)*F(d['combo']['auc'])
                self.assertTrue((4*w-1)/12<=z<=w/4)
                if w==F(1,4):
                    self.assertEqual(z,F(d['within']['auc']))

    def test_all_pairings_and_distributions(self):
        for sign,grp in self.groups.items():
            x=tuple(tuple(tuple(sign+1 if j==1 else j for j in row)
                for row in block) for block in self.a)
            primary=c.paired_matrices(p.payload(grp),p.payload(self.tps))
            cases=self.alt.couplings(x,self.b)
            self.assertEqual(set(cases),{tuple(sorted(m)) for m in primary})
            self.assertEqual(len(cases),{-1:12,0:19,1:8}[sign])
            self.assertEqual(sum(cases.values()),34560)
            for matrix in cases:
                h=c.distribution(matrix)
                self.assertEqual((sum(v for k,v in h.items() if k<=0),h[0]),self.alt.empirical(matrix))
                self.assertEqual(sum(h.values()),270000000000)
        self.assertEqual(self.alt.digits.cache_info().currsize,166)

    def test_alternative_rank_blocks(self):
        for sign in self.groups:
            x=tuple(tuple(tuple(sign+1 if j==1 else j for j in row)
                for row in block) for block in self.a)
            a=self.alt.rank_blocks(x)
            b=self.alt.rank_blocks(self.b)
            o=self.obs['imaging'][str(sign)]
            for key,alias in [('overall','pooled'),('within','within'),('between','cross'),
                              ('mono','mono'),('combination','combo')]:
                self.assertEqual(a[key]-b[key],F(o['delta'][alias]['auc']))
            self.assertEqual([str(a[key]-b[key]) for key in
                ('omit_mono_NR','omit_combo_low_NR','omit_combo_high_NR')],o['delete_controls']['fixed_arm_delta'])


if __name__=='__main__':
    if len(sys.argv)>1:
        FOLDER=Path(sys.argv.pop(1)).resolve()
    unittest.main(verbosity=2)
