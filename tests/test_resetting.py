"""Run with python -m unittest discover -s tests -v at the repository root."""
import unittest
import sys
from pathlib import Path
import json
import csv
import mpmath as mp
from flint import ctx

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from inverse import solve,objective
from verify_designs import check
from certify import CASES,certify

class ResetTests(unittest.TestCase):
    def setUp(self):
        mp.mp.dps=80

    def test_one_distance(self):
        a,p,u=solve([('1',1)],'0',['1.59','1','.255'])
        self.assertLess(abs(2*(1-mp.exp(-a))-a),mp.mpf('1e-60'))
        self.assertAlmostEqual(float(a),1.59362426004,places=10)

    def test_published_two_distance_critical_point(self):
        # Julian-Salgado et al., arXiv:2311.11897, Eqs. (14)-(16)
        a,b,p,q,u=solve([('1',2)],0,['1.18','4.28','.13','.87','.055'])
        self.assertTrue(mp.mpf('6.600817') < q/p < mp.mpf('6.600818'))
        self.assertTrue(mp.mpf('3.615809') < b/a < mp.mpf('3.615810'))
        self.assertTrue(mp.mpf("0.184429") < p*a**2 < mp.mpf("0.184430"))
        self.assertGreater(mp.diff(lambda s:objective(s,0,[a,b,p,q,u]),1,4),0)

    def test_scale_covariance(self):
        a,b,p,q,u=map(mp.mpf,['.21','8.2','.3','.7','1'])
        K=mp.mpf(11)
        for c in map(mp.mpf,['0','.04','2','21']):
            for s in map(mp.mpf,['.1','.75','1.2','8']):
                x=objective(s/K,c,[K*a,K*b,p,q,u])
                y=K**2*objective(s,c/K**2,[a,b,p,q,u])
                self.assertTrue(mp.almosteq(x,y,rel_eps=mp.mpf('1e-65')))

    def test_certified_jumps(self):
        ctx.prec=160
        for case in CASES:
            out=certify(case)
            self.assertTrue(all(v>0 for v in out['outside_leaves']+out['comparison_leaves']))

    def test_certified_designs(self):
        ctx.prec=320
        data=json.loads((ROOT/'data'/'designs.json').read_text())
        self.assertEqual(set(data),{'flat','flat_wait','triple','triple_wait'})
        for d in data.values():
            self.assertEqual(check(d)['radius'],'1e-48')
            self.assertTrue(sum(h for _,h in d['spec'])==len(d['a']))
            self.assertTrue(all(mp.mpf(v)>0 for v in d['leading']))

    def test_reject_wrong_parameters(self):
        ctx.prec=320
        d=json.loads((ROOT/'data'/'designs.json').read_text())['triple_wait']
        d['p'][0]='0.002'
        with self.assertRaises(ArithmeticError):
            check(d)

    def test_fifth_root(self):
        with (ROOT/'data'/'response.csv').open() as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),36)
        for e in rows:
            dc,ds,ds0=map(mp.mpf,e.values())
            self.assertLess(ds*dc,0)
            if abs(dc)<=mp.mpf('1e-19'):
                self.assertLess(abs(ds/ds0-1),mp.mpf('0.0002'))

if __name__=='__main__':
    unittest.main()
