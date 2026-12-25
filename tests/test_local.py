import os
from pathlib import Path
import tempfile
import unittest
import subprocess
import shutil
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import twin

EX = ROOT/'examples'
def frame(calls):
    return pd.DataFrame(dict(gene=['x','y','z','w'],trend=calls,
        frac_up=[1]*4,frac_down=[1]*4,fdr_up=[.01]*4,fdr_down=[.01]*4))

class Local(unittest.TestCase):
    def test_intersection(self):
        with tempfile.TemporaryDirectory() as t:
            out = Path(t)
            for k, calls in [('A',['UP','DOWN','UP','NOT']),('B',['UP','DOWN','DOWN','UP'])]:
                d = out/k/'smr'
                d.mkdir(parents=True)
                frame(calls).to_csv(d/'trend.txt',sep='\t',index=False)
            dest,n = twin.join(out,None)
            self.assertEqual(n,2)
            self.assertEqual(twin.read(dest/'trend.txt').trend.tolist(),['NOT','UP','DOWN','NOT'])
            self.assertEqual(twin.read(out/'A/smr/shared.tsv').shared_gene.tolist(),['x','y'])

    def test_mapping(self):
        a = frame(['UP']*4)
        b = a.copy()
        b.loc[0,'gene']='ENSG123.3'
        _, hits = twin.intersect({'A':a,'B':b},{'x':'ENSG123'})
        self.assertIn('ENSG123',hits.shared_gene.tolist())

    def test_reject_duplicate(self):
        with self.assertRaises(ValueError):
            twin.intersect({'A':frame(['UP']*4)}, {'x':'y'})

    def test_samples(self):
        x,y = twin.prepare(EX/'A.tsv',EX/'groups.tsv','tpm','reference','treated','group')
        self.assertEqual(x.shape,(100,48))
        self.assertEqual(y.value_counts().to_dict(),{'N':24,'T':24})
        with self.assertRaises(ValueError):
            twin.prepare(EX/'A.tsv',EX/'groups.tsv','tpm','other','treated','group')

    @unittest.skipUnless(shutil.which(os.getenv('RSCRIPT','Rscript')), 'Rscript unavailable')
    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as t:
            for mode in ['single','dual']:
                out = Path(t)/mode
                cmd = [sys.executable,str(ROOT/'twin.py'),mode,'--species','toy',
                       '--matrix',EX/'A.tsv','--groups',EX/'groups.tsv','--control','reference',
                       '--treatment','treated','--input','tpm','--out',out]
                if mode=='dual':
                    cmd.extend(['--matrix-b',EX/'B.tsv','--groups-b',EX/'groups.tsv',
                                '--input-b','counts','--lengths-b',EX/'lengths.tsv'])
                subprocess.run(cmd,check=True)
                a = twin.read(out/'A/smr/trend.txt')
                self.assertEqual(a.trend.value_counts().to_dict(),{'UP':3,'DOWN':3,'NOT':94})
                if mode=='dual':
                    s = twin.read(out/'A/smr/shared.tsv')
                    self.assertEqual(dict(zip(s.shared_gene,s.direction)),{'gene000':'UP','gene001':'DOWN'})
