"""Independent synthetic GTF and downstream check. All files stay under a new directory."""
import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]

def generate(base):
    folder = base/'db'/'custom_test'
    folder.mkdir(parents=True)
    with (base/'exons.gtf').open('w') as gtf, (folder/'genes.tsv').open('w') as genes, \
         gzip.open(str(folder/'terms.tsv.gz'),'wt') as terms, \
         gzip.open(str(folder/'ppi.tsv.gz'),'wt') as edges:
        print('entrez\tsymbol\tensembl',file=genes)
        print('db\tid\tname\tgene',file=terms)
        print('gene1\tgene2\tscore',file=edges)
        for j in range(120):
            gid = 'locus%03d' % j
            symbol = 'Toy%03d' % j
            for start,end in [(1,600),(501,1000)]:
                print('chr1','toy','exon',2000*j+start,2000*j+end,'.','+','.',
                      'gene_id "%s"; gene_name "%s";' % (gid,symbol),sep='\t',file=gtf)
            print(j+1,symbol,gid,sep='\t',file=genes)
            # Use a supported database label for the renderer. All memberships are synthetic.
            print('KEGG','toy%02d'%(j//20),'Mock set %d'%(j//20),j+1,sep='\t',file=terms)
            for k in range(j//10*10,j):
                print('Toy%03d'%k,symbol,900,sep='\t',file=edges)
    names = ['s%02d'%i for i in range(48)]
    with (base/'groups.tsv').open('w') as f:
        print('sample\tgroup',file=f)
        for i,name in enumerate(names):
            print(name,'ref' if i<24 else 'tx',sep='\t',file=f)
    for side in range(2):
        with (base/('AB'[side]+'.tsv')).open('w') as f:
            print('gene',*names,sep='\t',file=f)
            for j in range(120):
                direction = 1 if j<20 else -1 if j<40 else 0
                vals = []
                for i in range(48):
                    delta = ((i*(1+j%4)+j+side)%7-3)*(1 if j%40<20 else -1)
                    vals.append(100+delta+(direction*50 if i>=24 else 0))
                print('locus%03d'%j,*vals,sep='\t',file=f)

def check(ok, message):
    if not ok:
        raise SystemExit('FAIL: '+message)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('directory',type=Path)
    ap.add_argument('--prepare-only',action='store_true')
    a=ap.parse_args()
    base=a.directory.resolve()
    base.mkdir(parents=True,exist_ok=False)
    generate(base)
    if a.prepare_only:
        return
    def run(*args):
        subprocess.run([str(x) for x in args],cwd=str(base),check=True)
    run(os.getenv('RSCRIPT','Rscript'),'--vanilla',ROOT/'R/smr_build_ref.R',
        '--gtf','exons.gtf','--out','ref','--species','custom_test')
    with (base/'ref/custom_test_lengths.tsv').open() as f:
        lengths=list(csv.DictReader(f,delimiter='\t'))
    check(len(lengths)==120 and all(int(x['length'])==1000 for x in lengths),'merged exon lengths')
    run(sys.executable,ROOT/'twin.py','dual','--species','custom_test',
        '--matrix','A.tsv','--matrix-b','B.tsv','--input','counts','--input-b','counts',
        '--groups','groups.tsv','--groups-b','groups.tsv','--control','ref','--treatment','tx',
        '--lengths','ref/custom_test_lengths.tsv','--lengths-b','exons.gtf','--db','db','--out','result')
    result=base/'result'
    stats=json.loads((result/'summary.json').read_text())['shared']
    check(stats=={'UP':20,'DOWN':20,'tested':120},str(stats))
    down=result/'downstream'
    info=dict(x.split('\t',1) for x in (down/'run_info.txt').read_text().splitlines())
    for key,expected in [('mapped','120'),('ppi_input','40'),('ppi_status','Complete'),
                         ('ORA_annotation_source','tsv_fallback'),('errors','0')]:
        check(info.get(key)==expected,key+' = '+str(info.get(key))+' in '+str(down))
    for name in ['heatmap_trend_genes.png','heatmap_pathways.png','ppi_edges.tsv','report.html',
                 'enrichment_up/ora_significant.tsv','enrichment_down/ora_significant.tsv']:
        check((down/name).is_file() and (down/name).stat().st_size>0,name)
    print('PASS: custom GTF, annotation mapping, shared calls, ORA, heatmaps and PPI')

if __name__=='__main__':
    main()
