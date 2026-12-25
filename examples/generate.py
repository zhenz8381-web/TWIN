"""Balanced mock expression. No study or patient data."""
from pathlib import Path

root = Path(__file__).resolve().parent
samples = [f'S{i:02d}' for i in range(1, 49)]
with (root/'groups.tsv').open('w') as f:
    print('sample','group',sep='\t',file=f)
    for i,s in enumerate(samples):
        print(s,'reference' if i<24 else 'treated',sep='\t',file=f)
for side in 'AB':
    with (root/f'{side}.tsv').open('w') as f:
        print('gene',*samples,sep='\t',file=f)
        for j in range(100):
            shift = ([1,-1,1,-1,1,-1] if side=='A' else [1,-1,-1,1,0,0])[j] if j<6 else 0
            print(f'gene{j:03d}',*[(10000 if i<24 else 10000+5000*shift) for i in range(48)],sep='\t',file=f)
with (root/'lengths.tsv').open('w') as f:
    print('gene_id','length',sep='\t',file=f)
    for j in range(100):
        print(f'gene{j:03d}',1000,sep='\t',file=f)
