"""TWIN local runner. No web server or job database required."""
import argparse
import csv
import json
import os
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parent / 'R'

def gene_keys(ids, reference):
    # Match exact stable identifiers first. Only bridge unambiguous symbol mappings.
    ids = ids.str.replace(r"^(ENS[A-Z]*G\d+)\.\d+$", r"\1", regex=True)
    return ids.map(lambda value: reference.get(value, value))


def intersect(frames, reference):
    counts = {}
    for side, table in frames.items():
        table.index = gene_keys(table.gene, reference)
        if table.index.has_duplicates:
            raise ValueError("Duplicate gene identifiers after mapping in " + side +
                                ". Supply one row per stable gene ID.")
        counts[side] = {d: int((table.trend == d).sum()) for d in ("UP", "DOWN")}
        counts[side]["tested"] = len(table)
    a, b = frames["A"], frames["B"]
    common = a.index.intersection(b.index).sort_values()
    if not len(common):
        raise ValueError("No common tested gene IDs. Check species and gene identifiers.")
    a, b = a.loc[common], b.loc[common]
    same = a.trend.eq(b.trend) & a.trend.isin(["UP", "DOWN"])
    both = pd.DataFrame({"gene_A":a.gene, "gene_B":b.gene, "direction":a.trend})
    both = both.loc[same].copy()
    both.insert(0,"shared_gene",both.gene_A.where(both.gene_A.eq(both.gene_B),both.index.to_series()))
    for side, table in (("A",a), ("B",b)):
        for metric in ("frac", "fdr"):
            values = table[metric+"_up"].where(table.trend.eq("UP"), table[metric+"_down"])
            both[metric+"_"+side] = values.loc[same]
        frames[side] = table.assign(trend=table.trend.where(same, "NOT"))
    counts["shared"] = {d: int((both.direction == d).sum()) for d in ("UP","DOWN")}
    counts["shared"]["tested"] = len(common)
    return counts, both


def read(path, matrix=False):
    sep = ',' if path.suffix.lower() == '.csv' else '\t'
    with path.open(encoding='utf-8-sig', newline='') as f:
        names = next(csv.reader(f, delimiter=sep), [])
    if len(names) < 2 or len(set(names)) != len(names) or not all(names[1:]):
        raise ValueError(f'{path}: missing or repeated headers')
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding='utf-8-sig')
    if df.empty or df.shape[1] != len(names) or not isinstance(df.index, pd.RangeIndex):
        raise ValueError(f'{path}: empty or malformed table')
    if matrix:
        df = df.set_index(df.columns[0])
    return df


def prepare(matrix, groups, kind, control, treatment, group_col):
    x, g = read(matrix, True), read(groups)
    if group_col not in g or group_col == g.columns[0] or control == treatment:
        raise ValueError('Choose a group column and two distinct labels')
    labels = g.set_index(g.columns[0])[group_col]
    for ids in (x.index, x.columns, labels.index):
        if ids.has_duplicates or any(not i or i != i.strip() or i == 'NA' or
                                     re.search(r'[\t\r\n"]', i) for i in ids):
            raise ValueError('Empty, repeated or invalid IDs')
    if set(labels.index) != set(x.columns):
        raise ValueError('Sample IDs in matrix and sample sheet must match exactly')
    if set(labels) != {control, treatment}:
        raise ValueError('Use only the selected two labels. Subset additional groups explicitly.')
    y = labels.loc[x.columns].map({control: 'N', treatment: 'T'})
    nc, nt = int((y == 'N').sum()), int((y == 'T').sum())
    if nc < 6 or nt < 3:
        raise ValueError('Need at least 6 controls and 3 treatment samples')
    x = x.apply(pd.to_numeric, errors='raise')
    a = x.to_numpy(dtype=float)
    if not np.isfinite(a).all() or (a < 0).any() or (kind == 'counts' and (a % 1 != 0).any()):
        raise ValueError('Use finite nonnegative expression and integer counts')
    print(f'{matrix.name}: {len(x)} genes, {control} = {nc} controls, {treatment} = {nt} treatment', flush=True)
    return x, y.rename_axis('sample').rename('group_list')


def run_r(script, **kwargs):
    cmd = [os.environ.get('RSCRIPT', 'Rscript'), '--vanilla', str(R / script)]
    for k, value in kwargs.items():
        if value is not None:
            cmd.extend(['--' + k, str(value)])
    subprocess.run(cmd, check=True)


def join(out, reference):
    frames = {k: read(out/k/'smr/trend.txt') for k in 'AB'}
    ref = {}
    if reference:
        p = read(reference)[['symbol', 'ensembl']].drop_duplicates()
        p = p[~p.symbol.duplicated(False) & ~p.ensembl.duplicated(False)]
        ref = {s:e for s,e in p.values if s and e and 'NA' not in (s,e)}
    counts, shared = intersect(frames, ref)
    (out/'summary.json').write_text(json.dumps(counts, indent=2))
    shared.to_csv(out/'A/smr/shared.tsv', sep='\t', index=False)
    joint = frames['A'].copy()
    for direction in ('up','down'):
        for metric in ('frac','fdr'):
            col = metric + '_' + direction
            m = pd.concat([pd.to_numeric(frames[k][col], errors='coerce') for k in 'AB'], axis=1)
            joint[col] = m.min(axis=1) if metric == 'frac' else m.max(axis=1)
    dest = out/'A/shared_input'
    dest.mkdir()
    joint.to_csv(dest/'trend.txt', sep='\t', index=False)
    (dest/'labels.txt').write_text('A\nB\n')
    print('Shared:', counts['shared'])
    return dest, len(shared)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode', choices=['single','dual'])
    ap.add_argument('--species', required=True)
    ap.add_argument('--out', type=Path)
    ap.add_argument('--db', type=Path, help='Root containing species subfolders. Enables downstream analysis.')
    ap.add_argument('--mapping', type=Path, help='Optional genes.tsv for Dual ID matching without --db')
    ap.add_argument('--coverage', type=float, default=.9)
    ap.add_argument('--threshold', type=float, default=.5)
    ap.add_argument('--fdr', type=float, choices=[.01,.05,.1], default=.05)
    ap.add_argument('--deg', action='store_true', help='Conventional DEG comparison for single counts')
    ap.add_argument('--check', action='store_true', help='Validate inputs only, without running R')
    for suffix in ['', '-b']:
        for key in ['matrix','groups','control','treatment','input','lengths','group-column']:
            ap.add_argument('--'+key+suffix, required=not suffix and key not in ('lengths','group-column'),
                            type=Path if key in ('matrix','groups','lengths') else str,
                            choices=['counts','tpm'] if key=='input' else None)
    a = ap.parse_args()
    dual = a.mode == 'dual'
    if not re.fullmatch('[A-Za-z0-9][A-Za-z0-9_-]*', a.species):
        ap.error('Use a short species key with letters, numbers, underscores or hyphens')
    if not .8 <= a.coverage <= .99 or not .05 <= a.threshold <= .95:
        ap.error('Coverage range 0.80–0.99, threshold range 0.05–0.95')
    if not a.check and (not a.out or a.out.exists()):
        ap.error('Provide a new --out directory')
    if dual and not (a.matrix_b and a.groups_b and a.input_b):
        ap.error('Dual requires --matrix-b, --groups-b and --input-b')
    if not dual and any(v is not None for k,v in vars(a).items() if k.endswith('_b')):
        ap.error('Second inputs require dual mode')
    if a.deg and (dual or a.input != 'counts'):
        ap.error('--deg requires single mode with counts')
    if a.mapping and (not dual or a.db):
        ap.error('--mapping is for dual mode without --db')
    mapping = a.mapping
    if a.db:
        folder = a.db.resolve()/a.species
        mapping = folder/'genes.tsv'
        for fn, fields in [('genes.tsv','entrez symbol ensembl'),('terms.tsv.gz','db id name gene'),('ppi.tsv.gz','gene1 gene2 score')]:
            cols = pd.read_csv(folder/fn, sep='\t', nrows=0).columns
            if not set(fields.split()).issubset(cols):
                raise ValueError('Wrong columns in '+fn)
    if mapping:
        read(mapping)[['symbol','ensembl']]
    parts = [(a.matrix,a.groups,a.input,a.control,a.treatment,a.group_column or 'group',a.lengths)]
    if dual:
        parts.append((a.matrix_b,a.groups_b,a.input_b,a.control_b or a.control,a.treatment_b or a.treatment,
                      a.group_column_b or a.group_column or 'group',a.lengths_b or a.lengths))
    ready = []
    for matrix, groups, kind, control, treatment, column, lengths in parts:
        if kind=='counts' and (not lengths or not lengths.is_file()):
            ap.error('Counts require --lengths or --lengths-b with a GTF or lengths table')
        ready.append((*prepare(matrix,groups,kind,control,treatment,column),kind,
                      lengths.resolve() if kind=='counts' else None))
    if a.check:
        print('Input checks passed. Annotation coverage and R dependencies are not tested.')
        return
    out = a.out.resolve()
    out.mkdir(parents=True)
    (out/'settings.json').write_text(json.dumps(vars(a), default=str, indent=2))
    for side,(x,y,kind,lengths) in zip('AB',ready):
        work = out/side/'work'
        work.mkdir(parents=True)
        x.to_csv(work/'expr.txt',sep='\t',index_label='gene')
        y.to_csv(work/'group.txt',sep='\t')
        run_r('smr_pipeline.R',counts=work/'expr.txt',group=work/'group.txt',input=kind,
              lengths=lengths,outdir=out/side/'smr',coverage=a.coverage,threshold=a.threshold,
              smr_fdr=a.fdr,deg='yes' if a.deg else 'no')
    if a.deg and not (out/"A/smr/DEG_consensus.txt").is_file():
        print("WARNING: DEG comparison incomplete. Check the R messages.")
    indir, hits = join(out,mapping) if dual else (out/'A/smr',None)
    if a.db and hits != 0:
        run_r('dual_second.R' if dual else 'smr_downstream.R',indir=indir,
              species=a.species,db=a.db.resolve(),outdir=out/'downstream',
              expr=out/'A/work/expr.txt',group=out/'A/work/group.txt',input=a.input)
        if (out/'downstream/errors.tsv').exists():
            print('Review downstream/errors.tsv for incomplete analyses.')
    if hits == 0:
        print('No concordant calls. Skipping shared downstream analysis.')
    print('Output:', out)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f'TWIN: {exc}')
