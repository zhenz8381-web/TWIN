# Reference preparation

## A species outside the built-in list

For core SMR, supply a species key such as rice. It labels the run and selects a database folder if provided. It does not verify taxonomic identity. Use the same ID convention across contrasts. Linear TPM needs no GTF. For counts, pass the matching GTF directly or prepare merged exon lengths once.

```bash
Rscript --vanilla R/smr_build_ref.R --gtf rice.gtf.gz --species rice --out ref
python3 twin.py single --species rice --input counts \
  --matrix counts.tsv --groups groups.tsv --control WT --treatment KO \
  --lengths ref/rice_lengths.tsv --out runs/rice
```

Use exon records with gene_id attributes, ideally with gene_name. A length table can instead use gene_id and length in bases. Confirm coverage after filtering. The engine stops below 50 percent matched lengths and reports omitted genes. Avoid mixing symbols and stable IDs in one matrix.

## Build references for a supported species

Install the matching organism package in the R library used by TWIN. For example, in a writable environment with BiocManager installed, run the following for human.

```bash
Rscript --vanilla -e 'BiocManager::install("org.Hs.eg.db", ask=FALSE, update=FALSE)'
Rscript --vanilla R/smr_build_db.R --species human --out db
```

| Key | Organism package | Reference used by the supplied site description |
|---|---|---|
| human | org.Hs.eg.db | GENCODE v50, GRCh38 |
| mouse | org.Mm.eg.db | GENCODE M39, GRCm39 |
| rat | org.Rn.eg.db | Ensembl 116, GRCr8 |
| zebrafish | org.Dr.eg.db | Ensembl 116, GRCz11 |
| fly | org.Dm.eg.db | Ensembl Genomes 63, BDGP6.54 |
| worm | org.Ce.eg.db | Ensembl Genomes 63, WBcel235 |
| yeast | org.Sc.sgd.db | Ensembl Genomes 63, R64-1-1 |
| arabidopsis | org.At.tair.db | Ensembl Genomes 63, TAIR10 |

The reference builder takes a local GTF from the release used for quantification. The database builder is separate. It accepts a comma-separated list of keys or all. Install every selected organism package first. It uses GO.db and downloads pathway and association resources unless cached under the raw directory. Review source access and redistribution terms before sharing downloaded data. Inspect version.txt and build warnings. Source failures can leave partial builds. The builder skips Reactome for Arabidopsis. The supplied version records report organism packages 3.22.0 and STRING 12.5. A fresh build from live sources can differ. Archive your GTF, raw inputs, package versions and checksums for reproducibility.

## Supply a custom database

For Dual identifier matching alone, use --mapping genes.tsv. Without a mapping, both matrices must use matching IDs apart from numeric Ensembl gene version suffixes. Only unambiguous symbol-to-stable-ID pairs are used to bridge contrasts. Duplicate keys after conversion stop the run.

For full downstream analysis, place these tab-separated files under db/rice and add --db db to the example above. The folder name must match the species key. Use real gzip compression for the two .gz files. A custom species requires user-supplied mappings, memberships and association data.

| File | Required columns | Join rule |
|---|---|---|
| genes.tsv | entrez, symbol, ensembl | Use unique gene mappings. The ensembl field can hold another stable gene ID. |
| terms.tsv.gz | db, id, name, gene | One term membership per row. Match gene to entrez. Use GO_BP, GO_CC, GO_MF, KEGG or Reactome as appropriate. |
| ppi.tsv.gz | gene1, gene2, score | Use symbols present in genes.tsv and STRING-compatible confidence scores from 1 to 1000. |

Check that the IDs overlap your tested genes before interpreting results. A GTF provides lengths only. The precomputed ora_annotation_v7.rds is optional. The software reads terms.tsv.gz when the cache is absent. Use trusted local reference directories.
