# TWIN for bulk RNA-seq

TWIN uses the Search for Minimum Range algorithm to identify trend genes in bulk RNA-seq data. For each gene, it measures how often expression in treatment samples falls above or below a reference interval estimated from controls.

| Mode | Input | Main result |
|---|---|---|
| Single contrast | One treatment group and its control | UP and DOWN trend genes for one comparison |
| Dual contrast | Two comparisons from **the same species**, each with its own control group | Genes classified as UP in both comparisons or DOWN in both |

**Species support.** Each run uses one species. Dual mode does not perform cross-species comparisons or ortholog mapping. Confirm that both matrices use compatible gene identifiers before running the analysis. TWIN provides reference builders for eight species and accepts custom references for additional species.

This repository contains the command-line workflow and reference builders. Visit the [TWIN web server](https://bioinformaticsscience.cn/twin/) for the interactive interface and Case Module.

## Quick start

Use Linux with Python 3.11, NumPy, pandas, R 4.5 and data.table for core analysis. Install gzip and awk for GTF input. For optional analyses, create the full environment below. The YAML lists dependencies and is not a frozen package lock.

```bash
conda env create -f environment.yml
conda activate twin
bash tests/smoke.sh
```

With an existing R installation and data.table, install Python dependencies in a virtual environment using `python3 -m pip install -r requirements.txt`. Set `RSCRIPT` to the Rscript executable if it is outside PATH. Set `PYTHON` for the smoke test if needed.

### Single contrast

```bash
python3 twin.py single --species toy --input tpm \
  --matrix examples/A.tsv --groups examples/groups.tsv \
  --control reference --treatment treated --out runs/single
```

Expect three UP and three DOWN genes in `runs/single/A/smr/trend.txt`. The remaining 94 genes have status NOT.

### Dual contrast

```bash
python3 twin.py dual --species toy --input tpm \
  --matrix examples/A.tsv --groups examples/groups.tsv \
  --matrix-b examples/B.tsv --groups-b examples/groups.tsv --input-b tpm \
  --control reference --treatment treated --out runs/dual
```

Check `runs/dual/A/smr/shared.tsv` for gene000 UP and gene001 DOWN. Two genes with opposite trends and two genes called only in A are excluded. The files in examples are synthetic. Regenerate them with `python3 examples/generate.py`. The balanced shifts keep each column total at one million. These fixtures test classification, not statistical performance or pathway analysis.

## Prepare your files

- Supply a CSV or tab-delimited text matrix with one gene per row. The first column holds unique IDs. Other headers are unique sample IDs. Values must be finite and nonnegative.
- The sample sheet uses the first column for sample IDs and a column named group for labels. Use `--group-column` to select a different column. Sample IDs must match exactly. Remove excluded samples from both files. Each contrast needs at least six controls and three treatment samples. Small groups can yield unstable intervals.
- Use `--input tpm` for unlogged TPM or `--input counts` for integer raw counts. Counts require `--lengths` with a matching GTF, compressed GTF or gene length table. Add `--deg` for the optional Single counts comparison with DESeq2, edgeR and limma-voom.
- Use the same species and consistent identifiers for both contrasts. B inherits the group column, labels and lengths from A unless overridden by `--group-column-b`, `--control-b`, `--treatment-b` or `--lengths-b`. B requires its own input type.
- Use `--check` to validate input layout without writing results or running R. This checks file presence for counts lengths, not the correspondence of gene IDs with the reference. Use a new output directory per run.
- No species database is required for core SMR. Add `--db db` to run the downstream workflow with installed references. See [Reference preparation](docs/references.md) for the eight built-in species and custom species.

## Read the results

Each contrast retains its own original calls under A/smr or B/smr. Review run_summary.txt and params.txt alongside trend.txt. The frac_up and frac_down columns are proportions from zero to one. The corresponding FDR must pass in the same direction. See [Methods](docs/methods.md).

Dual summary.json reports tested genes and directional calls. The shared tested count is the common background. Sum shared UP and DOWN for the number of concordant genes. Use shared.tsv for separate A and B fractions and FDRs. The shared_input folder contains intermediate files for the renderer.

When requested, inspect downstream/report.html, run_info.txt and any errors.tsv in the downstream directory. Review R warnings and verify that requested DEG outputs exist. Some optional tasks can fail independently. Dual skips downstream analysis if no concordant genes remain. Output folders contain copies of expression data and sample IDs. Keep them private.

## Test a custom reference

Run this optional integration test with the full dependency environment. It requires a new directory and writes only synthetic inputs and test outputs there.

```bash
python3 tests/custom_reference.py runs/custom_reference
```

This test builds merged exon lengths and compares direct GTF input with a lengths table. It exercises a custom mapping, synthetic gene sets, synthetic interaction edges and the uncached annotation path. The KEGG label in this test only selects a supported plotting category. No KEGG records or patient data are included.

See [Validation and limits](docs/validation.md) for the scope of the release checks.
