# Validation and limits

This distribution retains the Python runner and five R scripts of v1.0.0-rc1 without changes. The following results come from the server logs for that code. These are regression checks, not measures of biological accuracy.

| Run | Genes tested | UP | DOWN |
|---|---:|---:|---:|
| Human A | 1,612 | 23 | 696 |
| Human B and Single | 1,454 | 16 | 297 |
| Human shared | 1,449 | 12 | 275 |
| Synthetic custom Single using counts and lengths | 100 | 3 | 3 |
| Synthetic custom Dual shared using linear TPM | 100 | 1 | 1 |

The human runs used 32 controls and 57 treatment samples per contrast. The Single run reported 86 consensus DEGs and 22 concordant overlaps. Single and Dual both reported zero downstream errors using existing human annotations and a cached ORA index. Five smoke tests passed on the server with R 4.5.3, Python 3.6.8, pandas 1.1.5 and NumPy 1.19.5. These record the historical test environment. The proposed environment.yml has not been validated in a clean installation.

## Custom reference integration test

The server passed `tests/custom_reference.py` with 120 synthetic genes and two contrasts, each with 24 controls and 24 treatment samples. The test verified merged exon lengths of 1,000 bases per gene. One contrast used the resulting length table and the other read the GTF directly.

All 120 genes mapped. The two contrasts shared 20 UP and 20 DOWN genes. ORA used the compressed membership table without a prebuilt cache. Both heatmaps and the interaction network were produced. The downstream workflow reported zero errors.

## Scope

The repository includes synthetic examples. Human input files are excluded. The custom reference test verifies data handling with synthetic identifiers and annotations. Performance on other biological species requires separate validation. The eight-species download and build process has not been independently rerun for this distribution.
