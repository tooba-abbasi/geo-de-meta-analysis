# Cross-dataset comparison of GEO differential-expression tables

A single Python script that takes differential-expression "top tables" from several GEO
datasets, puts them into one format, and reports which genes are significant in more than
one dataset.

GEO2R and similar tools give one table per dataset, in slightly different layouts
(DESeq2 columns for RNA-seq, limma columns for arrays, different gene-symbol columns per
platform). Comparing a dozen of them by hand is slow and error-prone.

## What it does

1. Detects the layout of each table from its header and standardizes it to gene, log2 fold change and adjusted p-value.
2. Keeps one row per gene (the probe with the smallest adjusted p).
3. Counts significant genes per dataset under four cutoffs:

| Cutoff | Minimum absolute log2 fold change | Maximum adjusted p |
|---|---|---|
| lenient | 0.585 (1.5-fold) | 0.05 |
| standard | 1.0 (2-fold) | 0.05 |
| strict | 1.5 | 0.01 |
| very_strict | 2.0 | 0.001 |

4. Lists genes significant in at least N datasets, with how many datasets show them up or down and whether the direction agrees.
5. Optionally reports where a list of genes of interest stands in every dataset.

## Usage

```
pip install pandas numpy matplotlib
python geo_de_meta.py example_data results --targets example_targets.txt --plots
```

Input files are tab-separated and named `<DATASET>.top.table.tsv`. Tables without a fold
change, an adjusted p-value or a gene-symbol column are skipped and listed at the end.

## Output

| File | Content |
|---|---|
| `summary_per_dataset.tsv` | Significant, up and down counts per dataset and cutoff |
| `recurrent_genes_<cutoff>.tsv` | Genes significant in at least `--min-datasets` datasets |
| `target_genes.tsv` | Fold change, adjusted p and strictest cutoff passed for each gene of interest |
| `significant_by_cutoff.png` | Heat map of significant-gene counts (with `--plots`) |

## Example data

The three tables in `example_data/` are **synthetic**: random numbers with made-up gene
names (`GENE0001` ...), one in DESeq2 layout and two in limma layout. They exist only so
the script can be tried out.

## Caveats

- This is vote counting, not a statistical meta-analysis: it does not combine effect sizes or p-values, and datasets with more samples find more genes.
- Fold changes from different platforms and tissues are not directly comparable.
- The direction of change depends on how each contrast was defined; check that every table is case versus control.

## License

MIT
