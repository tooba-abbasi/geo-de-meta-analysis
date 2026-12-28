#!/usr/bin/env python3
"""Compare differential-expression tables from several GEO datasets.

Takes a folder of GEO2R-style "top table" files (one per dataset, tab-separated),
puts them into one common format, counts significant genes under several
fold-change / adjusted-p cutoffs, and reports genes that are significant in
more than one dataset, with the direction of change in each.

usage:
  python geo_de_meta.py INPUT_DIR OUTPUT_DIR [--min-datasets 2] [--targets genes.txt] [--plots]

Input files are named <DATASET>.top.table.tsv (anything before the first dot is
used as the dataset name). Supported layouts are detected from the header:
DESeq2 output (log2FoldChange / padj / Symbol) and limma output with one of the
usual GEO gene-symbol columns.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# name: (minimum |log2 fold change|, maximum adjusted p)
CUTOFFS = {
    "lenient": (0.585, 0.05),      # 1.5-fold
    "standard": (1.0, 0.05),       # 2-fold
    "strict": (1.5, 0.01),
    "very_strict": (2.0, 0.001),
}
GENE_COLUMNS = ["Symbol", "Gene.symbol", "Gene.Symbol", "GENE_SYMBOL", "GENE_NAME",
                "UCSC_RefGene_Name", "Gene.Symbol1", "Gene.Symbol2", "Gene.Symbol3", "Gene"]
NOT_A_GENE = {"", "nan", "NaN", "None", "null", "NA", "---"}


def standardize(df, name):
    """Return a table with columns Gene, logFC, adj.P.Val, P.Value, Dataset (or None)."""
    d = df.rename(columns={"log2FoldChange": "logFC", "padj": "adj.P.Val", "pvalue": "P.Value"})
    if "logFC" not in d.columns or "adj.P.Val" not in d.columns:
        return None
    gene = pd.Series(np.nan, index=d.index, dtype=object)
    for col in GENE_COLUMNS:                      # first non-empty symbol column wins
        if col in d.columns:
            s = d[col].astype(str).str.split("///").str[0].str.split(";").str[0].str.strip()
            s = s.where(~s.isin(NOT_A_GENE))
            gene = gene.fillna(s)
    out = pd.DataFrame({"Gene": gene})
    for col in ("logFC", "adj.P.Val", "P.Value"):
        if col in d.columns:
            v = d[col]
            if v.dtype == object:                 # decimal commas
                v = v.astype(str).str.replace(",", ".", regex=False)
            out[col] = pd.to_numeric(v, errors="coerce")
    out["Dataset"] = name
    return out.dropna(subset=["logFC", "adj.P.Val"])


def best_row_per_gene(d):
    """Several probes can map to one gene: keep the row with the smallest adjusted p."""
    d = d.dropna(subset=["Gene"]).sort_values("adj.P.Val")
    return d.drop_duplicates("Gene")


def significant(d, cutoff):
    lfc, p = CUTOFFS[cutoff]
    return d[(d["adj.P.Val"] <= p) & (d["logFC"].abs() >= lfc)]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("input_dir")
    ap.add_argument("output_dir")
    ap.add_argument("--min-datasets", type=int, default=2)
    ap.add_argument("--targets", help="text file with one gene symbol per line")
    ap.add_argument("--plots", action="store_true", help="also write PNG summaries (needs matplotlib)")
    a = ap.parse_args()
    out = Path(a.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    data, skipped = {}, []
    for f in sorted(Path(a.input_dir).glob("*.tsv")):
        name = f.name.split(".")[0]
        d = standardize(pd.read_csv(f, sep="\t", low_memory=False), name)
        if d is None or d["Gene"].notna().sum() == 0:
            skipped.append(name)
            continue
        data[name] = best_row_per_gene(d)
    if not data:
        sys.exit("no usable tables found in " + a.input_dir)

    # 1. per-dataset counts under every cutoff
    rows = []
    for name, d in data.items():
        for c in CUTOFFS:
            s = significant(d, c)
            rows.append({"dataset": name, "cutoff": c, "genes_tested": len(d), "significant": len(s),
                         "up": int((s.logFC > 0).sum()), "down": int((s.logFC < 0).sum()),
                         "percent_significant": round(100 * len(s) / len(d), 3)})
    summary = pd.DataFrame(rows)
    summary.to_csv(out / "summary_per_dataset.tsv", sep="\t", index=False)

    # 2. genes significant in several datasets
    for c in CUTOFFS:
        hits = pd.concat([significant(d, c) for d in data.values()])
        if hits.empty:
            continue
        g = hits.groupby("Gene").agg(
            n_datasets=("Dataset", "nunique"),
            n_up=("logFC", lambda x: int((x > 0).sum())),
            n_down=("logFC", lambda x: int((x < 0).sum())),
            mean_logFC=("logFC", "mean"),
            datasets=("Dataset", lambda x: ";".join(sorted(x))),
        ).reset_index()
        g["same_direction"] = (g.n_up == 0) | (g.n_down == 0)
        g = g[g.n_datasets >= a.min_datasets].sort_values(["n_datasets", "Gene"], ascending=[False, True])
        g.to_csv(out / f"recurrent_genes_{c}.tsv", sep="\t", index=False)

    # 3. optional: where do the genes of interest stand in every dataset?
    if a.targets:
        targets = [t.strip() for t in Path(a.targets).read_text().split() if t.strip()]
        rows = []
        for name, d in data.items():
            t = d[d.Gene.isin(targets)]
            for r in t.itertuples():
                passed = [c for c, (lfc, p) in CUTOFFS.items() if r._3 <= p and abs(r.logFC) >= lfc]
                rows.append({"gene": r.Gene, "dataset": name, "logFC": r.logFC, "adj_p": r._3,
                             "strictest_cutoff_passed": passed[-1] if passed else "none"})
        pd.DataFrame(rows).to_csv(out / "target_genes.tsv", sep="\t", index=False)

    if a.plots:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        p = summary.pivot(index="dataset", columns="cutoff", values="significant")[list(CUTOFFS)]
        fig, ax = plt.subplots(figsize=(8, max(3, 0.3 * len(p))))
        im = ax.imshow(np.log10(p.values + 1), aspect="auto", cmap="viridis")
        ax.set_xticks(range(len(p.columns)), p.columns)
        ax.set_yticks(range(len(p.index)), p.index)
        fig.colorbar(im, label="log10(significant genes + 1)")
        fig.tight_layout()
        fig.savefig(out / "significant_by_cutoff.png", dpi=150)

    print(f"datasets used: {len(data)}; skipped (no fold change, adjusted p or gene symbol): {skipped or 'none'}")
    print(summary[summary.cutoff == "standard"].to_string(index=False))
    print("results written to", out)


if __name__ == "__main__":
    main()
