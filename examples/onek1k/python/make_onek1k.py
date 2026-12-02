"""Writes the Python onek1k example notebook (onek1k_cacoa.ipynb): the analyses of the R notebook notebooks/onek1k/onek1k_cacoa.Rmd
on the same input (onek1k_inputs.h5ad, written by notebooks/onek1k/prepare_onek1k_inputs.R).
Usage: python make_onek1k.py <inputs.h5ad> <out dir> [n_cores] [n_perm]"""
import sys

from nb import Notebook

inputs, out = sys.argv[1], sys.argv[2]
n_cores = int(sys.argv[3]) if len(sys.argv) > 3 else 16; n_perm = int(sys.argv[4]) if len(sys.argv) > 4 else 999
nb = Notebook()

nb.md("""# Aging of the blood immune system: age as a continuous variable (OneK1K, Yazar et al. 2022)

Yazar et al. (2022, Science) profiled the PBMCs of about 1,000 healthy donors aged 19-97 by scRNA-seq (OneK1K); the donors were
processed in pools of several donors per library. This notebook uses 200 of the donors, drawn evenly over age and sex, with at
most 800 cells per donor: about 159,000 cells in 22 populations, from 70 pools of one to seven donors. The R version of this
notebook (`onek1k_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a **continuous tested variable**: age, tested as a slope and reported per decade (the age divided by 10; R uses
  `numeric.step = 10`);
- a **grouping term** for the processing pool, `(1 | pool)`: age is compared only among donors processed together;
- what is lost when the age is cut into two groups, and what a pool costs when it is fitted as a factor;
- a large cohort with small effects.""")
nb.code(f"""import anndata
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = {n_cores}, {n_perm}""")

nb.md("""## Initialization

`prepare_onek1k_inputs.R` builds the input from a Harmony-aligned Seurat object of the 200 donors: raw counts in `X`, the donor and
cell type in `obs`, the UMAP and kNN graph in `obsm["X_umap"]` and `obsp["connectivities"]`, and the donor table in
`uns["sample_meta"]`. The tested variable is the age in decades.""")
nb.code(f"""adata = anndata.read_h5ad("{inputs}")
meta = adata.uns["sample_meta"]
meta["age_decades"] = meta["age"] / 10
meta["sex"] = pd.Categorical(meta["sex"].astype(str), categories=["female", "male"], ordered=True)   # R's level order: the same colors
adata.obs["age"] = adata.obs["sample"].map(meta["age"]).astype(float).to_numpy()
adata""")
nb.code("""meta.head()""")
nb.code("""pl.embeddings(adata, ["cell_type", "age"], titles=["cell type", "age"]);""")

nb.md("""## The model

### The design""")
nb.code("""pl.design_associations(meta, covariates=["age", "sex", "n.cells", "n.cells.all"], test="age");""")
nb.code("""pl.design_balance(meta, "age", covariates=["sex", "n.cells", "n.cells.all"]);""")
nb.md("""Age and sex are not associated (the donors were drawn evenly over both), nor are the cell numbers. The pool has 70 levels for
200 donors; it enters the model as a grouping term.

### What the covariates explain""")
nb.code("""screen = tl.screen_covariates(adata, covariates=["age", "sex", "n.cells", "n.cells.all"], sample_meta=meta, seed=1)
pl.covariate_screen(screen);""")
nb.code("""pl.covariate_summary(screen, mode="marginal");""")
nb.code("""parts = tl.variance_partition(adata, ["age", "sex"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.md("""The sample maps: the donors in two dimensions, for the naive CD8 T cells, all cell types together and the composition.""")
nb.code("""D8 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="CD8 Naive")
pl.sample_map(D8, meta, color_by="age", shape_by="sex", title="CD8 Naive");""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(D, meta, color_by="age", shape_by="sex", title="all cell types")
pl.sample_map(Dc, meta, color_by="age", shape_by="sex", title="composition");""")
nb.md("""Metadata separation: each column of the donor table against the expression distances combined over all cell types. The pool,
with 70 levels, is named explicitly (a screen leaves such columns out by default).""")
nb.code("""sep = tl.screen_covariates(adata, covariates=["age", "sex", "pool", "pool.number", "n.cells", "n.cells.all"], sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")

nb.md("""### Setting the model

Age (in decades) is the tested variable, adjusted for sex, with the pool as a grouping term: the ages are exchanged only among
donors of the same pool.""")
nb.code("""model = tl.set_model(adata, "~ age_decades + sex + (1 | pool)", "age_decades", sample_meta=meta)
model""")

nb.md("""## Composition

### Cluster-based

The change of each population's log proportion per decade:""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);""")
nb.md("""Six populations change: the naive CD8 T cells decline most (1.5-fold per decade), the naive CD4 T cells decline, and the CD16
monocytes, cytotoxic CD4 T cells, NK cells and effector-memory CD8 T cells increase.""")
nb.code("""pl.contrast_tree(comp);""")
nb.md("""The donors' own proportions against their age:""")
nb.code("""pl.composition_samples(comp, n_top=8);""")

nb.md("""### Cluster-free""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);""")
nb.md("""The map calls one region, most of the naive CD8 T cells, which lose density with age; the other composition changes are spread
over whole populations.""")

nb.md("""## Expression shifts

### Cluster-based""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM)
pl.expression_shifts(sh, gsd=gs);""")
nb.md("""12 of the 22 populations shift in expression with age, most T and NK populations among them; the shifts are small per decade
but consistent over many genes (462 changed in the naive CD4 T cells at a gene-level FDR of 10 %). The genes behind the shifts:""")
nb.code("""pl.shift_genes(gs);""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.code("""pl.shift_detail(sh, "CD4 Naive", meta);""")

nb.md("""### Cluster-free""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm);""")
nb.md("""Per cell type, the group test of each map:""")
nb.code("""pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);""")
nb.md("""The calls of the expression-shift map are protected at the level of the data set: about one data set in ten without any
effect produces calls, which then cover whole regions. With age shuffled among the donors (three shuffles, run outside this
notebook with the R package) the map called nothing in one shuffle and a fifth to a third of the cells in the other two; its calls
are read together with the cell-type test.""")

nb.md("""## Differential expression and its function

Pseudobulk limma-voom on the same model; the grouping term enters as a random intercept per pool. Fold changes are per decade.""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["CD4 Naive"].head(10)""")
nb.code("""pl.de_counts(de);""")
nb.md("""The counts follow the power: most genes in the naive CD4 T cells (245) and NK cells (103), none in four populations that shift
significantly (CD16 monocytes, regulatory T cells, memory B cells, cytotoxic CD4 T cells).""")
nb.code("""pl.volcano(de, "CD4 Naive");""")
nb.md("""Gene-set enrichment: GSEA of the GO biological processes on the genes ranked by their signed DE z-score (red: up with age).""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")
nb.code("""enr.results["CD4 Naive"].head(15)[["term", "size", "NES", "padj"]]""")

nb.md("""## Alternative models

### Age as a number or as two groups

The same donors and model with the age replaced by a split at the median:""")
nb.code("""meta["age_group"] = pd.Categorical(["old" if a > meta["age"].median() else "young" for a in meta["age"]], categories=["young", "old"])
model_g = tl.set_model(adata, "~ age_group + sex + (1 | pool)", "age_group", sample_meta=meta)
comp_g = tl.composition(adata, model_g, n_randomizations=N_PERM)
gs_g = tl.expression_shifts(adata, model_g, n_permutations=N_PERM)
def n_sig(t, col="padj"): return int((t[col] < 0.05).sum())
pd.DataFrame({"continuous": [n_sig(comp.table()), n_sig(gs.results)], "two groups": [n_sig(comp_g.table()), n_sig(gs_g.results)]},
             index=["composition", "expression shifts"])""")

nb.md("""Splitting the donors at the median age loses evidence: 6 against 3 cell types in the composition, 12 against 8 in the
expression shifts. The split discards the order of the donors within each half.

### The pool as a random intercept or as a fixed factor""")
nb.code("""de_fixed = tl.de_per_cell_type(adata, "~ age_decades + sex + pool", "age_decades", sample_meta=meta, method="limma-voom")
pd.DataFrame({"random intercept": {ct: int((t["padj"] < 0.05).sum()) for ct, t in de.results.items()},
              "pool as a fixed factor": {ct: int((t["padj"] < 0.05).sum()) for ct, t in de_fixed.results.items()}})""")

nb.md("""The fixed factor (69 parameters for 200 donors) finds 35 genes in all cell types together against 503 with the random intercept:
a parameter per pool costs more degrees of freedom than it removes variation.

## Robustness""")
nb.code("""pl.sample_influence(sh, meta);""")
nb.code("""pl.fit_diagnostics(sh, meta);""")
nb.code("""pl.fit_diagnostics(comp, meta);""")
nb.md("""The donor distances left once age and sex are removed, colored by two technical variables the model leaves out:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["age_decades", "sex"])
for col in ["n.cells.all", "pool.number"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="sex", title="residual after the model", adjusted=["age_decades", "sex"])""")
nb.md("""The pool number structures the expression residuals (adjusted R² 0.04) and is associated with age; the grouping term keeps the
relabeling within pools, so pool differences do not enter the tests.""")
nb.md("""The shifts and the composition refitted without sex, without the grouping term and with the number of cells per donor:""")
nb.code("""models = {"current": model.formula, "without sex": "~ age_decades + (1 | pool)", "without the pool": "~ age_decades + sex",
          "plus n.cells.all": "~ age_decades + sex + n.cells.all + (1 | pool)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "plus n.cells.all"},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);""")

nb.md("""## Summary

- Age is tested as a continuous variable, per decade, adjusted for sex and relabeled within the processing pools.
- The composition shows fewer naive CD8 and CD4 T cells and more cytotoxic and effector-memory T cells, NK cells and CD16
  monocytes with age.
- Most T and NK populations shift in expression; the shifts are small per decade but consistent over many genes.
- Cutting the age into two groups loses evidence; fitting the pool as a factor loses most of the DE genes.""")
nb.code("""import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}""")
nb.write(f"{out}/onek1k_cacoa.ipynb")
