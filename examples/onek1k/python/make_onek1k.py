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
- how to find what structures the samples when the sample map shows groups that the tested variable does not explain (here:
  the processing pools, through sequencing depth);
- what is lost when age is cut into two groups, and what a pool costs when it is fitted as a factor.""")
nb.code(f"""import anndata
import matplotlib.pyplot as plt
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = {n_cores}, {n_perm}""")

nb.md("""## Initialization

`prepare_onek1k_inputs.R` builds the input from a Harmony-aligned Seurat object of the 200 donors: raw counts in `X`, the donor and
cell type in `obs`, the UMAP and kNN graph in `obsm["X_umap"]` and `obsp["connectivities"]`, and the donor table in
`uns["sample_meta"]` (age, sex, pool and its number, cell numbers, and the median UMI and gene counts per cell of each donor).""")
nb.code(f"""adata = anndata.read_h5ad("{inputs}")
meta = adata.uns["sample_meta"]
meta["age_decades"] = meta["age"] / 10
meta["sex"] = pd.Categorical(meta["sex"].astype(str), categories=["female", "male"], ordered=True)   # R's level order: the same colors
adata.obs["age"] = adata.obs["sample"].map(meta["age"]).astype(float).to_numpy()
meta.head()""")
nb.code("""pl.embeddings(adata, ["cell_type", "age"], titles=["cell type", "donor age"]);""")
nb.md("""Cells of young and old donors overlap in most populations; the naive CD8 T cells come mostly from younger donors.

## The model

### The design

Here we test the dependency on *age*, a continuous variable. Its association with the other columns of the donor table:""")
nb.code("""covs = ["age", "sex", "n.cells.all", "pool.number", "median.umi", "median.genes"]
pl.design_associations(meta, covariates=covs, test="age");""")
nb.code("""pl.design_balance(meta, "age", covariates=covs[1:]);""")
nb.md("""Age is balanced against sex and the cell numbers by the sampling of the donors. It is associated with the pool number: older
donors were processed in earlier pools. The pool number is in turn associated with the sequencing depth. The pool itself (70
levels for 200 donors) enters the model as a grouping term.

### What the covariates explain

The covariate screen tests each column against the between-donor distances of each cell type, alone and next to the others:""")
nb.code("""screen = tl.screen_covariates(adata, covariates=["age", "sex", "median.umi", "pool.number", "n.cells.all"], sample_meta=meta, seed=1)
pl.covariate_screen(screen);""")
nb.code("""pl.covariate_summary(screen, mode="marginal");""")
nb.code("""parts = tl.variance_partition(adata, ["age", "sex", "median.umi"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.md("""The sample maps place the donors by the distances between their profiles: of the naive CD8 T cells, of all cell types together,
and of the composition.""")
nb.code("""D8 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="CD8 Naive")
D = tl.sample_space(adata, "expression", sample_meta=meta)
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
fig, axs = plt.subplots(1, 3, figsize=(17, 4.6))
pl.sample_map(D8, meta, color_by="age", shape_by="sex", title="CD8 Naive", ax=axs[0], show=False)
pl.sample_map(D, meta, color_by="age", shape_by="sex", title="expression, all cell types", ax=axs[1], show=False)
pl.sample_map(Dc, meta, color_by="age", shape_by="sex", title="composition", ax=axs[2], show=False)
plt.tight_layout(); plt.show()""")
nb.md("""On the expression map (middle) the donors fall into two groups, which neither age nor sex explains. Colored by the sequencing
depth and by the pool:""")
nb.code("""fig, axs = plt.subplots(1, 3, figsize=(17, 4.6))
pl.sample_map(D, meta, color_by="median.umi", shape_by="sex", title="expression, all cell types", ax=axs[0], show=False)
pl.sample_map(D, meta, color_by="pool.number", shape_by="sex", title="expression, all cell types", ax=axs[1], show=False)
pl.sample_map(Dc, meta, color_by="median.umi", shape_by="sex", title="composition", ax=axs[2], show=False)
plt.tight_layout(); plt.show()""")
nb.md("""The two groups are the processing pools. Donors of the earlier pools (median pool 18) were sequenced deeper, about 3,900 UMIs
per cell, than those of the later pools (median pool 55, about 2,500); the first axis of the expression map follows the depth
(r = -0.76) and the pool number (0.69), not age (-0.11), and only 2 of the 70 pools have donors on both sides. The composition is
not affected. The same structure in one view, every column of the donor table against the distances combined over all cell types
(the pool, with 70 levels, is named explicitly):""")
nb.code("""sep = tl.screen_covariates(adata, covariates=["age", "sex", "pool", "pool.number", "median.umi", "median.genes", "n.cells.all"],
                           sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")
nb.md("""The pool and the depth separate the donors most. Because the earlier pools also hold older donors, a difference between pools
could be taken for an age effect; the grouping term `(1 | pool)` prevents this, because the permutation test then exchanges ages
only among donors of the same pool.

### Setting the model

Age is tested per decade, adjusted for sex, with the pool as a grouping term:""")
nb.code("""model = tl.set_model(adata, "~ age_decades + sex + (1 | pool)", "age_decades", sample_meta=meta)
model""")

nb.md("""## Composition

### Cluster-based

Here we estimate the change of each population's log proportion per decade, relative to the populations that do not change:""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);""")
nb.md("""Six populations change with age: naive CD8 T cells decline most (1.5-fold per decade), naive CD4 T cells decline, and CD16
monocytes, cytotoxic CD4 T cells, NK cells and effector-memory CD8 T cells expand.""")
nb.code("""pl.contrast_tree(comp);""")
nb.md("""The donors' own proportions against their age:""")
nb.code("""pl.composition_samples(comp, n_top=8, shape_by="sex", sample_meta=meta);""")
nb.md("""The naive CD8 fraction falls from about 10 % of the cells in the twenties to 1-2 % above 70, with a wide spread at every age.

### Cluster-free

The density map asks the same question without the annotation, in diffusion neighborhoods of the cell graph:""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);""")
nb.md("""The map finds a significant loss of density with age in most of the naive CD8 T cells; the other changes are spread over whole
populations.

## Expression shifts

### Cluster-based

Here we estimate, for each cell type, the expression shift per decade (relative to the spread between donors of the same age)
and test it with gsd:""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM)
pl.expression_shifts(sh, gsd=gs);""")
nb.md("""12 of the 22 populations shift with age, the T and NK populations most; the shifts per decade are small but consistent over
many genes. The genes with the strongest age dependence in the most shifted cell types:""")
nb.code("""pl.shift_genes(gs);""")
nb.md("""Do donors become more or less different from each other with age? The dispersion effect, then the naive CD4 T cells in
detail:""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.code("""pl.shift_detail(sh, "CD4 Naive", meta);""")

nb.md("""### Cluster-free

The expression-shift map tests the age effect on the expression of each cell's neighborhood:""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm);""")
nb.md("""Per cell type, both maps summarized by a group-level permutation test:""")
nb.code("""pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);""")
nb.md("""The density changes as a whole in the naive and central-memory T cells (loss) and in the NK, cytotoxic and effector-memory
populations (gain). With age shuffled among the donors (run outside this notebook), the shift map found no significant cells in
one permutation and a fifth to a third of the cells in two others, so a shift map significant over most cells should be
interpreted together with the cell-type test.

## Differential expression and its function

Here we test each gene by pseudobulk limma-voom on the same model; the pool enters as a random intercept. Fold changes are per
decade.""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["CD4 Naive"].head(10)""")
nb.code("""pl.de_counts(de);""")
nb.md("""The counts follow power: most genes in the naive CD4 and NK cells, none in some populations that shift significantly.""")
nb.code("""pl.volcano(de, "CD4 Naive");""")
nb.md("""Gene-set enrichment: GSEA of the GO biological processes on the genes ranked by their signed DE z-score (red: up with age).""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")

nb.md("""## Alternative models

### Age as a continuous variable or as a median split

A common alternative is to compare age groups. Here we refit the composition and the expression shifts with age split at the
median, keeping sex and the grouping term:""")
nb.code("""meta["age_group"] = pd.Categorical(["old" if a > meta["age"].median() else "young" for a in meta["age"]], categories=["young", "old"])
model_g = tl.set_model(adata, "~ age_group + sex + (1 | pool)", "age_group", sample_meta=meta)
comp_g = tl.composition(adata, model_g, n_randomizations=N_PERM)
gs_g = tl.expression_shifts(adata, model_g, n_permutations=N_PERM)""")
nb.code("""fig, axs = plt.subplots(1, 2, figsize=(15, 7.5))
pl.composition(comp, ax=axs[0], show=False); axs[0].set_title("~ age + sex + (1 | pool), per decade", loc="left", fontweight="bold")
pl.composition(comp_g, ax=axs[1], show=False); axs[1].set_title("~ age_group + sex + (1 | pool), median split", loc="left", fontweight="bold")
plt.tight_layout(); plt.show()""")
nb.code("""fig, axs = plt.subplots(1, 2, figsize=(15, 6.5))
pl.expression_shifts(gs, ax=axs[0], show=False); axs[0].set_title("~ age + sex + (1 | pool), per decade", loc="left", fontweight="bold")
pl.expression_shifts(gs_g, ax=axs[1], show=False); axs[1].set_title("~ age_group + sex + (1 | pool), median split", loc="left", fontweight="bold")
plt.tight_layout(); plt.show()""")
nb.md("""The split loses evidence: 6 against 3 populations in the composition, 12 against 9 in the expression shifts. It discards the
order of the donors within each half, so a donor of 30 and one of 65 count the same. The naive CD8 T cells are the exception in the
expression shifts (significant only with the groups), perhaps because their change is not linear in age.

### The pool as a random or as a fixed effect

For the DE, the pool can also be fitted as a fixed factor (69 parameters for 200 donors) instead of a random intercept:""")
nb.code("""de_fixed = tl.de_per_cell_type(adata, "~ age_decades + sex + pool", "age_decades", sample_meta=meta, method="limma-voom")
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5))
pl.de_counts(de, ax=axs[0], show=False); axs[0].set_title("~ age + sex + (1 | pool): pool as a random effect", loc="left", fontweight="bold")
pl.de_counts(de_fixed, ax=axs[1], show=False); axs[1].set_title("~ age + sex + pool: pool as a fixed effect", loc="left", fontweight="bold")
plt.tight_layout(); plt.show()""")
nb.md("""The DE genes of all cell types together:""")
nb.code("""{name: sum(int((t["padj"] < 0.05).sum()) for t in d.results.values()) for name, d in [("pool random", de), ("pool fixed", de_fixed)]}""")
nb.md("""Note the different scales: the fixed factor finds 35 genes in all cell types together against 503 with the random intercept. The within-pool correlations are small, so a parameter per
pool costs more degrees of freedom than it removes variation.

## Robustness

How much each donor moves each shift when it is left out, in jackknife standard errors (values beyond 1 would mean that a result
rests on a single donor):""")
nb.code("""pl.sample_influence(sh, meta);""")
nb.md("""The fit diagnostics show each donor's residual and influence per cell type. What to look for: a block of donors
systematically off the fit (for instance those of some pools) points to a variable missing from the model; single donors beyond
the thresholds are outliers that may drive the result.""")
nb.code("""pl.fit_diagnostics(sh, meta);""")
nb.code("""pl.fit_diagnostics(comp, meta);""")
nb.md("""The donor distances left once age and sex are removed, colored by variables not included in the model:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["age_decades", "sex"])
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
pl.sample_map(D_res, meta, color_by="median.umi", shape_by="sex", title="residual after the model", adjusted=["age_decades", "sex"], ax=axs[0], show=False)
pl.sample_map(D_res, meta, color_by="pool.number", shape_by="sex", title="residual after the model", adjusted=["age_decades", "sex"], ax=axs[1], show=False)
plt.tight_layout(); plt.show()""")
nb.md("""The pools, through sequencing depth, remain the main structure of the expression residuals: the grouping term guards the test
of age against them, but does not remove them from the distances.

Here we refit the shifts and the composition without sex, without the grouping term, and with the sequencing depth as a
covariate:""")
nb.code("""models = {"current": model.formula, "without sex": "~ age_decades + (1 | pool)", "without the pool": "~ age_decades + sex",
          "plus median.umi": "~ age_decades + sex + median.umi + (1 | pool)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);""")
nb.md("""The composition result does not depend on the model. The T and NK shifts hold as well; adding the sequencing depth changes
only shifts near the significance threshold.

## Summary

- Age, tested per decade with permutations within the processing pools, changes the composition of the blood: fewer naive CD8 and
  CD4 T cells, more cytotoxic and effector-memory T cells, NK cells and CD16 monocytes.
- Most T and NK populations shift in expression with age; the shifts are small per decade but consistent over many genes.
- The donors' expression profiles group by processing pool, through sequencing depth, not by age; the grouping term keeps this
  structure out of the test of age.
- Cutting age into two groups loses evidence; fitting the pool as a factor loses most of the DE genes.""")
nb.write(f"{out}/onek1k_cacoa.ipynb")
