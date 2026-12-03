"""Writes the Python scc example notebook (scc_cacoa.ipynb): the analyses of the R notebook notebooks/scc/scc_cacoa.Rmd on the
same input (scc_inputs.h5ad, written by notebooks/scc/prepare_scc_inputs.R). Usage: python make_scc.py <inputs.h5ad> <out dir> [n_cores] [n_perm]"""
import sys

from nb import Notebook

inputs, out = sys.argv[1], sys.argv[2]
n_cores = int(sys.argv[3]) if len(sys.argv) > 3 else 16; n_perm = int(sys.argv[4]) if len(sys.argv) > 4 else 999
nb = Notebook()

nb.md("""# Squamous cell carcinoma: tumor against normal skin of the same patients (Ji et al. 2020)

Ji et al. (2020, Cell) profiled cutaneous squamous cell carcinomas and normal skin of the same patients by scRNA-seq. The cohort of
the Cacoa preprint: 17 samples of 10 patients, 7 of them with both a tumor and a normal sample. The R version of this notebook
(`scc_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a **paired design**: the grouping term `(1 | patient)` restricts the permutations of the condition to within patients, so each tumor is compared
  with the normal skin of the same patient. Each main result is shown for
  the unpaired and the paired model side by side, and for the patient as a fitted factor or a random intercept where these apply;
- populations present in one condition only (the tumor-specific keratinocytes), left out of the composition test;
- the expression-shift map on two cell graphs;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.""")
nb.code(f"""import anndata
import pandas as pd
import matplotlib.pyplot as plt
from cacoa import tl, pl
N_CORES, N_PERM = {n_cores}, {n_perm}""")

nb.md("""## Initialization""")
nb.code(f"""adata = anndata.read_h5ad("{inputs}")
meta = adata.uns["sample_meta"]
meta["condition"] = pd.Categorical(meta["condition"], ['Normal', 'Tumor'])   # the reference first: as R, for the colors and the contrast
adata.obs["condition"] = pd.Categorical(adata.obs["sample"].map(meta["condition"]).astype(str), ['Normal', 'Tumor'])
meta""")
nb.code("""pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);""")

nb.md("""## The model

### The design""")
nb.code("""pl.design_balance(meta, "condition", covariates=["n.cells", "median.umi"]);""")
nb.md("""Every patient holds at most one sample per condition: the patient is a grouping factor, not a covariate.

### What the covariates explain""")
nb.code("""screen = tl.screen_covariates(adata, covariates=["condition", "patient", "n.cells", "median.umi"], sample_meta=meta, seed=1)
pl.covariate_screen(screen);""")
nb.code("""parts = tl.variance_partition(adata, ["condition", "patient"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.code("""sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")
nb.md("""Once the condition is accounted for, the patient explains about as much of the between-sample variation as the condition in most
cell types. On the sample maps the condition separates the arms along the first axis:""")
nb.code("""D_kc = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="KC_Diff")
pl.sample_map(D_kc, meta, color_by="patient", shape_by="condition", title="KC_Diff");""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="patient", shape_by="condition", title="all cell types");""")

nb.md("""### Setting the model

The pairing as a grouping term: `(1 | patient)` is not estimated as an effect; it restricts the permutations of the condition to within
patients.
Below, each main analysis is run with this model and with the unpaired model `~ condition`.""")
nb.code("""model = tl.set_model(adata, "~ condition + (1 | patient)", "condition", sample_meta=meta)
model""")

nb.md("""## Composition

### Cluster-based

The tumor-specific keratinocytes (`TSK`) occur in tumors only and are left out (`exclude_types`). Here we estimate the loadings
without the pairing, with permutation within patients, and with a random intercept per patient (`random_baseline=True`):""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM, exclude_types="TSK")
comp_unpaired = tl.composition(adata, "~ condition", "condition", sample_meta=meta, n_randomizations=N_PERM, exclude_types="TSK")
comp_random = tl.composition(adata, model, n_randomizations=N_PERM, exclude_types="TSK", random_baseline=True)""")
nb.code("""fig, axs = plt.subplots(1, 3, figsize=(18, 7))
pl.composition(comp_unpaired, title="unpaired: ~ condition", ax=axs[0], show=False)
pl.composition(comp, title="paired: ~ condition + (1 | patient)", ax=axs[1], show=False)
pl.composition(comp_random, title="random intercept per patient", ax=axs[2]);""")
nb.md("""The loadings hardly change; what changes is how far they stand out from the permutation null. Comparing samples within
patients removes the patient differences: 2 cell types pass without the pairing, 7 with permutation within patients. With the
random intercept the loadings are the same, but here the adjusted p-values stay just above 0.05 (R's random-intercept fit finds
9). The share of each cell type's log-ratio variance between patients, from the random-intercept fit:""")
nb.code("""comp_random.random["icc"].round(2)""")
nb.md("""The samples' own proportions:""")
nb.code("""pl.composition_samples(comp, n_top=8, ncols=4);""")
nb.code("""pl.contrast_tree(comp);""")
nb.code("""pl.predicted_composition(comp);""")

nb.md("""### Cluster-free

Here we compute the density map with the paired and the unpaired model:""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
dm_unpaired = tl.density_map(adata, "~ condition", "condition", sample_meta=meta, n_permutations=N_PERM, n_cores=N_CORES)""")
nb.code("""pl.density_map(adata, dm);""")
nb.code("""fig, axs = plt.subplots(1, 2, figsize=(12, 5.5))
pl.density_map(adata, dm_unpaired, panels=("z_adj",), ax=axs[0], titles=["unpaired: ~ condition"], show=False)
pl.density_map(adata, dm, panels=("z_adj",), group_key=None, ax=axs[1], titles=["paired: ~ condition + (1 | patient)"]);""")

nb.md("""## Expression shifts

### Cluster-based

Here we estimate the shifts with the paired model, the unpaired model and the patient as a fitted factor:""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
alt = {"unpaired: ~ condition": "~ condition", "patient as a factor": "~ condition + patient"}
alt_gs = {k: tl.expression_shifts(adata, f, "condition", sample_meta=meta, n_permutations=N_PERM) for k, f in alt.items()}
alt_sh = {k: tl.expression_shifts(adata, f, "condition", sample_meta=meta, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
          for k, f in alt.items()}""")
nb.code("""pl.expression_shifts(sh, gsd=gs);""")
nb.code("""fig, axs = plt.subplots(1, 3, figsize=(26, 6.5))
pl.expression_shifts(alt_sh["unpaired: ~ condition"], gsd=alt_gs["unpaired: ~ condition"], show_genes=False, title="unpaired: ~ condition", ax=axs[0], show=False)
pl.expression_shifts(sh, gsd=gs, show_genes=False, title="paired: ~ condition + (1 | patient)", ax=axs[1], show=False)
pl.expression_shifts(alt_sh["patient as a factor"], gsd=alt_gs["patient as a factor"], show_genes=False, title="patient as a factor", ax=axs[2]);""")
nb.md("""The grouping term only restricts the permutations, so the shifts are those of the unpaired model; what changes is the p-values.
Permuting within patients allows far fewer distinct permutations, so the smallest attainable p-value rises (adjusted 0.014-0.019
against 0.0018 unpaired) and the MDSC fall below the threshold: the paired analysis gains validity rather than power. The patient as a fitted factor
makes the normalized shifts larger but leaves 6 residual degrees of freedom, and nothing passes. The genes behind the largest
shifts:""")
nb.code("""pl.shift_genes(gs);""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.code("""pl.shift_detail(sh, "Fibroblast", meta);""")

nb.md("""### Cluster-free

Here we compute the expression-shift map with the paired model, keeping the per-gene evidence (`keep_genes=True`) for the gene
programs below, and with the unpaired model:""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
sm_unpaired = tl.shift_map(adata, "~ condition", "condition", sample_meta=meta, n_permutations=N_PERM, n_cores=N_CORES)""")
nb.code("""pl.shift_map(adata, sm);""")
nb.code("""fig, axs = plt.subplots(1, 2, figsize=(12, 5.5))
pl.shift_map(adata, sm_unpaired, panels=("z_adj",), ax=axs[0], titles=["unpaired: ~ condition"], show=False)
pl.shift_map(adata, sm, panels=("z_adj",), group_key=None, ax=axs[1], titles=["paired: ~ condition + (1 | patient)"]);""")
nb.md("""#### The map on another graph

Here we compute the same map on the Harmony graph of the same cells (`graph_key`, `basis`):""")
nb.code("""sm_h = tl.shift_map(adata, model, graph_key="connectivities_harmony", n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm_h, basis="X_umap_harmony");""")
nb.md("""Per cell type, the group test of each map: the density map and the shift map on the preprint's graph, then the shift map on
the Harmony graph.""")
nb.code("""pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
pl.map_summary_plot(adata, sm_h);""")
nb.md("""#### Gene programs

Gene programs group the genes whose changes follow the same pattern over the map. We take the 1,000 genes changed in the most
cells and cluster their effects (log fold changes) by their correlation over the cells, each cell weighted by the precision of
its estimate, into 10 programs (as in R). Clustering the effects rather than the z-scores keeps the statistical power, which is
high for every gene in well-sampled regions, out of the similarity. The programs are numbered from the most localized (program 1)
to the broadest; they are found and described on the same data, so they are descriptive.""")
nb.code("""programs, _ = tl.gene_programs(adata, model, shift_map=sm, max_genes=1000)
pl.program_scores(adata, programs);""")
nb.md("""Per program, its genes most correlated with the program's score:""")
nb.code("""programs.top_genes()""")
nb.md("""The programs separate the two compartments. P1, ribosomal-protein genes (`RPL23A`, `RPL18A`, `RPS2`), is higher in the tumor
keratinocytes and lower in the macrophages and the CD1C dendritic cells. P2, P3 and P6 rise in the myeloid cells (P3 and P6 also in
the T cells and the fibroblasts) and hold interferon-induced and antigen-processing genes (`ANKRD22`, `PSMB8`, `TAP1`). P4, P5, P7
and P8 are lower in the tumor keratinocytes, P9 and P10 higher, P9 with the genes of activated keratinocytes `KRT6B` and `GJB2`.
The programs and their order are those of R.""")
nb.md("""To test the programs, the split-sample test finds them on a random half of the samples and tests each on the other half:""")
nb.code("""split = tl.gene_program_split_test(adata, model, n_programs=8, n_permutations=N_PERM, n_cores=N_CORES)
split.summary""")
nb.md("""On the test half, all eight programs are called in 89-100 % of the tested cells (`called`), and the group-level p-value is 0.029
for each of them.""")

nb.md("""## Differential expression and its function

Here we run pseudobulk limma-voom with the pairing as a random intercept per patient (one within-patient correlation per cell type),
with the unpaired model and with the patient as a fixed factor:""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom")
de_unpaired = tl.de_per_cell_type(adata, "~ condition", "condition", sample_meta=meta, method="limma-voom")
de_fixed = tl.de_per_cell_type(adata, "~ condition + patient", "condition", sample_meta=meta, method="limma-voom")
de.results["KC_Diff"].head(10)""")
nb.md("""The number of DE genes (adjusted p < 0.05) per cell type under the three models:""")
nb.code("""pd.DataFrame({name: {ct: int((t["padj"] < 0.05).sum()) for ct, t in d.results.items()}
              for name, d in [("unpaired", de_unpaired), ("random intercept", de), ("patient as a fixed factor", de_fixed)]})""")
nb.code("""pl.de_counts(de);""")
nb.code("""pl.volcano(de, "Fibroblast");""")
nb.md("""Gene-set enrichment (GSEA of the GO biological processes on the signed DE z-scores):""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")
nb.md("""The top gene sets of the fibroblasts:""")
nb.code("""enr.results["Fibroblast"].head(15)[["term", "size", "NES", "padj"]]""")

nb.md("""## Robustness

### Single samples

The fit diagnostics show, for each sample and cell type, how far the sample lies from the fit (left) and how much leaving it out
moves the estimate (right), colored by the median UMI count. Patterns to look for: a row with many dark tiles (one sample driving
several results), a column (a cell type fit poorly), or a gradient along the color (a technical covariate missing from the model).""")
nb.code("""pl.fit_diagnostics(sh, meta, variable="median.umi");""")
nb.md("""The normal skin of patient P10 lies far from the other normal samples in the keratinocyte states and moves their shifts; the
melanocyte shift rests mostly on one tumor (P2's).""")
nb.code("""pl.fit_diagnostics(comp, meta, variable="median.umi");""")
nb.md("""The sample distances left after the condition is removed, colored by the technical summaries:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition"])
for col in ["median.umi", "n.cells"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition"])""")

nb.md("""### Other models

Here we refit the shifts and the composition with the technical summaries added to the paired model:""")
nb.code("""models = {"current": model.formula, "unpaired": "~ condition", "patient as a factor": "~ condition + patient",
          "plus n.cells": "~ condition + n.cells + (1 | patient)", "plus median.umi": "~ condition + median.umi + (1 | patient)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "patient as a factor"},
                                         n_permutations=N_PERM, current=comp, exclude_types="TSK")
pl.sensitivity(csens);""")

nb.md("""## Summary

- Tumor against normal skin is a strong contrast in almost every population, led by the keratinocyte states.
- The patient pairing is a large second source of variation: as a grouping term it sharpens the composition test (7 cell types
  against 2), for the expression shifts it leaves the estimates unchanged and raises the smallest attainable p-value, and as a
  fitted factor it spends most of the degrees of freedom.
- In the DE, the random intercept per patient finds more genes than the unpaired model.""")
nb.write(f"{out}/scc_cacoa.ipynb")
