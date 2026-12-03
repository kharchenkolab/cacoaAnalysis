"""Writes the Python pf example notebook (pf_cacoa.ipynb): the analyses of the R notebook notebooks/pf/pf_cacoa.Rmd on the same
input (pf_inputs.h5ad, written by notebooks/pf/prepare_pf_inputs.R). Usage: python make_pf.py <inputs.h5ad> <out dir> [n_cores] [n_perm]"""
import sys

from nb import Notebook

inputs, out = sys.argv[1], sys.argv[2]
n_cores = int(sys.argv[3]) if len(sys.argv) > 3 else 16; n_perm = int(sys.argv[4]) if len(sys.argv) > 4 else 999
nb = Notebook()

nb.md("""# Pulmonary fibrosis: IPF against control lungs (Habermann et al. 2020)

Habermann et al. (2020, Science Advances) profiled lungs of pulmonary fibrosis patients and of organ donors by scRNA-seq. As in the
Cacoa preprint, we keep the idiopathic pulmonary fibrosis (IPF) lungs and the controls: 22 samples (12 IPF, 10 control) and about
89,000 cells in 31 populations of the paper's annotation. The lungs were processed at two sites. The R version of this notebook
(`pf_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a covariate that **cannot** be adjusted for: age is almost aliased with the diagnosis;
- a covariate that is strong in the data but balanced between the arms: the processing site, with the results without and with adjustment for it side by side;
- the dependence of the **cluster-free maps on the cell graph**: the density map on the preprint's alignment graph and on a
  Harmony graph of the same cells;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.""")
nb.code(f"""import anndata
import pandas as pd
import matplotlib.pyplot as plt
from cacoa import tl, pl
N_CORES, N_PERM = {n_cores}, {n_perm}""")

nb.md("""## Initialization

`prepare_pf_inputs.R` builds the input from the preprint's Conos object: raw counts in `X`, the sample and cell type in `obs`, the
Conos UMAP and graph in `obsm["X_umap"]` and `obsp["connectivities"]`, a Harmony UMAP and graph of the same cells
(`X_umap_harmony`, `connectivities_harmony`), and the sample table in `uns["sample_meta"]`.""")
nb.code(f"""adata = anndata.read_h5ad("{inputs}")
meta = adata.uns["sample_meta"]
meta["Diagnosis"] = pd.Categorical(meta["Diagnosis"], ['Control', 'IPF'])   # the reference first: as R, for the colors and the contrast
adata.obs["Diagnosis"] = pd.Categorical(adata.obs["sample"].map(meta["Diagnosis"]).astype(str), ['Control', 'IPF'])
meta""")
nb.code("""pl.embeddings(adata, ["cell_type", "Diagnosis"], titles=["cell type", "diagnosis"]);""")
nb.md("""IPF cells dominate the ciliated and secretory epithelium, control cells the AT2 cells and part of the macrophages.""")

nb.md("""## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the arms:""")
nb.code("""pl.design_associations(meta, test="Diagnosis");""")
nb.code("""pl.design_balance(meta, "Diagnosis");""")
nb.md("""Age is the problem: the controls are 17-54 years old, the IPF patients 54-74. The processing site, the chemistry and the sex
are balanced between the arms.

### What the covariates explain

Here we test each covariate against the sample-to-sample expression distances of every cell type, alone and adjusted for the
others:""")
nb.code("""covariates = ["Diagnosis", "Processing_site", "Age", "Gender", "Tobacco", "seq.saturation", "n.cells", "median.umi", "percent.mt"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);""")
nb.code("""pl.covariate_summary(screen, mode="marginal");""")
nb.md("""The processing site is the strongest covariate, followed by the mitochondrial fraction, the diagnosis and age. The variance
partition splits the between-sample variation into the parts only the diagnosis, the site or age explain, and the shared part:""")
nb.code("""parts = tl.variance_partition(adata, ["Diagnosis", "Processing_site", "Age"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.md("""The sample maps (MDS of the sample distances) for one cell type, all cell types together, and the composition:""")
nb.code("""D_tat2 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="Transitional AT2")
pl.sample_map(D_tat2, meta, color_by="Processing_site", shape_by="Diagnosis", title="Transitional AT2");""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="Diagnosis", shape_by="Processing_site", title="all cell types");""")
nb.code("""Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="Diagnosis", shape_by="Processing_site", title="composition");""")
nb.md("""Colored by age, the samples order along the same axis as the diagnosis:""")
nb.code("""pl.sample_map(D, meta, color_by="Age", shape_by="Diagnosis", title="all cell types");""")
nb.md("""Metadata separation tests every usable column of the sample table on the distances combined over all cell types:""")
nb.code("""sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")

nb.md("""### Setting the model

The model tests the diagnosis. Below, each main result is shown next to the same analysis adjusted for the processing site.""")
nb.code("""model = tl.set_model(adata, "~ Diagnosis", "Diagnosis", sample_meta=meta)
model""")
nb.md("""Age cannot be added. The report of the age-adjusted model:""")
nb.code("""tl.set_model(adata, "~ Diagnosis + Age", "Diagnosis", sample_meta=meta)""")
nb.md("""11 of the 12 IPF lungs are older than every control: adjusted for age, the IPF effect would rest on a straight-line age trend extrapolated beyond the controls' ages.""")

nb.md("""## Composition

### Cluster-based

Here we estimate the change of each cell type's proportion without and with adjustment for the processing site:""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM)
comp_site = tl.composition(adata, "~ Diagnosis + Processing_site", "Diagnosis", sample_meta=meta, n_randomizations=N_PERM)""")
nb.code("""fig, axs = plt.subplots(1, 2, figsize=(15, 10))
pl.composition(comp, title="~ Diagnosis", ax=axs[0], show=False)
pl.composition(comp_site, title="~ Diagnosis + Processing_site", ax=axs[1]);""")
nb.md("""The basal, `SCGB3A2+` and aberrant basaloid `KRT5-/KRT17+` cells expand in IPF, the AT1 and transitional AT2 cells contract.
Adjusting for the site changes neither the loadings nor which cell types are significant.

The samples behind the loadings (open symbols: samples without cells of the type):""")
nb.code("""pl.composition_samples(comp, n_top=8, ncols=4, shape_by="Gender", sample_meta=meta);""")
nb.md("""The contrast tree and the predicted proportions are two other views of the same fit:""")
nb.code("""pl.contrast_tree(comp);""")
nb.code("""pl.predicted_composition(comp);""")

nb.md("""### Cluster-free

The density map in diffusion neighborhoods of the cell graph: the density change (log2 fold change), its z-score against the pooled
null and the adjusted z-score.""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);""")
nb.md("""#### The map depends on the graph

On the preprint's alignment graph the map detects little: the alignment links each lung's cells to populations that lung lacks, so
the neighborhood of an IPF-emergent population spreads into other cell types. Here we run the same test on the Harmony graph of the
same cells (`graph_key`, `basis`), without and with adjustment for the processing site:""")
nb.code("""dm_h = tl.density_map(adata, model, graph_key="connectivities_harmony", n_permutations=N_PERM, n_cores=N_CORES)
dm_h_site = tl.density_map(adata, "~ Diagnosis + Processing_site", "Diagnosis", sample_meta=meta, graph_key="connectivities_harmony",
                           n_permutations=N_PERM, n_cores=N_CORES)""")
nb.code("""fig, axs = plt.subplots(1, 3, figsize=(18, 5.5))
pl.density_map(adata, dm, panels=("z_adj",), ax=axs[0], titles=["Conos graph, ~ Diagnosis"], show=False)
pl.density_map(adata, dm_h, panels=("z_adj",), basis="X_umap_harmony", ax=axs[1], titles=["Harmony graph, ~ Diagnosis"], show=False)
pl.density_map(adata, dm_h_site, panels=("z_adj",), basis="X_umap_harmony", group_key=None, ax=axs[2],
               titles=["Harmony graph, ~ Diagnosis + Processing_site"]);""")
nb.md("""On the Harmony graph the map detects a significant region of the basal, `KRT5-/KRT17+` and `SCGB3A2+` cells, in agreement with the
composition; the site adjustment leaves these regions significant.""")

nb.md("""## Expression shifts

### Cluster-based

The size of each cell type's shift comes from the distance model, its significance from gsd; the margin counts the genes changed at
a gene-level FDR of 10 %. Here we fit the model without and with adjustment for the processing site:""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
gs_site = tl.expression_shifts(adata, "~ Diagnosis + Processing_site", "Diagnosis", sample_meta=meta, n_permutations=N_PERM)
sh_site = tl.expression_shifts(adata, "~ Diagnosis + Processing_site", "Diagnosis", sample_meta=meta, statistic="distance",
                               n_permutations=N_PERM, min_samp_per_level=2)""")
nb.code("""pl.expression_shifts(sh, gsd=gs);""")
nb.code("""fig, axs = plt.subplots(1, 2, figsize=(16, 8))
pl.expression_shifts(sh, gsd=gs, show_genes=False, title="~ Diagnosis", ax=axs[0], show=False)
pl.expression_shifts(sh_site, gsd=gs_site, show_genes=False, title="~ Diagnosis + Processing_site", ax=axs[1]);""")
nb.md("""Most epithelial populations and the endothelium shift, the lymphocytes do not; the site-adjusted fit gives the same order.
The genes behind the largest shifts (dots: changed at a gene-level FDR of 10 %, size |z|, color the log2 fold change):""")
nb.code("""pl.shift_genes(gs);""")
nb.md("""The dispersion change (`effect="var"`) and one cell type in detail:""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.code("""pl.shift_detail(sh, "Transitional AT2", meta);""")

nb.md("""### Cluster-free

Here we compute the expression-shift map without adjustment for the site, keeping the per-gene evidence (`keep_genes=True`) for the gene
programs below, and with the site-adjusted model:""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
sm_site = tl.shift_map(adata, "~ Diagnosis + Processing_site", "Diagnosis", sample_meta=meta, n_permutations=N_PERM, n_cores=N_CORES)""")
nb.code("""pl.shift_map(adata, sm);""")
nb.code("""fig, axs = plt.subplots(1, 2, figsize=(12, 5.5))
pl.shift_map(adata, sm, panels=("z_adj",), ax=axs[0], titles=["~ Diagnosis"], show=False)
pl.shift_map(adata, sm_site, panels=("z_adj",), group_key=None, ax=axs[1], titles=["~ Diagnosis + Processing_site"]);""")
nb.md("""The map agrees with the cluster-based result and extends it to the `KRT5-/KRT17+` cells and the disease-associated fibroblast
states, untestable per cell type; the site adjustment does not change it. Per cell type, the group test of each map:""")
nb.code("""pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);""")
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
nb.md("""Most programs span several cell types and split along the compartments of the lung. P2 is higher in the IPF macrophages, ciliated
and secretory cells and lower in the monocytes, the T cells and the AT2 cells (`FAM173A`, `TLN1`); P1 and P2 are tied in
localization and come in the opposite order in R. P3 and P4 are higher in the IPF epithelium, P3 lower in the immune and
endothelial cells, P4 lower in the macrophages. P8 rises in the epithelium and the macrophages and holds `MMP7`, a marker of IPF,
with `SAA1` and the metallothionein `MT1X`. P6 and P7 are lower in IPF, the first most in the T cells, the second in the monocytes
and macrophages; P9 is higher there (`C15orf48`, `G0S2`, `IFI6`).""")
nb.md("""To test the programs, the split-sample test finds them on a random half of the samples and tests each on the other half:""")
nb.code("""split = tl.gene_program_split_test(adata, model, n_programs=8, n_permutations=N_PERM, n_cores=N_CORES)
split.summary""")
nb.md("""All eight programs found on the discovery half have a group-level p-value of 0.005 or less on the test half (`group_p_min`); most
are also called cell by cell in a large part of the map (`called`, 7-94 % of the tested cells). R draws the same halves and finds
nearly the same programs.""")

nb.md("""## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted; its counts follow the statistical power.
Here we run pseudobulk limma-voom on the same model:""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["Transitional AT2"].head(10)""")
nb.code("""pl.de_counts(de);""")
nb.code("""pl.volcano(de, "Transitional AT2");""")
nb.md("""Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score; terms grouped by their words, one column per cell type (color: mean NES; size: share of the group's sets significant).""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")

nb.md("""## Robustness

### Single samples

The fit diagnostics show, for each sample and cell type, how far the sample lies from the fit (left) and how much leaving it out
moves the estimate (right). Patterns to look for: a row with many dark tiles (one sample driving several results), a column (a
cell type fit poorly), or rows of one color leaning the same way (a covariate missing from the model).""")
nb.code("""pl.fit_diagnostics(sh, meta, variable="Processing_site");""")
nb.md("""The TGen samples lie somewhat further from the fit than the Vanderbilt samples: the site adds spread within the arms, which the
balanced design absorbs. One TGen lung, THD0005, moves several shifts at once by about one standard error.""")
nb.code("""pl.fit_diagnostics(comp, meta, variable="Processing_site");""")
nb.md("""For the composition the residuals are scattered without a site pattern. The sample distances left after the diagnosis is
removed, colored by covariates not included in the model:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["Diagnosis"])
for col in ["Processing_site", "Tobacco", "Age"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="Diagnosis", title="residual after the model", adjusted=["Diagnosis"])""")

nb.md("""### Other models

Here we refit the shifts under alternative adjustment sets:""")
nb.code("""models = {"current": model.formula, "plus Processing_site": "~ Diagnosis + Processing_site", "plus Age": "~ Diagnosis + Age",
          "plus percent.mt": "~ Diagnosis + percent.mt", "plus site and Age": "~ Diagnosis + Processing_site + Age"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.md("""Adjusting for the site keeps the picture; adjusting for age leaves almost nothing significant. That is not evidence that the
IPF effect is an age effect: with this design, "IPF at equal age" is estimated from almost no information. The same check for the
composition:""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "plus site and Age"},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);""")

nb.md("""## Summary

- IPF lung differs from control lung in expression in most epithelial populations and the endothelium, not in the lymphocytes.
- The composition shows the expansion of basal, secretory and aberrant basaloid epithelium and the loss of AT1 cells.
- The processing site is the strongest covariate but balanced between the arms: the results with and without adjustment for it agree.
- The density map depends on the graph: on the preprint's alignment it misses the IPF-emergent populations, on a Harmony graph it
  finds them.
- Age is aliased with the diagnosis and cannot be adjusted for.""")
nb.write(f"{out}/pf_cacoa.ipynb")
