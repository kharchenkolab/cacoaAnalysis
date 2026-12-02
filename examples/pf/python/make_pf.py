"""Writes the Python pf example notebook (pf_cacoa.ipynb): the analyses of the R notebook notebooks/pf/pf_cacoa.Rmd on the same
input (pf_inputs.h5ad, written by notebooks/pf/prepare_pf_inputs.R). Usage: python make_pf.py <inputs.h5ad> <out dir> [n_cores] [n_perm]"""
import sys

from nb import Notebook

inputs, out = sys.argv[1], sys.argv[2]
n_cores = int(sys.argv[3]) if len(sys.argv) > 3 else 16; n_perm = int(sys.argv[4]) if len(sys.argv) > 4 else 999
nb = Notebook()

nb.md("""# Pulmonary fibrosis: IPF against control lungs (Habermann et al. 2020)

Habermann et al. (2020, Science Advances) profiled lungs of pulmonary fibrosis patients and of organ donors by scRNA-seq. As in the
Cacoa preprint, the idiopathic pulmonary fibrosis (IPF) lungs and the controls are kept: 22 samples (12 IPF, 10 control) and about
89,000 cells in 31 populations of the paper's annotation. The lungs were processed at two sites. The R version of this notebook
(`pf_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a covariate that **cannot** be adjusted for: the age is almost aliased with the diagnosis, and the model report says what an
  adjustment would rest on;
- a covariate that is strong in the data but harmless: the processing site, balanced between the arms;
- the dependence of the **cluster-free maps on the cell graph**: on the alignment graph of the preprint the density map misses
  populations that some lungs lack, on a Harmony graph of the same cells it finds them;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.""")
nb.code(f"""import anndata
import pandas as pd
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
adata""")
nb.code("""meta""")
nb.code("""pl.embeddings(adata, ["cell_type", "Diagnosis"], titles=["cell type", "diagnosis"]);""")

nb.md("""## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the two arms:""")
nb.code("""pl.design_associations(meta, test="Diagnosis");""")
nb.code("""pl.design_balance(meta, "Diagnosis");""")
nb.md("""Age is the problem: the controls are 17-54 years old, the IPF patients 54-74. The processing site, the chemistry and the sex
are balanced between the arms.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample expression distances of every cell type, alone and
adjusted for the others:""")
nb.code("""covariates = ["Diagnosis", "Processing_site", "Age", "Gender", "Tobacco", "seq.saturation", "n.cells", "median.umi", "percent.mt"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);""")
nb.code("""pl.covariate_summary(screen, mode="marginal");""")
nb.md("""The variance partition: the part of the between-sample variation only the diagnosis, the site or the age explains, and the shared
part.""")
nb.code("""parts = tl.variance_partition(adata, ["Diagnosis", "Processing_site", "Age"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.md("""The sample maps: the samples in two dimensions (MDS of their distances), for all cell types together and for the composition.""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="Diagnosis", shape_by="Processing_site", title="all cell types");""")
nb.code("""Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="Diagnosis", shape_by="Processing_site", title="composition");""")
nb.md("""Colored by the age, the samples order along the same axis as the diagnosis: the aliasing again.""")
nb.code("""pl.sample_map(D, meta, color_by="Age", shape_by="Diagnosis", title="all cell types");""")
nb.md("""Metadata separation: every usable column of the sample table against the expression distances combined over all cell types
(the screen's "all cell types" row, each column alone).""")
nb.code("""sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")

nb.md("""### Setting the model

The model contains the diagnosis only; every analysis below takes it in place of a formula.""")
nb.code("""model = tl.set_model(adata, "~ Diagnosis", "Diagnosis", sample_meta=meta)
model""")
nb.md("""Could the age be adjusted for? The age-adjusted model's report:""")
nb.code("""tl.set_model(adata, "~ Diagnosis + Age", "Diagnosis", sample_meta=meta)""")
nb.md("""Adjusted for age, the IPF effect would be estimated from a straight-line age trend continued beyond the controls' ages (11 of
the 12 IPF lungs are older than every control). The notebook keeps the diagnosis-only model; the age-adjusted fit appears in the
robustness section as a check.""")

nb.md("""## Composition

### Cluster-based""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);""")
nb.md("""Five epithelial populations change (filled points, adjusted p < 0.05): the basal, `SCGB3A2+` and aberrant basaloid
`KRT5-/KRT17+` cells expand in IPF, the AT1 and transitional AT2 cells contract. The alveolar epithelium is lost and airway-type
epithelium takes its place, as in the paper. The contrast tree and the predicted proportions are two other views of the same fit:""")
nb.code("""pl.contrast_tree(comp);""")
nb.code("""pl.predicted_composition(comp);""")

nb.md("""### Cluster-free

The density map in diffusion neighborhoods of the cell graph: the density change (log2 fold change), its z-score against the pooled
null and the adjusted z-score.""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);""")
nb.md("""No region passes the threshold (no outlines), although the composition calls the basal, `SCGB3A2+`, `KRT5-/KRT17+`, AT1 and
transitional AT2 changes clearly. The map points the right way, but the per-cell effects are far smaller than the compositional
fold changes.""")
nb.md("""#### The map depends on the graph

On the preprint's alignment graph the map points the right way but calls little: the alignment links each lung's cells to
populations that lung lacks, so a neighborhood of an IPF-emergent population spreads into other cell types. The same test on the
Harmony graph of the same cells (`graph_key`, `basis`):""")
nb.code("""dm_h = tl.density_map(adata, model, graph_key="connectivities_harmony", n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm_h, basis="X_umap_harmony");""")
nb.md("""On the Harmony graph the map calls the region of the basal, `KRT5-/KRT17+` and `SCGB3A2+` cells, in agreement with the
composition, and two small myeloid regions (part of the dendritic cells and a group of macrophages) that the composition, working
on whole cell types, does not see. A cluster-free map is only as good as the graph: a graph that integrates samples aggressively
can hide a population that only some samples have.""")

nb.md("""## Expression shifts

### Cluster-based

The size of each cell type's shift from the distance model, its significance from gsd; the margin counts the genes changed at a
gene-level FDR of 10 %.""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);""")
nb.md("""The genes behind the shifts of the cell types that change most (dots: changed at a gene-level FDR of 10 %, size |z|, color the
log2 fold change):""")
nb.md("""18 of the 30 tested cell types shift significantly (R: 19; the fibroblasts are at the threshold, adjusted p 0.052 here). The
largest shifts are in the epithelium and the endothelium; the stromal and myeloid populations shift less, the lymphocytes not at
all.""")
nb.code("""pl.shift_genes(gs);""")
nb.md("""The dispersion change (`effect="var"`) and one cell type in detail:""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.code("""pl.shift_detail(sh, "Transitional AT2", meta);""")

nb.md("""### Cluster-free""")
nb.md("""`keep_genes=True` keeps the per-gene evidence of the map, for the gene programs below.""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
pl.shift_map(adata, sm);""")
nb.md("""Per cell type, both maps are summarized by a group-level permutation test of the type's mean statistic (the label gives the
share of the type's cells called):""")
nb.code("""pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);""")
nb.md("""The density map calls no cell type on this graph. The shift map calls 25 of the 31 cell types (R: 26), most of them in nearly
all of their cells; the T, NK and B cells, the mast cells, the plasmacytoid dendritic cells and the proliferating T cells are not
called.""")
nb.md("""#### Gene programs

Which genes change together, and where: the genes changed in the shift map, clustered into programs by the correlation of their
changes over the cells. Each program has a score per cell and member genes; programs found and described on the same data are
descriptive. The 1,000 genes changed in the most cells are clustered (`max_genes`): genes changed in only a few cells add noise
rather than structure. Python clusters the genes by the precision-weighted correlation of their changes and scores the programs by
the precision-weighted mean change, so its programs are not those of R's `estimateGenePrograms()`; the broad picture is the same.""")
nb.code("""programs, _ = tl.gene_programs(adata, model, shift_map=sm, max_genes=1000, n_programs=15)
pl.program_scores(adata, programs);""")
nb.md("""The first programs are broad: P1 and P2 are up in IPF in most populations, P3 and P4 down outside the epithelium. The genes
of each program, changed in the largest share of the cells first:""")
nb.code("""programs.genes.sort_values(["program", "cell_frac"], ascending=[True, False]).groupby("program").head(8)""")
nb.md("""As in R, 15 programs (`n_programs`; None chooses the number by the silhouette).

The split-sample test finds programs on a random half of the samples and tests each one on the other half:""")
nb.code("""split = tl.gene_program_split_test(adata, model, n_programs=8, n_cores=N_CORES, scale=sm.scale if sm.scale is not None else 0.05)
split.summary""")
nb.md("""All eight programs found on the discovery half replicate on the test half: a group-level p-value of 0.005 for each, and
calls in 10-50 % of the tested cells.""")

nb.md("""## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted; its counts follow the statistical power,
which is why the shift plot shows them only as a margin. Pseudobulk limma-voom on the same model:""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["Transitional AT2"].head(10)""")
nb.code("""pl.de_counts(de);""")
nb.code("""pl.volcano(de, "Transitional AT2");""")
nb.md("""Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type (red: up in IPF).""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")
nb.md("""Up in IPF (red) are adhesion, migration, morphogenesis and tissue-remodeling terms, strongest in the AT2, transitional AT2,
ciliated and myofibroblast columns. Down in IPF (blue) are cytoplasmic translation and mitochondrial respiration (ATP synthesis,
NADH dehydrogenase) terms in the epithelium and the fibroblasts. R's notebook shows the same with fgsea.""")

nb.md("""## Robustness

How much each sample moves each shift when it is left out:""")
nb.code("""pl.sample_influence(sh, meta);""")
nb.md("""The fit diagnostics: each sample's residual in each cell type and its influence on the estimate, for the shifts and the
composition.""")
nb.code("""pl.fit_diagnostics(sh, meta);""")
nb.code("""pl.fit_diagnostics(comp, meta);""")
nb.md("""The sample distances left after the diagnosis is removed, colored by covariates the model leaves out:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["Diagnosis"])
for col in ["Processing_site", "Tobacco", "Age"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="Diagnosis", title="residual after the model", adjusted=["Diagnosis"])""")
nb.md("""The processing site still structures the residual distances (adjusted R² 0.10): it is balanced between the arms, so it widens
the within-arm spread without biasing the comparison. Smoking and the age do not.""")
nb.md("""The shifts refitted under alternative adjustment sets:""")
nb.code("""models = {"current": model.formula, "plus Processing_site": "~ Diagnosis + Processing_site", "plus Age": "~ Diagnosis + Age",
          "plus percent.mt": "~ Diagnosis + percent.mt", "plus site and Age": "~ Diagnosis + Processing_site + Age"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.md("""Adjusting for the site keeps the picture; adjusting for the age leaves almost nothing significant. That is not evidence that the
IPF effect is an age effect: with this design, "IPF at equal age" is estimated from almost no information.""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "plus site and Age"},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);""")
nb.md("""The AT1, basal and `SCGB3A2+` loadings are stable: significant with the site and with the mitochondrial fraction in the model,
and not with the age, for the same reason as above.""")

nb.md("""## Summary

- IPF lung differs from control lung in expression in most epithelial populations and the endothelium, not in the lymphocytes
  (18 of 30 cell types shift).
- The composition shows the expansion of the basal, secretory and aberrant basaloid epithelium and the loss of AT1 and
  transitional AT2 cells.
- The density map depends on the graph: on the preprint's alignment it misses the IPF-emergent populations, on a Harmony graph it
  finds them.
- The processing site is strong in the data but balanced; the age is aliased with the diagnosis and cannot be adjusted for.
- The gene programs are broad and replicate on held-out samples; enrichment points to adhesion and migration up, translation and
  respiration down in IPF.""")
nb.code("""import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}""")
nb.write(f"{out}/pf_cacoa.ipynb")
