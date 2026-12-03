"""Writes the Python ms example notebook (ms_cacoa.ipynb): the analyses of the R notebook notebooks/ms/ms_cacoa.Rmd on the same
input (ms_inputs.h5ad, written by notebooks/ms/prepare_ms_inputs.R). Usage: python make_ms.py <inputs.h5ad> <out dir> [n_cores] [n_perm]"""
import sys

from nb import Notebook

inputs, out = sys.argv[1], sys.argv[2]
n_cores = int(sys.argv[3]) if len(sys.argv) > 3 else 16; n_perm = int(sys.argv[4]) if len(sys.argv) > 4 else 999
nb = Notebook()

nb.md("""# Multiple sclerosis: lesion against control cortex (Schirmer et al. 2019)

Schirmer et al. (2019, Nature) profiled nuclei (snRNA-seq) from cortical lesions of multiple sclerosis (MS) patients and from
control cortex. As in the Cacoa preprint: 21 samples (12 MS, 9 control) and 46,340 nuclei in 19 populations, with the study's
condition-specific labels merged. The R version of this notebook (`ms_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- **batches nested in the diagnosis**: the capture and sequencing batches are the strongest structure in the data and most of
  them hold one diagnosis only; we compare the test without batch control with two ways of controlling for the sequencing batch
  (permutation within batches, and a random intercept per batch);
- a covariate that refines the tested one (`stage`), tested as two contrasts against control;
- a cluster-free finding the cell types miss: a reactive tail of the astrocytes;
- gene programs, differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.""")
nb.code(f"""import anndata
import numpy as np
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = {n_cores}, {n_perm}""")

nb.md("""## Initialization

`prepare_ms_inputs.R` builds the input from the preprint's Conos object: raw counts in `X`, the sample and cell type in `obs`, the
Conos UMAP and graph in `obsm["X_umap"]` and `obsp["connectivities"]`, and the sample table in `uns["sample_meta"]`.""")
nb.code(f"""adata = anndata.read_h5ad("{inputs}")
meta = adata.uns["sample_meta"]
meta["diagnosis"] = pd.Categorical(meta["diagnosis"], ["Control", "MS"])   # the reference level first, as R
adata.obs["diagnosis"] = pd.Categorical(adata.obs["sample"].map(meta["diagnosis"]).astype(str), ["Control", "MS"])
meta""")
nb.code("""pl.embeddings(adata, ["cell_type", "diagnosis"], titles=["cell type", "diagnosis"]);""")

nb.md("""## The model

### The design

We first check, on the sample table alone, how the covariates relate to the diagnosis and to each other:""")
nb.code("""pl.design_associations(meta, test="diagnosis");""")
nb.code("""pl.design_balance(meta, "diagnosis");""")
nb.md("""The batches are the problem: capture batch CAP7 (sequencing batch SEQ5) holds controls only, CAP3, CAP4 and CAP6 (SEQ2, SEQ4)
MS samples only. `stage` is the diagnosis refined and cannot be adjusted for.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample expression distances of every cell type:""")
nb.code("""covariates = ["diagnosis", "Capbatch", "Seqbatch", "region", "age", "sex", "RIN", "PMI", "n.cells", "median.umi"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);""")
nb.code("""pl.covariate_summary(screen, mode="marginal");""")
nb.md("""The batches dominate: the capture and the sequencing batch are associated with expression in most cell types and explain
about 15 % of the between-sample variation in the median cell type; the region and the diagnosis follow far behind, and age, sex,
RIN and PMI explain nothing. With 21 samples the adjusted (partial) test has too few degrees of freedom.

The variance partition: the share of each cell type's between-sample variation explained only by the diagnosis, only by the
capture batch, only by age, and jointly:""")
nb.code("""parts = tl.variance_partition(adata, ["diagnosis", "Capbatch", "age"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.md("""The sample maps place the samples by their expression distances (one cell type, then all together) and by their composition:""")
nb.code("""D23 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="EN-L2-3")
pl.sample_map(D23, meta, color_by="Capbatch", shape_by="diagnosis", title="EN-L2-3");""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="diagnosis", shape_by="Seqbatch", title="all cell types");""")
nb.code("""Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="diagnosis", shape_by="Seqbatch", title="composition");""")
nb.md("""Metadata separation, each column of the sample table on the distances combined over all cell types:""")
nb.code("""sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")

nb.md("""### Setting the model

Here we test the effect of the *diagnosis*, with `Control` as the reference. The batch models are compared with this one below.""")
nb.code("""model = tl.set_model(adata, "~ diagnosis", "diagnosis", sample_meta=meta)
model""")

nb.md("""## Composition

### Cluster-based

We estimate the change in each cell type's abundance relative to the others:""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);""")
nb.md("""The excitatory neurons of layers 2-6 and the PV, SV2C and VIP interneurons are depleted in MS, the microglia, phagocytes,
stromal and T cells enriched; the reference set is the glial and vascular populations.""")
nb.md("""The contrast tree and the predicted proportions are two other views of the same fit:""")
nb.code("""pl.contrast_tree(comp);""")
nb.code("""pl.predicted_composition(comp);""")
nb.md("""The samples behind these estimates (women and men as different symbols):""")
nb.code("""pl.composition_samples(comp, n_top=12, shape_by="sex", sample_meta=meta);""")

nb.md("""### Cluster-free

The density map asks the composition question in diffusion neighborhoods of the cell graph (outlined: significant regions):""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);""")
nb.md("""#### The reactive astrocytes

The preprint singled out a tail of the astrocytes, denser in MS and invisible at the level of the cell type. We zoom in on the
astrocytes and compare the density change with the reactive-astrocyte markers GFAP, CD44 and TNC:""")
nb.code("""ast = adata.obs["cell_type"] == "Astrocytes"
lo, hi = np.quantile(adata.obsm["X_umap"][ast.to_numpy()], [0.002, 0.998], axis=0)
lib = np.asarray(adata.X.sum(axis=1)).ravel()
panels = {"density change (log2 FC)": dm.cells["effect"].reindex(adata.obs_names).to_numpy()}
for g in ["GFAP", "CD44", "TNC"]:
    panels[g] = np.log1p(np.asarray(adata[:, g].X.todense()).ravel() / lib * 1e4)
import matplotlib.pyplot as plt
fig, axes = plt.subplots(2, 2, figsize=(10, 8), dpi=pl.DPI)
for ax, (title, v) in zip(axes.ravel(), panels.items()):
    pl.embedding(adata, v, title=title, symmetric=title.startswith("density"), size=2, ax=ax, show=False)
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1])""")
nb.md("""The significant tail is where GFAP, CD44 and TNC are expressed most: a reactive state that the astrocytes as a whole do not show
(their per-type test below is not significant).""")

nb.md("""## Expression shifts

### Cluster-based

We estimate how far each cell type's expression moves between the conditions (the distance model), with its significance from
gsd; the margin counts the genes changed at a gene-level FDR of 10 %:""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);""")
nb.md("""The shifts are small (at most 0.20, EN-PYR) and their significance is borderline: EN-L2-3, OL, the microglia, IN-VIP and
EN-MIX sit at an adjusted p of about 0.04 here and 0.051 in R, with EN-L4, EN-L5-6, the astrocytes and OPC just above 0.05 in
both. A result this close to the 0.05 threshold can fall on either side of it. The section on
the batches shows why the test misses by so little.""")
nb.md("""The genes behind the shifts of six cell types (size: |z|, color: log2 fold change):""")
nb.code("""pl.shift_genes(gs, cell_types=["EN-L2-3", "EN-L4", "IN-VIP", "OL", "Astrocytes", "Microglia"]);""")
nb.md("""The dispersion change asks whether the samples of one condition vary more among themselves; one cell type in detail:""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.code("""pl.shift_detail(sh, "EN-L2-3", meta);""")

nb.md("""### Cluster-free

The expression-shift map tests every neighborhood with the same statistic; `keep_genes=True` keeps the per-gene evidence for the
gene programs below.""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
pl.shift_map(adata, sm);""")
nb.md("""Per cell type, the group test of each map: the density map, then the shift map.""")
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
nb.md("""P1 is the one program lower in MS: in the oligodendrocytes, with the myelin gene `CLDN11`. The others are higher in MS, again
mostly in the oligodendrocytes, each with another population: P2 in the OPCs, P3 in the astrocytes and the microglia, P7 and P8 in
the microglia, P9 at one end of the astrocytes. P2-P4 are nearly tied in localization and come in another order in R.""")
nb.md("""Programs found and described on the same data are descriptive. The split-sample test finds programs on one half of the
samples and tests them on the other half:""")
nb.code("""split = tl.gene_program_split_test(adata, model, n_programs=8, n_permutations=N_PERM, n_cores=N_CORES)
split.summary""")
nb.md("""Seven of the eight programs found on one half of the samples are called again on the other half (in 31-86 % of the tested cells,
group-level p-values 0.008-0.015); one (P1) is not called in any cell, although its group test gives p = 0.019. R draws the same
halves; its discovery programs differ slightly, so another program is the one not called there.""")

nb.md("""## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted functionally. We run pseudobulk
limma-voom on the same model (positive: higher in MS):""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["EN-L2-3"].head(10)""")
nb.code("""pl.de_counts(de);""")
nb.md("""EN-L2-3 has the most DE genes, then IN-VIP and OL; EN-L4, with 194 genes changed by the gene-level test, has none: the counts
follow the power of each test, not the size of the change.""")
nb.code("""pl.volcano(de, "EN-L2-3");""")
nb.md("""Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type (red: up in MS).""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")
nb.md("""The top gene sets of EN-L2-3:""")
nb.code("""enr.results["EN-L2-3"].head(15)[["term", "size", "NES", "padj"]]""")
nb.md("""Up in MS, in nearly every neuronal and glial type: translation and ribosome biogenesis, the electron transport chain and
chaperone-mediated protein folding, the neuronal stress response of the study.""")

nb.md("""## Controlling for the sequencing batch

Two of the five sequencing batches hold MS samples only (SEQ2, SEQ4) and one controls only (SEQ5):""")
nb.code("""pd.crosstab(meta["diagnosis"], meta["Seqbatch"])""")
nb.md("""A comparison without batch control therefore mixes batch differences into the MS effect. We control for the sequencing batch
in two ways. With the grouping term `(1 | Seqbatch)` the diagnosis labels are permuted only within batches; with
`random_baseline=True` the composition model instead fits a random intercept per batch, which keeps the information of every
sample. We refit the main analyses:""")
nb.code("""model_b = tl.set_model(adata, "~ diagnosis + (1 | Seqbatch)", "diagnosis", sample_meta=meta)
gs_b = tl.expression_shifts(adata, model_b, n_permutations=N_PERM)
sh_b = tl.expression_shifts(adata, model_b, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
comp_b = tl.composition(adata, model_b, n_randomizations=N_PERM)
comp_r = tl.composition(adata, model_b, n_randomizations=N_PERM, random_baseline=True)
dm_b = tl.density_map(adata, model_b, n_permutations=N_PERM, n_cores=N_CORES)
sm_b = tl.shift_map(adata, model_b, n_permutations=N_PERM, n_cores=N_CORES)""")
nb.md("""The expression shifts without (top) and with (bottom) control for the sequencing batch:""")
nb.code("""pl.expression_shifts(sh, gsd=gs, title="~ diagnosis");
pl.expression_shifts(sh_b, gsd=gs_b, title="~ diagnosis + (1 | Seqbatch)");""")
nb.md("""With batch control the same magnitudes become significant in ten cell types: permuting the labels across batches moves the
batch differences into the null distribution and widens it. The composition without batch control, with permutation within
batches, and with a random intercept per batch:""")
nb.code("""import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 3, figsize=(17, 6.5))
for ax, (c, title) in zip(axs, [(comp, "~ diagnosis"), (comp_b, "~ diagnosis + (1 | Seqbatch)"), (comp_r, "random intercept per Seqbatch")]):
    pl.composition(c, center="none", title=title, ax=ax, show=False)
plt.tight_layout(); plt.show()""")
nb.md("""For the composition it goes the other way: none of the 11 changes remains with permutation within batches, and five
(EN-L2-3, EN-L4, IN-PV, IN-SV2C, microglia) with a random intercept per batch. The share of each cell type's log-ratio variance that lies between the
batches, from the random-intercept fit:""")
nb.code("""comp_r.random["icc"].round(2)""")
nb.md("""The batch structure inflates one result and hides another, depending on whether the batch differences end up in the
estimate (the composition) or in the null distribution (the expression shifts). The cluster-free maps (adjusted z-scores)
without (left) and with (right) control for the sequencing batch:""")
nb.code("""fig, axs = plt.subplots(2, 2, figsize=(11, 10))
pl.density_map(adata, dm, panels="z_adj", titles=["density: ~ diagnosis"], ax=axs[0, 0], show=False)
pl.density_map(adata, dm_b, panels="z_adj", titles=["density: ~ diagnosis + (1 | Seqbatch)"], group_key=None, ax=axs[0, 1], show=False)
pl.shift_map(adata, sm, panels="z_adj", titles=["expression shift: ~ diagnosis"], ax=axs[1, 0], show=False)
pl.shift_map(adata, sm_b, panels="z_adj", titles=["expression shift: ~ diagnosis + (1 | Seqbatch)"], group_key=None, ax=axs[1, 1], show=False)
plt.tight_layout(); plt.show()""")
nb.md("""With batch control the density map keeps the loss of the upper-layer neurons and the gains of the microglia and the astrocyte
tail, with fewer significant cells; the expression-shift map becomes stronger in nearly every population. The maps repeat the per-type
result: the batches hide expression differences and inflate composition differences.""")

nb.md("""### Without sample 4_D9

One MS sample, `4_D9`, has no upper-layer excitatory neurons and the largest IN-SST share. The composition with and without it:""")
nb.code("""keep = adata.obs["sample"] != "4_D9"
sub, meta_sub = adata[keep.to_numpy()].copy(), meta.drop(index="4_D9")
comp_x = tl.composition(sub, "~ diagnosis", "diagnosis", sample_meta=meta_sub, n_randomizations=N_PERM)
fig, axs = plt.subplots(1, 2, figsize=(14, 6.5))
pl.composition(comp, title="all samples", ax=axs[0], show=False); pl.composition(comp_x, title="without 4_D9", ax=axs[1], show=False)
plt.tight_layout(); plt.show()""")

nb.md("""### Lesion stage

We test each lesion stage against control:""")
nb.code("""for lvl in ["Acute/Chronic active", "Chronic inactive"]:
    m = tl.set_model(adata, "~ stage", f"stage: {lvl} vs Control", sample_meta=meta)
    g = tl.expression_shifts(adata, m, n_permutations=N_PERM)
    s = tl.expression_shifts(adata, m, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
    pl.expression_shifts(s, gsd=g, title=f"{lvl} vs Control")""")
nb.code("""pd.crosstab(meta["stage"], meta["Seqbatch"])""")
nb.md("""The chronic inactive lesions shift more than the active ones, but with four samples nothing is significant, and all four come
from the MS-only batches SEQ2 and SEQ4: their comparison with the controls is a comparison between batches.""")

nb.md("""## Robustness

How much each sample moves each shift when it is left out:""")
nb.code("""pl.sample_influence(sh, meta);""")
nb.md("""The sample distances that remain after the diagnosis is accounted for, colored by covariates not in the model:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["diagnosis"])
for col in ["Seqbatch", "region", "RIN"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="diagnosis", title="residual after the model", adjusted=["diagnosis"])""")
nb.md("""The fit diagnostics show, for each sample and cell type, how far the sample lies from its fitted position (left) and how much
it moves the estimate (right). Things to look for: a row that stands out in every cell type (a sample unlike the rest of its
group), rows that move together (samples that share something the model does not include, such as a batch), and one condition
systematically further from its fit (a more heterogeneous condition).""")
nb.code("""pl.fit_diagnostics(sh, meta);""")
nb.md("""The SEQ5 controls lie off their fitted position in the same direction in the neurons, a batch signature, and `5546_BA9`
moves the shifts most.""")
nb.code("""pl.fit_diagnostics(comp, meta);""")
nb.md("""In the composition, `4_D9` (no upper-layer neurons) has the largest residuals and moves those loadings most.""")
nb.md("""We refit the shifts under alternative adjustment sets: each batch, the region and age:""")
nb.code("""models = {"current": model.formula, "plus Seqbatch": "~ diagnosis + Seqbatch", "plus Capbatch": "~ diagnosis + Capbatch",
          "plus region": "~ diagnosis + region", "plus age": "~ diagnosis + age"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.md("""Adjusting for either batch makes the shifts larger, not smaller, because the adjusted contrast is estimated within the mixed
batches; the microglial shift turns slightly negative.""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "plus Capbatch"},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);""")

nb.md("""## Summary

- MS cortex loses upper-layer excitatory neurons and PV, SV2C and VIP interneurons and gains microglia and other immune cells;
  the density map adds a reactive astrocyte tail that the cell types miss.
- The expression shifts are small and diffuse, borderline without batch control and significant in ten types with the sequencing
  batch controlled for;
  the neurons and the glia up-regulate translation, oxidative phosphorylation and the heat-shock response.
- The batches are nested in the diagnosis: permuting within them sharpens the expression result and removes the composition
  result, and a random intercept per batch keeps five composition changes. The chronic inactive lesions are confounded with the
  batches.
- The gene programs use a different clustering than R's (precision-weighted correlation), so they are not expected to match R's
  one to one.""")
nb.write(f"{out}/ms_cacoa.ipynb")
