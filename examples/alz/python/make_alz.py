"""Writes the Python alz example notebook (alz_cacoa.ipynb): the analyses of the R notebook notebooks/alz/alz_cacoa.Rmd on the
same input (alz_inputs.h5ad, written by notebooks/alz/prepare_alz_inputs.R). Usage: python make_alz.py <inputs.h5ad> <out dir> [n_cores] [n_perm]"""
import sys

from nb import Notebook

inputs, out = sys.argv[1], sys.argv[2]
n_cores = int(sys.argv[3]) if len(sys.argv) > 3 else 16; n_perm = int(sys.argv[4]) if len(sys.argv) > 4 else 999
nb = Notebook()

nb.md("""# Alzheimer's disease: entorhinal cortex of patients and controls (Grubman et al. 2019)

Grubman et al. (2019, Nature Neuroscience) profiled nuclei from the entorhinal cortex of 6 Alzheimer's disease (AD) patients and
6 controls (snRNA-seq, 10x): about 10,000 shallow nuclei (500-1,200 UMIs), dominated by oligodendrocytes. The nuclei of two
patients of the same condition were pooled in each 10x run, so the six **batches are nested in the condition**. The R version of
this notebook (`alz_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a **batch nested in the condition**: it cannot enter the model as a covariate; we compare the test without batch control with
  one that controls for the batch by permuting the condition between whole batches (`(1 | batch)`);
- technical covariates that differ between the arms, and what adjusting for them does;
- gene programs of the expression-shift map, as in the Cacoa preprint;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.""")
nb.code(f"""import anndata
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = {n_cores}, {n_perm}""")

nb.md("""## Initialization

`prepare_alz_inputs.R` builds the input from the preprint's Conos object: raw counts in `X`, the sample and cell type in `obs`,
the Conos embedding and graph in `obsm["X_umap"]` and `obsp["connectivities"]`, and the sample table in `uns["sample_meta"]`
(per patient the condition, the sex, the 10x batch and four technical summaries of its nuclei).""")
nb.code(f"""adata = anndata.read_h5ad("{inputs}")
meta = adata.uns["sample_meta"]
meta["condition"] = pd.Categorical(meta["condition"], ["Control", "AD"])   # Control first: the reference and the colors
adata.obs["condition"] = pd.Categorical(adata.obs["sample"].map(meta["condition"]).astype(str), ["Control", "AD"])
meta""")
nb.code("""pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);""")
nb.md("""The oligodendrocytes separate by condition on the embedding, and the AD nuclei of the OPCs sit on one side of their cluster.""")

nb.md("""## The model

### The design

We first check how the covariates relate to the condition and to each other (`batch` is named explicitly):""")
nb.code("""design_covs = ["batch", "sex", "n.cells", "median.umi", "median.genes", "median.pct.mt"]
pl.design_associations(meta, covariates=["condition"] + design_covs, test="condition");""")
nb.code("""pl.design_balance(meta, "condition", covariates=design_covs);""")
nb.md("""Each batch holds one condition, so a batch effect cannot be separated from the disease effect, and the technical summaries
are nearly batch-level quantities, tied to the condition as well.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample expression distances of every cell type, alone (rings)
and adjusted for the other covariates (dots):""")
nb.code("""covariates = ["condition", "sex", "n.cells", "median.umi", "median.genes", "median.pct.mt"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);""")
nb.code("""pl.covariate_summary(screen, mode="marginal");""")
nb.md("""Alone, the condition is associated with the four glial types, the mitochondrial fraction with all five tested types.
Adjusted for each other, no covariate is significant in the OPCs, astrocytes or oligodendrocytes: with twelve samples the
condition and the batch-level technical summaries cannot be told apart.

The variance partition: the share of the between-sample variation explained only by the condition, only by the mitochondrial
fraction, only by sex, and jointly:""")
nb.code("""parts = tl.variance_partition(adata, ["condition", "median.pct.mt", "sex"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.md("""The sample maps place the samples by their expression distances over all cell types and by their composition:""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="condition", shape_by="batch", title="all cell types");""")
nb.code("""pl.sample_map(D, meta, color_by="median.pct.mt", shape_by="sex", title="all cell types");""")
nb.code("""Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="condition", shape_by="batch", title="composition");""")
nb.md("""The two samples of a batch are neighbors, and the batch explains more of the distances than the condition: in this design,
sample and batch effects cannot be told apart.

Metadata separation: every usable column of the sample table against the expression distances combined over all cell types.""")
nb.code("""sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")

nb.md("""### Setting the model

Here we test the effect of the *condition*, with `Control` as the reference. With 6 + 6 samples, all 924 permutations of the condition labels
are enumerated.""")
nb.code("""model = tl.set_model(adata, "~ condition", "condition", sample_meta=meta)
model""")

nb.md("""## Composition

### Cluster-based

We estimate the change in each cell type's abundance relative to the others:""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);""")
nb.md("""AD samples have more oligodendrocytes and fewer OPCs (adjusted p 0.026 for both); the astrocyte loading is negative but not
significant.""")
nb.code("""pl.contrast_tree(comp);""")
nb.code("""pl.predicted_composition(comp);""")
nb.md("""The samples behind these estimates, women and men as different symbols:""")
nb.code("""pl.composition_samples(comp, n_top=6, shape_by="sex", sample_meta=meta);""")

nb.md("""### Cluster-free

The density map in diffusion neighborhoods of the cell graph:""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);""")

nb.md("""## Expression shifts

### Cluster-based

We estimate how far each cell type's expression moves between the conditions (the distance model), with its significance from
gsd; the margin counts the genes changed at a gene-level FDR of 10 %:""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);""")
nb.md("""Five of the six cell types shift significantly, the astrocytes, oligodendrocytes and OPCs most; the neuron shift lies within the permutation range. The genes behind the largest shifts:""")
nb.code("""pl.shift_genes(gs);""")
nb.md("""The dispersion change asks whether the samples of one condition vary more among themselves; the oligodendrocytes in detail:""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.code("""pl.shift_detail(sh, "oligo", meta);""")
nb.md("""Only the oligodendrocytes are significantly more heterogeneous in AD. The AD samples form two groups, `AD3`/`AD4` (one batch,
technically like the controls) and the other four: the dispersion effect is the batch structure.""")

nb.md("""### Cluster-free

The expression-shift map tests every neighborhood with the same statistic; `keep_genes=True` keeps the per-gene evidence for the
gene programs below.""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
pl.shift_map(adata, sm);""")
nb.md("""Per cell type, the group test of each map:""")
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
nb.md("""Most programs follow one or two cell types, often in opposite directions. P2 is higher in the AD OPCs and lower in the AD
astrocytes (`LIFR`, `SMOC1`); P1 is higher in the neurons and the microglia and lower in the astrocytes (`FAT3`, `PTN`). The two are
nearly tied in localization and come in the opposite order in R. P3 and P7 are higher in the oligodendrocytes (P7 with the
heat-shock gene `HSPA1A`), P4 and P5 lower there, P5 with genes of mature oligodendrocytes (`ST18`, `SLC24A2`, `MIR219A2`). P8 is
lower in the astrocytes, with their glutamate transporter and bicarbonate cotransporter genes (`SLC1A2`, `SLC4A4`) and `SPARCL1`.
P9 holds the mitochondrial transcripts (`MT-CO2`, `MT-CYB`), higher in the neurons and the microglia; in nuclei these often
reflect the preparation rather than the biology.""")
nb.md("""Programs found and described on the same data are descriptive. The split-sample test finds programs on one half of the
samples and tests them on the other half; with three against three samples, the group-level test cannot go below 0.1:""")
nb.code("""split = tl.gene_program_split_test(adata, model, n_programs=8, n_permutations=N_PERM, n_cores=N_CORES)
split.summary""")
nb.md("""With three against three samples in the test half, the group-level p-value cannot go much below 0.1 (0.096 here), and cell by cell
the programs are hardly called (in at most 10 % of the nuclei). Another split of these twelve samples calls most programs in
nearly all nuclei: with so few samples per half, the test says little either way.""")

nb.md("""## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted functionally. We run pseudobulk
limma-voom on the same model, keeping genes detected in at least 1 % of a cell type's nuclei (the nuclei are shallow):""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom", min_cell_count=5, min_cell_frac=0.01)
de.results["astro"].head(10)""")
nb.code("""pl.de_counts(de);""")
nb.code("""pl.volcano(de, "astro");""")
nb.md("""Up in AD astrocytes: the reactive-astrocyte markers `GFAP`, `NEAT1` and `ITGB4`.""")
nb.md("""Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score (red: up in AD).""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")
nb.code("""enr.results["astro"].head(15)[["term", "size", "NES", "padj"]]""")

nb.md("""## Controlling for the batch

Each 10x run pooled two patients of the same condition, so the batches are nested within the condition, and samples from one
batch share its technical effects. The model above treats the 12 samples as independent replicates. Here we control for the
batch with the grouping term `(1 | batch)`: the condition labels are permuted between whole batches rather than between samples, so
the test compares three AD batches with three control batches. The effect estimates are unchanged; the number of
independent observations drops from 12 to 6.""")
nb.code("""model_b = tl.set_model(adata, "~ condition + (1 | batch)", "condition", sample_meta=meta)
comp_b = tl.composition(adata, model_b, n_randomizations=N_PERM)
gs_b = tl.expression_shifts(adata, model_b, n_permutations=N_PERM)
sh_b = tl.expression_shifts(adata, model_b, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
dm_b = tl.density_map(adata, model_b, n_permutations=N_PERM, n_cores=N_CORES)
sm_b = tl.shift_map(adata, model_b, n_permutations=N_PERM, n_cores=N_CORES)""")
nb.md("""Composition without (left) and with (right) control for the batch:""")
nb.code("""import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 2, figsize=(13, 4.8))
pl.composition(comp, title="~ condition", ax=axs[0], show=False)
pl.composition(comp_b, title="~ condition + (1 | batch)", ax=axs[1], show=False)
plt.tight_layout(); plt.show()""")
nb.md("""Expression shifts without (top) and with (bottom) control for the batch:""")
nb.code("""pl.expression_shifts(sh, gsd=gs, title="~ condition");
pl.expression_shifts(sh_b, gsd=gs_b, title="~ condition + (1 | batch)");""")
nb.md("""The cluster-free maps (adjusted z-scores) without (left) and with (right) control for the batch:""")
nb.code("""fig, axs = plt.subplots(2, 2, figsize=(11, 10))
pl.density_map(adata, dm, panels="z_adj", titles=["density: ~ condition"], ax=axs[0, 0], show=False)
pl.density_map(adata, dm_b, panels="z_adj", titles=["density: ~ condition + (1 | batch)"], group_key=None, ax=axs[0, 1], show=False)
pl.shift_map(adata, sm, panels="z_adj", titles=["expression shift: ~ condition"], ax=axs[1, 0], show=False)
pl.shift_map(adata, sm_b, panels="z_adj", titles=["expression shift: ~ condition + (1 | batch)"], group_key=None, ax=axs[1, 1], show=False)
plt.tight_layout(); plt.show()""")
nb.md("""With six batches, three per condition, there are only 20 permutations, and each gives the same statistic as its mirror image
(the two labels swapped), so no p-value can fall below 0.1. The loadings and shifts are unchanged, but after correction across
cell types none remains significant, and the maps detect no significant region: with batch-level replication, this design has too little
power to detect the changes.

Is controlling for the batch warranted? The sample distances left after the condition is removed, colored by the batch and the
mitochondrial fraction:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition"])
for col in ["batch", "median.pct.mt"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition"])""")
nb.md("""It is: the two samples of a batch lie together after the condition is removed. Patients processed in the same batch are more
similar than patients of the same condition processed in different batches, so the 12 samples are not 12 independent
observations. The p-values of the model without batch control are therefore optimistic, while the batch-controlled test is
underpowered. We continue with the model without batch control and interpret its p-values with this caveat.""")

nb.md("""## Robustness

How much each sample moves each shift when it is left out:""")
nb.code("""pl.sample_influence(sh, meta);""")
nb.md("""Leaving out `AD3` or `AD4` increases the shift in every cell type: they pull the AD mean toward the controls.

The fit diagnostics show, for each sample and cell type, how far the sample lies from its fitted position (left) and how much
it moves the estimate (right). Things to look for: a row that stands out in every cell type (a sample unlike the rest of its
group), rows that move together (samples that share something the model does not include), and one condition systematically
further from its fit (a condition that is more heterogeneous).""")
nb.code("""pl.fit_diagnostics(sh, meta);""")
nb.md("""The two samples of each batch move together: `AD3` and `AD4` lie furthest from the AD fit in the oligodendrocytes, and the AD
samples are on the whole further from their fit than the controls (the heterogeneity of the dispersion test).""")
nb.code("""pl.fit_diagnostics(comp, meta);""")
nb.md("""In the composition the residuals again come in batch pairs.""")
nb.md("""We refit the shifts with the technical summaries added one at a time and together:""")
nb.code("""models = {"current": model.formula, "plus median.pct.mt": "~ condition + median.pct.mt", "plus median.umi": "~ condition + median.umi",
          "plus median.genes": "~ condition + median.genes", "all three": "~ condition + median.pct.mt + median.umi + median.genes"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.md("""The four glial types stay significant in all five models, and adjusting for the mitochondrial fraction makes their shifts
larger, not smaller; the small neuron shift loses significance. The same check for the composition:""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas={k: models[k] for k in ["current", "plus median.pct.mt", "plus median.umi"]},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);""")

nb.md("""## Summary

- AD shifts the expression of the glia most: astrocytes, oligodendrocytes and OPCs, then the microglia. The composition moves
  toward oligodendrocytes and away from OPCs; the density map finds the same without the annotation.
- The gene programs follow one or two glial types each, often in opposite directions (OPCs against astrocytes); the AD astrocytes
  express less of their glutamate transporter (`SLC1A2`) and add a reactive and immune signature.
- The batch is nested in the condition. Adjusting for the technical summaries does not remove the glial shifts, but with control for the batch nothing is significant: a batch effect confounded with the disease cannot be excluded from these data.""")
nb.write(f"{out}/alz_cacoa.ipynb")
