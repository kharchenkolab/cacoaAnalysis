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

- a **batch nested in the condition**: it cannot be adjusted for, and the notebook shows what treating the batch as the unit of
  the test (`(1 | batch)`) does to the p-values;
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
nb.md("""The oligodendrocytes show a condition structure on the embedding, and the AD nuclei of the OPCs sit on one side of their
cluster; the other cell types mix.""")

nb.md("""## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the two arms; `batch` is named
explicitly:""")
nb.code("""design_covs = ["batch", "sex", "n.cells", "median.umi", "median.genes", "median.pct.mt"]
pl.design_associations(meta, covariates=["condition"] + design_covs, test="condition");""")
nb.code("""pl.design_balance(meta, "condition", covariates=design_covs);""")
nb.md("""Each batch holds one condition, so a batch effect cannot be told from the disease effect, and the technical summaries are
nearly batch-level quantities, tied to the condition too.

### What the covariates explain""")
nb.code("""covariates = ["condition", "sex", "n.cells", "median.umi", "median.genes", "median.pct.mt"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);""")
nb.code("""pl.covariate_summary(screen, mode="marginal");""")
nb.md("""Alone (rings), the condition is associated with the four glial types and the mitochondrial fraction with all five tested
types. Adjusted for each other, with twelve samples, no covariate is significant in OPCs, astrocytes or oligodendrocytes: the
condition and the batch-level technical summaries cannot be told apart (in microglia and neurons the partial test falls back to
the marginal one).""")
nb.code("""parts = tl.variance_partition(adata, ["condition", "median.pct.mt", "sex"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.md("""The sample maps (MDS of the sample distances), over all cell types and for the composition, the batch as the shape:""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="condition", shape_by="batch", title="all cell types");""")
nb.code("""pl.sample_map(D, meta, color_by="median.pct.mt", shape_by="sex", title="all cell types");""")
nb.code("""Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="condition", shape_by="batch", title="composition");""")
nb.md("""The two samples of a batch are neighbors, and the batch explains more of the distances than the condition: sample and batch
effects cannot be told apart in this design.

Metadata separation: every usable column of the sample table against the expression distances combined over all cell types.""")
nb.code("""sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")

nb.md("""### Setting the model

The model contains the condition only; the reference level is `Control`. With 6 + 6 samples all 924 relabelings are enumerated.""")
nb.code("""model = tl.set_model(adata, "~ condition", "condition", sample_meta=meta)
model""")

nb.md("""## Composition

### Cluster-based""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);""")
nb.md("""AD samples have more oligodendrocytes and fewer OPCs (adjusted p 0.026 for both); the astrocyte loading is negative but not
significant.""")
nb.code("""pl.contrast_tree(comp);""")
nb.code("""pl.predicted_composition(comp);""")

nb.md("""### Cluster-free

The density map in diffusion neighborhoods of the cell graph:""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);""")

nb.md("""## Expression shifts

### Cluster-based

The size of each cell type's shift from the distance model, its significance from gsd; the margin counts the genes changed at a
gene-level FDR of 10 %.""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);""")
nb.md("""The genes behind the shifts of the cell types that change most:""")
nb.md("""Five of the six cell types shift significantly; the astrocytes, oligodendrocytes and OPCs most, the neurons within the noise
band. `endo` has too few samples with 10 nuclei for a size.""")
nb.code("""pl.shift_genes(gs);""")
nb.md("""The dispersion change (`effect="var"`) and the oligodendrocytes in detail:""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.code("""pl.shift_detail(sh, "oligo", meta);""")
nb.md("""Only the oligodendrocytes are significantly more heterogeneous in AD, and the detail shows why: the AD samples form two
groups, `AD3`/`AD4` (the female batch with control-like technical metrics) and the other four.""")

nb.md("""### Cluster-free

`keep_genes=True` keeps the per-gene evidence of the map, for the gene programs below.""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
pl.shift_map(adata, sm);""")
nb.md("""Per cell type, the group test of each map:""")
nb.code("""pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);""")
nb.md("""#### Gene programs

Which genes change together, and where: the genes changed in the shift map, clustered into programs by the correlation of their
changes over the nuclei (descriptive: found and described on the same data).""")
nb.code("""programs, _ = tl.gene_programs(adata, model, shift_map=sm, max_genes=1000, n_programs=15)
pl.program_scores(adata, programs);""")
nb.code("""programs.genes.sort_values(["program", "cell_frac"], ascending=[True, False]).groupby("program").head(8)""")
nb.md("""As in R, 15 programs (`n_programs`; None chooses the number by the silhouette). The split-sample test finds programs on a
random half of the samples and tests each one on the other half; with three against three samples, the group-level test cannot
go below 0.1:""")
nb.code("""split = tl.gene_program_split_test(adata, model, n_programs=8, n_cores=N_CORES, scale=sm.scale if sm.scale is not None else 0.05)
split.summary""")

nb.md("""## Differential expression and its function

Pseudobulk limma-voom on the same model (positive: higher in AD). The nuclei are shallow, so genes are kept when detected in at
least 1 % of the nuclei of a cell type.""")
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

nb.md("""## The 10x batches

The grouping term `(1 | batch)` exchanges the condition between whole batches instead of samples. The estimates do not change;
the number of independent units does (20 arrangements of six batches, smallest attainable p-value 0.1 with the mirror ties).""")
nb.code("""model_b = tl.set_model(adata, "~ condition + (1 | batch)", "condition", sample_meta=meta)
gs_b = tl.expression_shifts(adata, model_b, n_permutations=N_PERM)
sh_b = tl.expression_shifts(adata, model_b, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
comp_b = tl.composition(adata, model_b, n_randomizations=N_PERM)
print("samples as units"); pl.expression_shifts(sh, gsd=gs);
print("batches as units"); pl.expression_shifts(sh_b, gsd=gs_b);""")
nb.code("""print("samples as units"); pl.composition(comp, center="none");
print("batches as units"); pl.composition(comp_b, center="none");""")
nb.md("""Is the batch a unit? The sample distances left after the condition is removed, colored by the batch and the mitochondrial
fraction:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition"])
for col in ["batch", "median.pct.mt"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition"])""")
nb.md("""It is: the two samples of a batch lie together after the condition is removed, so the 12 samples are not 12 independent
observations, and the batch-level test has too few arrangements to be significant. The rest of the notebook keeps the per-sample
model; its p-values should be read with this in mind.""")

nb.md("""## Robustness

How much each sample moves each shift when it is left out:""")
nb.code("""pl.sample_influence(sh, meta);""")
nb.md("""The fit diagnostics for the shifts and the composition:""")
nb.code("""pl.fit_diagnostics(sh, meta);""")
nb.code("""pl.fit_diagnostics(comp, meta);""")
nb.md("""The shifts refitted with the technical summaries added one at a time and together:""")
nb.code("""models = {"current": model.formula, "plus median.pct.mt": "~ condition + median.pct.mt", "plus median.umi": "~ condition + median.umi",
          "plus median.genes": "~ condition + median.genes", "all three": "~ condition + median.pct.mt + median.umi + median.genes"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.md("""The four glial types stay significant in all five models, and adjusting for the mitochondrial fraction makes their shifts
larger rather than smaller; the small neuron shift loses significance.""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas={k: models[k] for k in ["current", "plus median.pct.mt", "plus median.umi"]},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);""")

nb.md("""## Summary

- AD against control shifts the expression of the glia most (astrocytes, oligodendrocytes, OPCs, then the microglia); the
  composition moves toward oligodendrocytes and away from OPCs, and the density map finds the same without the annotation.
- The AD oligodendrocytes are more heterogeneous, and the heterogeneity is the batch structure.
- The batch is nested in the condition and the technical summaries are batch-level quantities. Adjusting for the summaries does
  not remove the glial shifts, but with the batch as the unit nothing is significant: a batch effect confounded with the disease
  cannot be excluded from these data.""")
nb.code("""import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}""")
nb.write(f"{out}/alz_cacoa.ipynb")
