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

- a **paired design**: the grouping term `(1 | patient)` relabels the condition within patients, compared with the unpaired model,
  with the patient as a fitted factor and, for the composition and the DE, with a random intercept per patient;
- populations present in one condition only (the tumor-specific keratinocytes), left out of the composition test;
- the expression-shift map on two cell graphs;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.""")
nb.code(f"""import anndata
import pandas as pd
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
nb.md("""Metadata separation: every usable column of the sample table against the expression distances combined over all cell types.""")
nb.code("""sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")
nb.md("""Once the condition is accounted for, the patient explains about as much of the between-sample variation as the condition in
most cell types (its unique share in the variance partition). On its own it explains nothing (adjusted R² below zero on the
sample map): the tumor-normal difference dominates the distances, and the patient differences show only within each arm. The
condition separates the arms along the first axis:""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="patient", shape_by="condition", title="all cell types");""")

nb.md("""### Setting the model

The pairing as a grouping term: `(1 | patient)` is not fitted, it restricts the relabeling of the condition to within patients.""")
nb.code("""model = tl.set_model(adata, "~ condition + (1 | patient)", "condition", sample_meta=meta)
model""")

nb.md("""## Composition

### Cluster-based

The tumor-specific keratinocytes (`TSK`) occur in tumors only and are left out of the test (`exclude_types`).""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM, exclude_types="TSK")
pl.composition(comp);""")
nb.md("""The tumor-enriched dendritic cells (`PDC`, `ASDC`), B cells and macrophages rise; the differentiated and cycling keratinocytes
and the eccrine cells take a smaller share of the tumors.""")
nb.code("""pl.contrast_tree(comp);""")
nb.code("""pl.predicted_composition(comp);""")
nb.md("""The samples' own proportions:""")
nb.code("""pl.composition_samples(comp, n_top=8);""")

nb.md("""### Cluster-free""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);""")
nb.md("""The density map finds the same changes without the annotation: denser in the tumors are the plasmacytoid dendritic cells, the
macrophage and `CD1C` region and the `CLEC9A` dendritic cells; less dense are the basal and the differentiated keratinocytes.""")

nb.md("""## Expression shifts

### Cluster-based""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);""")
nb.md("""The genes behind the shifts of the cell types that change most:""")
nb.md("""The tumor-only populations (`TSK`, `PDC`, B cells) cannot be tested. Of the 13 cell types with a measured shift, 12 shift
significantly; only the MDSC do not. The keratinocyte states change most, followed by the fibroblasts and a group of immune and
adnexal populations.""")
nb.code("""pl.shift_genes(gs);""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.code("""pl.shift_detail(sh, "Fibroblast", meta);""")

nb.md("""### Cluster-free""")
nb.md("""`keep_genes=True` keeps the per-gene evidence of the map, for the gene programs below.""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
pl.shift_map(adata, sm);""")
nb.md("""#### The map on another graph

The same map on the Harmony graph of the same cells (`graph_key`, `basis`):""")
nb.code("""sm_h = tl.shift_map(adata, model, graph_key="connectivities_harmony", n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm_h, basis="X_umap_harmony");""")
nb.md("""Per cell type, the group test of each map: the density map and the shift map on the preprint's graph, then the shift map on
the Harmony graph.""")
nb.code("""pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
pl.map_summary_plot(adata, sm_h);""")
nb.md("""The shift map calls every cell type on both graphs. On the Harmony graph the tumor-only B cells and plasmacytoid dendritic
cells are called in only 6 % and 4 % of their cells: there they form their own neighborhoods without normal cells, which cannot be
compared between the conditions. Whether a population present in one condition only is compared at all depends on how the graph
links it to the rest.""")
nb.md("""#### Gene programs

Which genes change together, and where: the genes changed in the shift map, clustered into programs by the correlation of their
changes over the cells (descriptive: found and described on the same data). The 1,000 genes changed in the most cells are
clustered (`max_genes`). Python clusters by the precision-weighted correlation of the changes, so its programs are not those of
R's `estimateGenePrograms()`.""")
nb.code("""programs, _ = tl.gene_programs(adata, model, shift_map=sm, max_genes=1000, n_programs=15)
pl.program_scores(adata, programs);""")
nb.code("""programs.genes.sort_values(["program", "cell_frac"], ascending=[True, False]).groupby("program").head(8)""")
nb.md("""As in R, 15 programs (`n_programs`; None chooses the number by the silhouette).

The split-sample test finds programs on a random half of the samples and tests each one on the other half:""")
nb.code("""split = tl.gene_program_split_test(adata, model, n_programs=8, n_cores=N_CORES, scale=sm.scale if sm.scale is not None else 0.05)
split.summary""")
nb.md("""On the test half, the programs are called in 37-77 % of the tested cells. The group-level p-value is 0.085 for all of them:
with about half of the 17 samples that is the smallest value the relabeling allows, so the per-cell calls carry the evidence.""")

nb.md("""## Differential expression and its function

Pseudobulk limma-voom on the same model; the grouping term enters as a random intercept per patient (one within-patient
correlation per cell type, estimated from its genes).""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["KC_Diff"].head(10)""")
nb.code("""pl.de_counts(de);""")
nb.code("""pl.volcano(de, "Fibroblast");""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")
nb.md("""As in R, the keratinocytes carry the most enriched sets, and the immune populations lose cytoplasmic translation. The top gene
sets of one cell type:""")
nb.code("""enr.results["Fibroblast"].head(15)[["term", "size", "NES", "padj"]]""")

nb.md("""## What the pairing changes

The shifts refitted without the pairing, with the patient as a fitted factor and with the technical summaries:""")
nb.code("""models = {"current": model.formula, "unpaired": "~ condition", "patient as a factor": "~ condition + patient",
          "plus n.cells": "~ condition + n.cells + (1 | patient)", "plus median.umi": "~ condition + median.umi + (1 | patient)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.md("""For the composition, the loadings without the pairing, with it, and with a random intercept per patient (`random_baseline=True`):""")
nb.code("""comp_unpaired = tl.composition(adata, "~ condition", "condition", sample_meta=meta, n_randomizations=N_PERM, exclude_types="TSK")
comp_random = tl.composition(adata, model, n_randomizations=N_PERM, exclude_types="TSK", random_baseline=True)
for c, title in [(comp_unpaired, "unpaired"), (comp, "paired: relabeling within patients"), (comp_random, "random intercept per patient")]:
    print(title); pl.composition(c, center="none");""")
nb.md("""The share of each cell type's log-ratio variance that lies between patients, from the random-intercept fit:""")
nb.md("""Without the pairing, two cell types pass the adjustment (`PDC`, `ASDC`); with the relabeling within patients, seven. With the
random intercept the loadings are as in R, but here no cell type passes (adjusted p 0.053 or more), while R's random-intercept
fit calls nine: the random-baseline p-values differ between the two implementations.""")
nb.code("""comp_random.random["icc"].round(2)""")
nb.md("""For the DE, the random intercept against the unpaired model and the patient as a fixed factor:""")
nb.code("""de_unpaired = tl.de_per_cell_type(adata, "~ condition", "condition", sample_meta=meta, method="limma-voom")
de_fixed = tl.de_per_cell_type(adata, "~ condition + patient", "condition", sample_meta=meta, method="limma-voom")
pd.DataFrame({name: {ct: int((t["padj"] < 0.05).sum()) for ct, t in d.results.items()}
              for name, d in [("unpaired", de_unpaired), ("random intercept", de), ("patient as a fixed factor", de_fixed)]})""")

nb.md("""## Robustness""")
nb.code("""pl.sample_influence(sh, meta);""")
nb.code("""pl.fit_diagnostics(sh, meta);""")
nb.code("""pl.fit_diagnostics(comp, meta);""")
nb.md("""The sample distances left after the condition is removed, colored by the technical summaries the model leaves out:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition"])
for col in ["median.umi", "n.cells"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition"])""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "patient as a factor"},
                                         n_permutations=N_PERM, current=comp, exclude_types="TSK")
pl.sensitivity(csens);""")

nb.md("""## Summary

- Tumor against normal skin is a strong contrast in almost every population, led by the keratinocyte states.
- The patient pairing is a large second source of variation: as a grouping term it makes the composition test sharper, for the
  expression shifts it changes little here, and as a fitted factor it spends most of the degrees of freedom.
- In the DE, the random intercept per patient finds more genes than the unpaired model (in `KC_Diff`, 4,891 against 4,008).""")
nb.code("""import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}""")
nb.write(f"{out}/scc_cacoa.ipynb")
