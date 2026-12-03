"""Writes the Python natri example notebook (natri_cacoa.ipynb): the analyses of the R notebook notebooks/natri/natri_cacoa.Rmd on
the same input (natri_inputs.h5ad, written by notebooks/natri/prepare_natri_inputs.R). Usage: python make_natri.py <inputs.h5ad> <out dir> [n_cores] [n_perm]"""
import sys

from nb import Notebook

inputs, out = sys.argv[1], sys.argv[2]
n_cores = int(sys.argv[3]) if len(sys.argv) > 3 else 16; n_perm = int(sys.argv[4]) if len(sys.argv) > 4 else 999
nb = Notebook()

nb.md("""# Pulmonary fibrosis at two centers: site, sex and age (Natri et al. 2024)

Natri et al. (2024, Nature Genetics) profiled lungs of pulmonary fibrosis (PF) patients and of control donors by scRNA-seq at two
centers, TGen and Vanderbilt. The data come from GEO (GSE227136) with the authors' annotation (26 populations), at most 2,000 cells
per lung: about 188,000 cells of 111 lungs (65 PF, 46 control). The PF lungs are idiopathic pulmonary fibrosis (`IPF`) or other
interstitial lung diseases (`Other_ILD`). The R version of this notebook (`natri_cacoa.Rmd`) runs the same analyses on the same
input.

What this notebook shows beyond the quick start:

- a **grouping term** for a balanced center: with `(1 | cohort)` the condition labels are permuted only among lungs of the same
  center;
- a covariate with **missing values** (sex): the model uses the lungs where it is recorded;
- a covariate strongly associated with the condition (age): the results with and without it, side by side, checked on the
  common age range;
- a comparison **within the patients** (IPF against the other interstitial lung diseases) with the controls kept in the model;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.""")
nb.code(f"""import anndata
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from cacoa import tl, pl
N_CORES, N_PERM = {n_cores}, {n_perm}""")

nb.md("""## Initialization

`prepare_natri_inputs.R` builds the input: raw counts in `X`, the lung and cell type in `obs`, the UMAP and kNN graph of a Harmony
embedding in `obsm["X_umap"]` and `obsp["connectivities"]`, and the sample table in `uns["sample_meta"]` (with the number of
cells and the median UMI count per lung). Sex is missing for 8 lungs and age for 14.""")
nb.code(f"""adata = anndata.read_h5ad("{inputs}")
meta = adata.uns["sample_meta"]
# the reference level first, as R's factor levels (it fixes the direction of the contrasts and the colors)
meta["condition"] = pd.Categorical(meta["condition"].astype(str), ["Control", "PF"])
meta["subtype"] = pd.Categorical(meta["subtype"].astype(str), ["Control", "IPF", "Other_ILD"])
adata.obs["condition"] = pd.Categorical(adata.obs["sample"].map(meta["condition"].astype(str)).to_numpy(), ["Control", "PF"])
adata""")
nb.code("""meta.head()""")
nb.code("""pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);""")

nb.md("""## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the two arms:""")
nb.code("""pl.design_associations(meta, test="condition");""")
nb.code("""pl.design_balance(meta, "condition");""")
nb.md("""The subtype refines the condition and cannot be its covariate. Age is associated with the condition: 16 of the 37 controls
with a recorded age are younger than the youngest PF lung. The two centers have the same share of PF lungs.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample expression distances of every cell type, alone (marginal)
and next to the other covariates (partial):""")
nb.code("""covariates = ["condition", "cohort", "sex", "age", "smoking", "ethnicity", "n.cells", "median.umi"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);""")
nb.code("""pl.covariate_summary(screen, mode="marginal");""")
nb.md("""The center is the strongest covariate, ahead of the condition; smoking and age follow, sex and ancestry explain nothing.

The variance partition: the share of the between-lung variation that only the condition, the center, sex or age explains:""")
nb.code("""parts = tl.variance_partition(adata, ["condition", "cohort", "sex", "age"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.md("""In most cell types the center explains more than the condition.

The sample maps: the lungs placed by the distances between their AT2 profiles, all cell types together, and the composition.""")
nb.code("""D_at2 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="AT2")
pl.sample_map(D_at2, meta, color_by="cohort", shape_by="condition", title="AT2");""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="age", shape_by="condition", title="all cell types");""")
nb.code("""Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="cohort", shape_by="condition", title="composition");""")
nb.md("""The AT2 profiles separate the lungs by both condition and center; over all cell types, condition and age order the lungs along
the same direction.

Metadata separation, every column of the sample table on the distances combined over all cell types:""")
nb.code("""sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")

nb.md("""### Setting the model

The center enters as a grouping term: rather than a fitted covariate, it restricts the permutations of the condition labels to
lungs of the same center, so differences between the centers cannot enter the test. Sex is a covariate; the lungs without a
recorded sex are left out.""")
nb.code("""model = tl.set_model(adata, "~ condition + sex + (1 | cohort)", "condition", sample_meta=meta)
model""")
nb.md("""The model uses the 103 lungs with a recorded sex.""")

nb.md("""## Composition

### Cluster-based""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);""")
nb.md("""Thirteen cell types change: AT1 and AT2 cells are lost, the capillary, lymphatic and arteriole endothelium and the monocytes
decline, and the basal, secretory and `KRT5-KRT17+` cells expand.""")
nb.code("""pl.contrast_tree(comp);""")
nb.code("""pl.predicted_composition(comp);""")
nb.md("""The lungs' own proportions of the cell types that change most (open symbols: lungs without the cell type):""")
nb.code("""pl.composition_samples(comp, n_top=8, shape_by="sex", sample_meta=meta);""")
nb.md("""Each change is a shift of a broad distribution; many lungs of either condition have no `KRT5-KRT17+` cells.""")

nb.md("""### Cluster-free

The density map asks the composition question without the annotation, in diffusion neighborhoods of the cell graph:""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);""")
nb.md("""AT1 and AT2 cells lose density; secretory, basal, ciliated and mesothelial cells gain it.""")

nb.md("""## Expression shifts

### Cluster-based

The size of each cell type's shift from the distances between the lungs' pseudobulk profiles, its significance from gsd; the
margin counts the genes changed at a gene-level FDR of 10 %.""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);""")
nb.md("""22 of 25 populations shift, the venous endothelial cells, macrophages and AT2 cells most. The pericyte, basal and `PLIN2+ FB`
estimates are wide: few control lungs have enough of these cells.""")
nb.md("""The genes behind the shifts of the cell types that change most:""")
nb.code("""pl.shift_genes(gs);""")
nb.md("""The dispersion change (`effect="var"`): are the PF lungs more different from each other than the controls?""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.md("""They are, in the populations that change most. The AT2 cells in detail:""")
nb.code("""pl.shift_detail(sh, "AT2", meta);""")

nb.md("""### Cluster-free""")
nb.md("""The expression-shift map tests every neighborhood with the same per-gene statistic:""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm);""")
nb.md("""The disease shifts expression throughout the lung. Both maps per cell type, by a group-level test of the type's mean statistic:""")
nb.code("""pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);""")

nb.md("""## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted; its counts follow the statistical power,
which is why the shift plot shows them only as a margin. Pseudobulk limma-voom on the same model; the grouping term enters as a
random intercept per center; the ten strongest genes of the AT2 cells:""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["AT2"].head(10)""")
nb.code("""pl.de_counts(de);""")
nb.code("""pl.volcano(de, "AT2");""")
nb.md("""Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type (red: up in PF).""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")
nb.md("""The fifteen strongest gene sets of the AT2 cells:""")
nb.code("""enr.results["AT2"].sort_values(["padj", "NES"], ascending=[True, False]).head(15)[["term", "size", "NES", "padj"]]""")
nb.md("""Up in PF: adhesion, migration and morphogenesis in nearly every population; down: translation, mitochondrial gene expression
and metabolism.""")

nb.md("""## Adding age

The controls are younger than the patients. Here we compare the model without age to the model with age, on the 97 lungs with a
recorded sex and age, and then repeat the comparison on the lungs within the common age range.""")
nb.code("""meta.groupby("condition", observed=True)["age"].describe()""")
nb.code("""complete = meta.index[meta["age"].notna() & meta["sex"].notna()]
common = complete[meta.loc[complete, "age"] >= meta.loc[meta["condition"] == "PF", "age"].min()]
ranges = {"all": complete, "common": common}
{k: len(v) for k, v in ranges.items()}""")
nb.md("""We fit the composition and the expression shifts of the four models (all lungs and the common age range, without and with age),
and the two cluster-free maps for all lungs without and with age:""")
nb.code("""formulas = {"plain": "~ condition + sex + (1 | cohort)", "age": "~ condition + sex + age + (1 | cohort)"}
fits, maps = {}, {}
for r, samples in ranges.items():
    ad_r = adata[adata.obs["sample"].isin(samples)].copy(); meta_r = meta.loc[samples]
    for k, f in formulas.items():
        m = tl.set_model(ad_r, f, "condition", sample_meta=meta_r)
        fits[f"{r}.{k}"] = (tl.composition(ad_r, m, n_randomizations=N_PERM),
                            tl.expression_shifts(ad_r, m, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2),
                            tl.expression_shifts(ad_r, m, n_permutations=N_PERM))
        if r == "all":
            maps[k] = (ad_r, tl.density_map(ad_r, m, n_permutations=N_PERM, n_cores=N_CORES), tl.shift_map(ad_r, m, n_permutations=N_PERM, n_cores=N_CORES))""")
nb.md("""The composition on all 97 lungs, without (left) and with (right) adjustment for age:""")
nb.code("""fig, axs = plt.subplots(1, 2, figsize=(15, 9))
for ax, k, t in zip(axs, ["all.plain", "all.age"], [formulas["plain"], formulas["age"]]):
    pl.composition(fits[k][0], title=t, ax=ax, show=False)
plt.tight_layout(); plt.show()""")
nb.md("""The expression shifts, without (left) and with (right) adjustment for age:""")
nb.code("""fig, axs = plt.subplots(1, 2, figsize=(15, 8))
for ax, k, t in zip(axs, ["all.plain", "all.age"], [formulas["plain"], formulas["age"]]):
    pl.expression_shifts(fits[k][1], gsd=fits[k][2], show_genes=False, title=t, ax=ax, show=False)
plt.tight_layout(); plt.show()""")
nb.md("""The cluster-free maps (adjusted z-scores) without (left) and with (right) adjustment for age: density (top) and expression
shifts (bottom).""")
nb.code("""fig, axs = plt.subplots(2, 2, figsize=(12, 11))
for j, (k, t) in enumerate([("plain", "unadjusted for age"), ("age", "adjusted for age")]):
    ad_r, dm_r, sm_r = maps[k]
    pl.density_map(ad_r, dm_r, panels=("z_adj",), ax=[axs[0, j]], titles=[f"density, {t}"], show=False)
    pl.shift_map(ad_r, sm_r, panels=("z_adj",), ax=[axs[1, j]], titles=[f"expression shift, {t}"], show=False)
plt.tight_layout(); plt.show()""")
nb.md("""Adjusting for age leaves the strongest changes (AT1, AT2, basal and `KRT5-KRT17+` cells) at about the same size but widens
every interval, because age absorbs part of the variation associated with the condition: the secretory, ciliated, mesothelial,
dendritic, capillary, lymphatic and activated myofibroblast changes lose significance, and the T-cell loading moves from about
zero to positive. Among the expression shifts the T cells, lymphatic and mesothelial cells lose significance. On the maps the
ciliated and macrophage regions of the density map are no longer significant, and neither are the T and lymphoid cells on the
expression-shift map.

Does the adjusted result rest on the young controls? The number of significant cell types in the four models:""")
nb.code("""L = pd.DataFrame({k: f[0].table()["loading"] / np.log(2) for k, f in fits.items()})
P = pd.DataFrame({k: f[0].table()["padj"] for k, f in fits.items()})
Q = pd.DataFrame({k: f[2].results.set_index("celltype")["padj"] for k, f in fits.items()})
pd.DataFrame({"composition": (P < 0.05).sum(), "expression shifts": (Q < 0.05).sum()}).T""")
nb.md("""The cell types whose composition result differs between the four models (log2 loadings, adjusted p):""")
nb.code("""differ = (P < 0.05).nunique(axis=1) > 1
pd.concat({"loading": L[differ].round(2), "padj": P[differ].round(3)}, axis=1)""")
nb.md("""On the common age range the adjusted result is the same as on all lungs, so the adjustment does not rest on the young controls.
Without age, the common range already loses the ciliated, dendritic, mesothelial and activated myofibroblast changes: these came
from the young controls. The capillary and secretory changes hold on the common range without age and fade only with it: here
these data cannot tell disease from age. (The arterioles sit at the threshold with age, so R and Python can fall on either side
of 0.05.)""")

nb.md("""### Age among the controls

Do the controls alone show the age trends that the adjustment removes? We fit age per decade among the 37 controls and compare
it with what it predicts over the age difference between the groups (the eight cell types with the strongest trend):""")
nb.code("""controls = complete[meta.loc[complete, "condition"] == "Control"]
ad_c = adata[adata.obs["sample"].isin(controls)].copy()
comp_age = tl.composition(ad_c, "~ age + sex + (1 | cohort)", "age", sample_meta=meta.loc[controls], n_randomizations=N_PERM)
gap = meta.loc[complete].groupby("condition")["age"].mean().diff().iloc[-1] / 10   # PF minus control, in decades
t = comp_age.table(); per_decade = 10 * t["loading"] / np.log(2)
pd.DataFrame({"per_decade": per_decade, "padj": t["padj"], "predicted_from_age_gap": per_decade * gap,
              "PF_without_age": L["all.plain"], "PF_with_age": L["all.age"]}).round(2).sort_values("per_decade", key=abs, ascending=False).head(8)""")
nb.md("""No cell type changes significantly with age among so few lungs, but the strongest trends point the way the adjustment moves the
PF loadings: the T and lymphoid cells decline with age among the controls, and the adjustment raises their PF loadings; the
arterioles rise with age, and the adjustment lowers theirs.""")

nb.md("""## IPF against the other interstitial lung diseases

Here we compare IPF with the other interstitial lung diseases. The controls stay in the model as a third level of the subtype, but
the permutations exchange the subtype labels only among the PF lungs.""")
nb.code("""model_sub = tl.set_model(adata, "~ subtype + sex + (1 | cohort)", "subtype: IPF vs Other_ILD", sample_meta=meta)
comp_sub = tl.composition(adata, model_sub, n_randomizations=N_PERM)
gs_sub = tl.expression_shifts(adata, model_sub, n_permutations=N_PERM)
sh_sub = tl.expression_shifts(adata, model_sub, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
fig, axs = plt.subplots(1, 2, figsize=(16, 9))
pl.composition(comp_sub, title="composition", ax=axs[0], show=False)
pl.expression_shifts(sh_sub, gsd=gs_sub, show_genes=False, title="expression shifts", ax=axs[1], show=False)
plt.tight_layout(); plt.show()""")
nb.md("""At most small differences: the PNEC cells are higher and the AT1 cells lower in IPF (adjusted p about 0.03-0.04; the
myeloid cells are at the threshold), and no population shifts in expression.""")

nb.md("""## Robustness

How much each lung moves each shift when it is left out, in jackknife standard errors; a dark cell marks a lung that carries much
of a cell type's estimate:""")
nb.code("""pl.sample_influence(sh, meta);""")
nb.md("""No lung moves a shift by more than about one standard error, except in the sparsely measured populations.

The fit diagnostics show each lung's distance from the model's fit (left) and its influence on the estimate (right), per cell type.
What to look for: a column where the lungs of one condition are systematically redder means that condition fits worse, that is,
it is more dispersed; a row red across many cell types marks a lung unusual as a whole; a block of rows marks a covariate not in
the model. The shifts, by condition:""")
nb.code("""pl.fit_diagnostics(sh, meta);""")
nb.md("""The PF lungs lie further from their fitted position than the controls in the macrophage, AT2, secretory and venous columns:
the dispersion effect seen above. The strongest influences are those of single control lungs in sparsely measured populations.

The composition, with the rows ordered by center, which is not a fitted covariate:""")
nb.code("""pl.fit_diagnostics(comp, meta, variable="cohort");""")
nb.md("""No block of rows marks a center, and no lung moves a loading by a standard error.""")
nb.md("""The sample distances that remain after the condition and sex are accounted for, colored by covariates not in the model:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition", "sex"])
for col in ["cohort", "smoking", "age"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition", "sex"])""")
nb.md("""The center still structures the residuals: as a grouping term it is not fitted, but the permutations stay within centers.

The shifts and the composition refitted without sex, without the grouping term and with the median UMI count:""")
nb.code("""models = {"current": model.formula, "minus sex": "~ condition + (1 | cohort)", "minus (1 | cohort)": "~ condition + sex",
          "plus median.umi": "~ condition + sex + median.umi + (1 | cohort)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);""")

nb.md("""## Summary

- PF against control, with permutations within centers and adjustment for sex: loss of AT1, AT2 and capillary cells, expansion of the basal,
  `KRT5-KRT17+` and secretory cells, and expression shifts in almost every population.
- The center is balanced between the arms and changes nothing of the result.
- Adjusting for age keeps the strongest changes but makes fewer significant; the common age range gives the same adjusted
  result, and some unadjusted results came from the youngest controls.
- IPF and the other interstitial lung diseases differ at most slightly: two or three cell types in composition at the edge of
  significance, no expression shift.""")
nb.write(f"{out}/natri_cacoa.ipynb")
