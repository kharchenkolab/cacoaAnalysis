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

- a **grouping term** for a balanced center: `(1 | cohort)` restricts the relabelings to lungs of the same center;
- a covariate with **missing values** (sex): the model uses the lungs where it is recorded;
- a covariate strongly associated with the condition that can still be adjusted for (age), checked on the common age range;
- a comparison **within the patients** (IPF against the other interstitial lung diseases) with the controls kept in the model;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.""")
nb.code(f"""import anndata
import pandas as pd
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
nb.code("""meta.describe(include="all").T""")
nb.code("""pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);""")

nb.md("""## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the two arms:""")
nb.code("""pl.design_associations(meta, test="condition");""")
nb.code("""pl.design_balance(meta, "condition");""")
nb.md("""The subtype refines the condition and cannot be a covariate of this contrast. Age is strongly associated with the condition;
the two centers have nearly the same share of PF lungs.

### What the covariates explain""")
nb.code("""covariates = ["condition", "cohort", "sex", "age", "smoking", "ethnicity", "n.cells", "median.umi"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);""")
nb.code("""pl.covariate_summary(screen, mode="marginal");""")
nb.code("""parts = tl.variance_partition(adata, ["condition", "cohort", "sex", "age"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.md("""The sample maps: the lungs in two dimensions (MDS of their distances), for the AT2 cells, all cell types together and the
composition.""")
nb.code("""D_at2 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="AT2")
pl.sample_map(D_at2, meta, color_by="cohort", shape_by="condition", title="AT2");""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="age", shape_by="condition", title="all cell types");""")
nb.code("""Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="cohort", shape_by="condition", title="composition");""")
nb.md("""Metadata separation: every usable column of the sample table against the expression distances combined over all cell types.""")
nb.code("""sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);""")

nb.md("""### Setting the model

The center as a grouping term (the condition is relabeled within centers) and sex as a covariate, which drops the lungs without
it.""")
nb.code("""model = tl.set_model(adata, "~ condition + sex + (1 | cohort)", "condition", sample_meta=meta)
model""")
nb.md("""The model uses the 103 lungs with a recorded sex (8 are dropped); the relabelings exchange the condition within the four
strata of center and sex.""")

nb.md("""## Composition

### Cluster-based""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);""")
nb.code("""pl.contrast_tree(comp);""")
nb.code("""pl.predicted_composition(comp);""")
nb.md("""The lungs' own proportions of the cell types that change most:""")
nb.code("""pl.composition_samples(comp, n_top=8);""")
nb.md("""Thirteen cell types change: the AT1 and AT2 cells are lost (about -3 log2 units), the capillary, lymphatic and arteriole
endothelium and the monocytes decline, and the basal, secretory and `KRT5-KRT17+` cells expand, with smaller expansions of the
activated myofibroblasts, mesothelial, ciliated and dendritic cells.""")

nb.md("""### Cluster-free

The density map in diffusion neighborhoods of the cell graph: the density change (log2 fold change), its z-score against the pooled
null and the adjusted z-score.""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
print(dm)""")

nb.md("""## Expression shifts

### Cluster-based

The size of each cell type's shift from the distance model, its significance from gsd; the margin counts the genes changed at a
gene-level FDR of 10 %.""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);""")
nb.md("""22 of the 25 tested populations shift; the venous endothelial cells, macrophages and AT2 cells most. The pericyte, basal and
`PLIN2+ FB` estimates are wide: few control lungs have enough of these cells.""")
nb.md("""The genes behind the shifts of the cell types that change most:""")
nb.code("""pl.shift_genes(gs);""")
nb.md("""The dispersion change (`effect="var"`) and one cell type in detail:""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.code("""pl.shift_detail(sh, "AT2", meta);""")

nb.md("""### Cluster-free""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm);
print(sm)""")
nb.md("""Per cell type, the group test of each map: the density map, then the shift map.""")
nb.code("""pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);""")

nb.md("""## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted; its counts follow the statistical power,
which is why the shift plot shows them only as a margin. Pseudobulk limma-voom on the same model; the grouping term enters as a
random intercept per center.""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["AT2"].head(10)""")
nb.code("""pl.de_counts(de);""")
nb.code("""pl.volcano(de, "AT2");""")
nb.md("""Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type (red: up in PF).""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")
nb.code("""enr.results["AT2"].sort_values(["padj", "NES"], ascending=[True, False]).head(15)[["term", "size", "NES", "padj"]]""")

nb.md("""## Adding age

The controls are younger than the patients. Four models on the lungs with a recorded sex and age: without and with age on all of
them, and without and with age on the lungs at least as old as the youngest PF lung (the common age range).""")
nb.code("""meta.groupby("condition")["age"].describe()""")
nb.code("""complete = meta.index[meta["age"].notna() & meta["sex"].notna()]
common = complete[meta.loc[complete, "age"] >= meta.loc[meta["condition"] == "PF", "age"].min()]
ranges = {"all": complete, "common": common}
{k: len(v) for k, v in ranges.items()}""")
nb.code("""fits = {}
for r, samples in ranges.items():
    ad_r = adata[adata.obs["sample"].isin(samples)].copy(); meta_r = meta.loc[samples]
    for with_age in (False, True):
        f = "~ condition + sex + age + (1 | cohort)" if with_age else "~ condition + sex + (1 | cohort)"
        m = tl.set_model(ad_r, f, "condition", sample_meta=meta_r)
        fits[r + (".age" if with_age else "")] = (tl.composition(ad_r, m, n_randomizations=N_PERM),
                                                  tl.expression_shifts(ad_r, m, n_permutations=N_PERM))""")
nb.md("""The composition loadings (log2), their adjusted p-values and the number of significant cell types in the four models:""")
nb.code("""import numpy as np
L = pd.DataFrame({k: c.table()["loading"] / np.log(2) for k, (c, _) in fits.items()})
P = pd.DataFrame({k: c.table()["padj"] for k, (c, _) in fits.items()})
pd.concat({"loading": L.round(2), "padj": P.round(3)}, axis=1).sort_values(("padj", "all"))""")
nb.code("""(P < 0.05).sum()""")
nb.md("""The expression shifts in the four models: gsd's standardized magnitude (`estimate.norm` of the gsd result, on another scale
than the distance model's normalized shift of the R table) and its adjusted p-value:""")
nb.code("""Q = pd.DataFrame({k: s.results.set_index("celltype")["padj"] for k, (_, s) in fits.items()})
S = pd.DataFrame({k: s.results.set_index("celltype")["estimate.norm"] for k, (_, s) in fits.items()})
pd.concat({"shift": S.round(2), "padj": Q.round(3)}, axis=1).sort_values(("padj", "all"))""")
nb.code("""(Q < 0.05).sum()""")
nb.md("""Adding age on all lungs keeps the strongest changes (AT1, AT2, basal and `KRT5-KRT17+` cells) but makes most of the other
composition changes non-significant, and the significant expression shifts drop from about 20 to 16 populations. On the common
age range the adjusted result is the same, so it does not rest on the youngest controls. The T-cell loading (-0.13 on all lungs
without age, about +0.7 in the three other models) and the T-cell and lymphatic shifts (significant only on all lungs without
age) came from the young controls. (Borderline cell types, such as the arterioles, can fall on either side of 0.05 in R and
Python: their relabeling p-values are close to the threshold.)""")

nb.md("""### Age among the controls

The age effect among the controls alone (per decade), and what it would predict for the age difference between the groups:""")
nb.code("""controls = complete[meta.loc[complete, "condition"] == "Control"]
ad_c = adata[adata.obs["sample"].isin(controls)].copy()
comp_age = tl.composition(ad_c, "~ age + sex + (1 | cohort)", "age", sample_meta=meta.loc[controls], n_randomizations=N_PERM)
gap = meta.loc[complete].groupby("condition")["age"].mean().diff().iloc[-1] / 10   # PF minus control, in decades
t = comp_age.table(); per_decade = 10 * t["loading"] / np.log(2)
pd.DataFrame({"per_decade": per_decade, "padj": t["padj"], "predicted_from_age_gap": per_decade * gap,
              "PF_without_age": L["all"], "PF_with_age": L["all.age"]}).round(3).sort_values("padj")""")
nb.md("""No cell type changes significantly with age among the 37 controls alone, but the trends point the way the adjustment moves
the PF loadings: the T cells decline by 0.37 log2 units per decade, which over the 17-year age difference predicts -0.62, and
the adjustment moves their PF loading from -0.13 to +0.78.""")

nb.md("""## IPF against the other interstitial lung diseases

The controls stay in the model as a third level of the subtype, but only the PF lungs change their label.""")
nb.code("""model_sub = tl.set_model(adata, "~ subtype + sex + (1 | cohort)", "subtype: IPF vs Other_ILD", sample_meta=meta)
comp_sub = tl.composition(adata, model_sub, n_randomizations=N_PERM)
pl.composition(comp_sub);""")
nb.code("""gs_sub = tl.expression_shifts(adata, model_sub, n_permutations=N_PERM)
sh_sub = tl.expression_shifts(adata, model_sub, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh_sub, gsd=gs_sub);""")
nb.md("""At most small differences: the PNEC cells are higher and the AT1 cells lower in IPF (adjusted p about 0.03-0.04; the
myeloid cells are at the threshold), and no population shifts in expression.""")

nb.md("""## Robustness

How much each lung moves each shift when it is left out:""")
nb.code("""pl.sample_influence(sh, meta);""")
nb.md("""The fit diagnostics: each lung's residual in each cell type and its influence on the estimate, for the shifts and the
composition.""")
nb.code("""pl.fit_diagnostics(sh, meta);""")
nb.code("""pl.fit_diagnostics(comp, meta);""")
nb.md("""The sample distances left after the condition and sex are removed, colored by covariates the model leaves out:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition", "sex"])
for col in ["cohort", "smoking", "age"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition", "sex"])""")
nb.md("""The shifts refitted without sex, without the grouping term and with the median UMI count:""")
nb.code("""models = {"current": model.formula, "minus sex": "~ condition + (1 | cohort)", "minus (1 | cohort)": "~ condition + sex",
          "plus median.umi": "~ condition + sex + median.umi + (1 | cohort)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);""")

nb.md("""## Summary

- PF against control, relabeled within centers and adjusted for sex: loss of AT1, AT2 and capillary cells, expansion of the basal,
  `KRT5-KRT17+` and secretory cells, and expression shifts in almost every population.
- The center is balanced between the arms and changes nothing of the result.
- Age is strongly associated with the disease; adjusting for it keeps the strongest changes, and the common age range gives the
  same adjusted result.
- IPF and the other interstitial lung diseases differ at most slightly: two or three cell types in composition at the edge of
  significance, no expression shift.""")
nb.code("""import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}""")
nb.write(f"{out}/natri_cacoa.ipynb")
