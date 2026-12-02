"""Writes the Python sle example notebook (sle_cacoa.ipynb): the analyses of the R notebook notebooks/sle/sle_cacoa.Rmd on the
same input (sle_inputs.h5ad, written by notebooks/sle/prepare_sle_inputs.R). Usage: python make_sle.py <inputs.h5ad> <out dir> [n_cores] [n_perm]"""
import sys

from nb import Notebook

inputs, out = sys.argv[1], sys.argv[2]
n_cores = int(sys.argv[3]) if len(sys.argv) > 3 else 16; n_perm = int(sys.argv[4]) if len(sys.argv) > 4 else 999
nb = Notebook()

nb.md("""# Lupus PBMC: SLE against healthy donors, covariates and a processing cohort (Perez et al. 2022)

Perez et al. (2022, Science) profiled peripheral blood mononuclear cells (PBMC) of 162 patients with systemic lupus
erythematosus (SLE) and 99 healthy donors by multiplexed scRNA-seq. The data come from CELLxGENE with the authors' annotation
(11 populations), at most 600 cells per donor: 156,456 cells of 261 donors. The donors were processed in four cohorts (`C1`-`C4`);
the study records their ancestry, sex and age and, for the patients, the disease state at sampling (`flare`, `managed`,
`treated`). The R version of this notebook (`sle_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a large cohort with **covariates and a processing cohort**: age and ancestry adjusted for, the cohort as a grouping term, and
  which results depend on that choice;
- a contrast that **cannot be separated from the processing cohort** (flare against managed disease), and how the model report
  and a check on the healthy donors show it;
- differential expression (limma-voom) and gene-set enrichment (the interferon signature of SLE), next to the expression shifts.""")
nb.code(f"""import anndata
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = {n_cores}, {n_perm}""")

nb.md("""## Initialization

`prepare_sle_inputs.R` builds the input from a Harmony-aligned Seurat object of the data: raw counts in `X`, the sample and cell
type in `obs`, the UMAP and kNN graph of the Harmony embedding in `obsm["X_umap"]` and `obsp["connectivities"]`, and the sample
table in `uns["sample_meta"]` (per donor the condition, disease state, processing cohort, ancestry, sex, age, the number of cells
and the median UMI count per cell).""")
nb.code(f"""adata = anndata.read_h5ad("{inputs}")
meta = adata.uns["sample_meta"]
meta["condition"] = pd.Categorical(meta["condition"], ["Healthy", "SLE"])   # the reference level first, as R
meta["disease_state"] = pd.Categorical(meta["disease_state"], ["healthy", "managed", "flare", "treated"])
adata.obs["condition"] = pd.Categorical(adata.obs["sample"].map(meta["condition"]).astype(str), ["Healthy", "SLE"])
meta.describe(include="all").T[["count", "unique", "top", "mean", "min", "max"]]""")
nb.code("""pd.crosstab(meta["condition"], meta["cohort"])""")
nb.md("""Cohort `C1` holds only healthy donors, and nearly all patients are in `C2` and `C4`. Women are 244 of the 261 donors.""")
nb.code("""pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);""")

nb.md("""## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the two arms:""")
nb.code("""pl.design_associations(meta, test="condition");""")
nb.code("""pl.design_balance(meta, "condition");""")
nb.md("""`disease_state` is defined only for the patients and determines the condition: it is the variable of a second contrast, not a
covariate of this one. The processing cohort is associated with the condition (`C1` holds only healthy donors) and with age and
ancestry: the cohorts differ in whom they recruited.

### What the covariates explain""")
nb.code("""covariates = ["condition", "cohort", "ethnicity", "sex", "age", "median.umi"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, n_permutations=199, seed=1)
pl.covariate_screen(screen);""")
nb.code("""pl.covariate_summary(screen, mode="marginal");""")
nb.md("""The variance partition: the part of each cell type's between-donor variation that only the condition, the cohort, the ancestry
or the age explains, and the shared part.""")
nb.code("""parts = tl.variance_partition(adata, ["condition", "cohort", "ethnicity", "age"], sample_meta=meta)
pl.variance_partition(parts);""")
nb.md("""The processing cohort is associated with the expression of every screened cell type and explains far more of the
between-donor variation than the condition: about 14 % against 3 % in the CD4 T cells, 11 % against 4 % in the classical
monocytes. Ancestry, age and sex explain a percent or two each; the median UMI count per cell differs between the cohorts and is
associated with expression in its own right.""")
nb.md("""Metadata separation: every usable column of the sample table against the expression distances combined over all cell types
(the screen's "all cell types" row, each column alone).""")
nb.code("""sep = tl.screen_covariates(adata, sample_meta=meta, n_permutations=199, seed=1)
pl.metadata_separation(sep);""")
nb.md("""The sample maps place the donors by the distances of their profiles, for all cell types together and for the composition;
color is the cohort, shape the condition.""")
nb.code("""D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="cohort", shape_by="condition", title="all cell types");""")
nb.code("""Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="cohort", shape_by="condition", title="composition");""")
nb.md("""On the expression map the cohort explains 17 % of the distances and the condition 6 %: the donors group by cohort first
(`C1` and `C4` apart from `C2`), and within a cohort by condition. The composition is much less structured by the cohort.""")

nb.md("""### Setting the model

The model adjusts for age and ancestry and treats the cohort as a grouping term: `(1 | cohort)` is not fitted, it restricts the
relabeling of the condition to within cohorts. Sex is left out (17 men) and so is the median UMI count; the sensitivity analysis
adds them.""")
nb.code("""FORMULA = "~ condition + age + ethnicity + (1 | cohort)"
model = tl.set_model(adata, FORMULA, "condition", sample_meta=meta)
model""")
nb.md("""The condition is exchanged within the cohorts, and within each cohort among donors of the same ancestry (9 strata). The 38
healthy donors of `C1` and the 3 African American patients of `C3` keep their label, so 220 of the 261 donors can change their
value. (R's report adds a note that age, a continuous covariate, moves with the relabeled rows: the exchange is approximate.)""")

nb.md("""## Composition

### Cluster-based""")
nb.code("""comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);""")
nb.md("""The classical monocytes and proliferating cells expand in SLE, the non-classical monocytes too; the CD4 T, B and NK cells
contract. The plasmacytoid dendritic cells (`pDC`) point down but do not pass (adjusted p 0.086).""")
nb.code("""pl.contrast_tree(comp);""")
nb.code("""pl.predicted_composition(comp);""")
nb.md("""The donors' own proportions, for the cell types with the smallest p-values:""")
nb.code("""pl.composition_samples(comp, n_top=8);""")
nb.md("""The changes are shifts of broad distributions, not of a few donors.""")

nb.md("""### Cluster-free""")
nb.code("""dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);""")
nb.md("""The density map agrees with the composition: the classical monocytes gain density, most of the CD4 T cells lose it.""")

nb.md("""## Expression shifts

### Cluster-based

The size of each cell type's shift from the distance model, its significance from gsd; the margin counts the genes changed at a
gene-level FDR of 10 %.""")
nb.code("""gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);""")
nb.md("""All seven major populations shift (adjusted p 0.0014), and so do the proliferating cells; the plasmablasts and plasmacytoid
dendritic cells do not (0.3), and they, like the proliferating cells, have too few donors with 10 or more cells for a magnitude.
The classical monocytes and CD4 T cells shift most (0.17), the conventional dendritic cells and NK cells least (0.07).""")
nb.md("""The genes behind the shifts of the cell types that change most:""")
nb.code("""pl.shift_genes(gs);""")
nb.md("""The dispersion effect asks whether the patients differ more from each other than the healthy donors do:""")
nb.code("""pl.expression_shifts(sh, effect="var");""")
nb.md("""They do, in all seven populations, most in the CD4 T cells: beyond the common shift, the patients vary more among
themselves.""")
nb.code("""pl.shift_detail(sh, "cM", meta);""")

nb.md("""### Cluster-free""")
nb.code("""sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm);""")
nb.md("""The shift map calls nearly every cell: the expression change of SLE reaches every population, so the map adds no
localization beyond the cell-type test here.""")
nb.md("""Per cell type, the group test of each map: the density map, then the shift map.""")
nb.code("""pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);""")
nb.md("""The shift summaries are significant for every population. The density summaries largely repeat the composition and differ
from it for the CD8 T cells (density lost, loading not significant) and the NK cells (depleted in the composition, no significant
density change).""")

nb.md("""## Differential expression and its function

Pseudobulk limma-voom on the same model; the grouping term enters as a random intercept per cohort (one within-cohort
correlation per cell type, estimated from its genes).""")
nb.code("""de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["cM"].head(10)""")
nb.code("""pl.de_counts(de);""")
nb.code("""pl.volcano(de, "cM");""")
nb.md("""The classical monocytes have the most DE genes, the conventional dendritic cells the fewest. Most of the top genes of the
classical monocytes are interferon-stimulated (EPSTI1, IFITM3, IRF7, LY6E, ISG15, IFI6, IFI44): the interferon signature known
from SLE blood, a positive control for the analysis.""")
nb.md("""Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type.""")
nb.code("""enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);""")
nb.md("""In every population the leading increased sets are the antiviral and interferon responses, and translation and ribosome
biogenesis go down in all but the conventional dendritic cells. The top increased sets of the classical monocytes:""")
nb.code("""t = enr.results["cM"]
t[t["NES"] > 0].sort_values(["padj", "NES"], ascending=[True, False]).head(15)[["term", "size", "NES", "padj"]]""")

nb.md("""## What the covariates change

The same contrast without covariates and without the grouping term:""")
nb.code("""comp_plain = tl.composition(adata, "~ condition", "condition", sample_meta=meta, n_randomizations=N_PERM)
gs_plain = tl.expression_shifts(adata, "~ condition", "condition", sample_meta=meta, n_permutations=N_PERM)
sh_plain = tl.expression_shifts(adata, "~ condition", "condition", sample_meta=meta, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
for c, title in [(comp_plain, "~ condition"), (comp, FORMULA)]:
    print(title); pl.composition(c)""")
nb.code("""for s, g, title in [(sh_plain, gs_plain, "~ condition"), (sh, gs, FORMULA)]:
    print(title); pl.expression_shifts(s, gsd=g)""")
nb.md("""Without covariates the plasmacytoid dendritic cells are depleted and their expression shifts; with them neither passes. The
other results hold, and the shift magnitudes shrink by 5-20 % with the adjustment.""")
nb.md("""The sensitivity analysis refits the result under alternative adjustment sets: without covariates, without each adjusting
covariate, without the grouping term, with each covariate the screen flags (the median UMI count, sex) and with both (199
relabelings per model).""")
nb.code("""models = {"unadjusted": "~ condition + (1 | cohort)", "current": FORMULA, "minus age": "~ condition + ethnicity + (1 | cohort)",
          "minus ethnicity": "~ condition + age + (1 | cohort)", "minus (1 | cohort)": "~ condition + age + ethnicity",
          "plus median.umi": "~ condition + age + ethnicity + median.umi + (1 | cohort)",
          "plus sex": "~ condition + age + ethnicity + sex + (1 | cohort)",
          "all screened": "~ condition + age + ethnicity + median.umi + sex + (1 | cohort)"}   # R's automatic set (checkSensitivity())
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=199, current=sh, current_gsd=gs)
pl.sensitivity(sens);""")
nb.md("""The seven major populations are significant in all eight models, with magnitudes in a narrow range: for SLE against healthy
donors the cohort changes little, because both conditions are present in three of the four cohorts.""")
nb.code("""csens = tl.check_composition_sensitivity(adata, model, formulas=models, n_permutations=199, current=comp)
pl.sensitivity(csens);""")
nb.md("""Five cell types are significant in all eight models. The pDC depletion is significant only without the grouping term
(`minus (1 | cohort)`) and lies within the band of shuffled labels otherwise; the NK depletion holds in every model except the one
without age; the cDC depletion only without ancestry or without covariates.""")

nb.md("""## Flare against managed disease""")
nb.code("""pd.crosstab(meta["disease_state"], meta["cohort"])""")
nb.md("""All 13 flare samples were processed in cohort `C3`, which holds a single managed patient; the other managed patients are in
`C2` and `C4`. With the cohort as a grouping term, the model report says what is left to relabel:""")
nb.code("""patients = meta.index[meta["disease_state"].isin(["flare", "managed"])]
ad_p = adata[adata.obs["sample"].isin(patients)].copy(); meta_p = meta.loc[patients].copy()
meta_p["disease_state"] = pd.Categorical(meta_p["disease_state"].astype(str), ["managed", "flare"])
tl.set_model(ad_p, "~ disease_state + age + ethnicity + (1 | cohort)", "disease_state: flare vs managed", sample_meta=meta_p)""")
nb.md("""5 of the 159 patients can change their value, there are 5 distinct relabelings, and the smallest attainable p-value is 0.2:
nothing can be tested, and the model report says so before any analysis is run.""")
nb.code("""Dp = tl.sample_space(ad_p, "expression", sample_meta=meta_p)
pl.sample_map(Dp, meta_p, color_by="cohort", shape_by="disease_state", title="patients, all cell types");""")
nb.md("""The flare samples (all in `C3`) lie in one region of the map, next to the managed patients of `C4`: on the map one cannot
tell whether the cohort or the disease state separates them.""")
nb.md("""Without the grouping term the contrast can be tested, but whatever differs between cohort `C3` and the others becomes part of
the flare effect:""")
nb.code("""model_f = tl.set_model(ad_p, "~ disease_state + age + ethnicity", "disease_state: flare vs managed", sample_meta=meta_p)
comp_f = tl.composition(ad_p, model_f, n_randomizations=N_PERM)
gs_f = tl.expression_shifts(ad_p, model_f, n_permutations=N_PERM)
sh_f = tl.expression_shifts(ad_p, model_f, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.composition(comp_f, center="none"); pl.expression_shifts(sh_f, gsd=gs_f);""")
nb.md("""Without the cohort, flare and managed disease differ in the expression of every major population, with larger normalized
shifts (0.13-0.24) than between SLE and healthy donors; in the composition only the conventional dendritic cells are depleted.""")
nb.md("""Whether these differences belong to the flare or to the cohort can be checked on the healthy donors, who have no disease
state: the healthy donors of `C3` against those of the other cohorts, with the same covariates.""")
nb.code("""healthy = meta.index[meta["condition"] == "Healthy"]
ad_h = adata[adata.obs["sample"].isin(healthy)].copy(); meta_h = meta.loc[healthy].copy()
meta_h["cohort.C3"] = pd.Categorical((meta_h["cohort"] == "C3").map({True: "C3", False: "other"}), ["other", "C3"])
model_h = tl.set_model(ad_h, "~ cohort.C3 + age + ethnicity", "cohort.C3: C3 vs other", sample_meta=meta_h)
comp_h = tl.composition(ad_h, model_h, n_randomizations=N_PERM)
gs_h = tl.expression_shifts(ad_h, model_h, n_permutations=N_PERM)
sh_h = tl.expression_shifts(ad_h, model_h, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.composition(comp_h, center="none"); pl.expression_shifts(sh_h, gsd=gs_h);""")
nb.md("""The 7 healthy donors of `C3` differ from the 92 others in the expression of all seven populations, in the T and B cells by
about as much as flare from managed disease (0.17-0.19); their composition does not differ. The expression differences between
flare and managed disease are of the kind the processing cohort alone produces, and these data cannot attribute them to the flare.
Separating the two would need flare and managed samples within the same cohorts.""")

nb.md("""## Robustness

How much each donor moves each shift when it is left out:""")
nb.code("""pl.sample_influence(sh, meta);""")
nb.md("""The fit diagnostics: each donor's residual in each cell type and its influence on the estimate, for the shifts and the
composition.""")
nb.code("""pl.fit_diagnostics(sh, meta);""")
nb.code("""pl.fit_diagnostics(comp, meta);""")
nb.md("""No donor changes a shift or a loading by a standard error.""")
nb.md("""The donor distances left after the model's fixed part (condition, age, ancestry) is removed, colored by what the model leaves
out:""")
nb.code("""D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition", "age", "ethnicity"])
for col in ["cohort", "sex", "disease_state"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition", "age", "ethnicity"])""")

nb.md("""## Summary

- SLE against healthy donors, adjusted for age and ancestry and relabeled within processing cohorts: the classical monocytes and
  proliferating cells expand, the CD4 T, B and NK cells contract, and all seven major populations shift in expression, the
  classical monocytes and CD4 T cells most. The patients are also more heterogeneous than the healthy donors.
- The DE behind the shifts is led by the interferon response in every population; translation and ribosome biogenesis go down.
- The processing cohort is the largest structured source of variation in the expression, but both conditions are present in three
  of the four cohorts, and ignoring it changes little for SLE against healthy donors.
- The model matters for the plasmacytoid dendritic cells: their depletion is significant only when the condition is relabeled
  across cohorts, and their shift only without covariates.
- Flare against managed disease cannot be separated from the processing cohort: with the cohort as a grouping term nothing can be
  tested (5 relabelings), and without it the expression differences are as broad as those the cohort alone produces among healthy
  donors.""")
nb.code("""import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}""")
nb.write(f"{out}/sle_cacoa.ipynb")
