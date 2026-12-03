# Lupus PBMC: SLE against healthy donors, covariates and a processing cohort (Perez et al. 2022)

Perez et al. (2022, Science) profiled peripheral blood mononuclear cells (PBMC) of 162 patients with systemic lupus
erythematosus (SLE) and 99 healthy donors by multiplexed scRNA-seq. The data come from CELLxGENE with the authors' annotation
(11 populations), at most 600 cells per donor: 156,456 cells of 261 donors. The donors were processed in four cohorts (`C1`-`C4`);
the study records their ancestry, sex and age and, for the patients, the disease state at sampling (`flare`, `managed`,
`treated`). The R version of this notebook (`sle_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a large cohort with **covariates and a processing cohort**: every main result is computed without adjustment (`~ condition`)
  and adjusted for age and ancestry with permutations within processing cohorts, side by side;
- a contrast that **cannot be separated from the processing cohort** (flare against managed disease), and how the model report
  and a check on the healthy donors show it;
- differential expression (limma-voom) and gene-set enrichment (the interferon signature of SLE), next to the expression shifts.


```python
import anndata
import matplotlib.pyplot as plt
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = 16, 999
```

## Initialization

`prepare_sle_inputs.R` builds the input from a Harmony-aligned Seurat object of the data: raw counts in `X`, the sample and cell
type in `obs`, the UMAP and kNN graph of the Harmony embedding in `obsm["X_umap"]` and `obsp["connectivities"]`, and the sample
table in `uns["sample_meta"]` (per donor the condition, disease state, processing cohort, ancestry, sex, age, the number of cells
and the median UMI count per cell).


```python
adata = anndata.read_h5ad("sle_inputs.h5ad")
meta = adata.uns["sample_meta"]
meta["condition"] = pd.Categorical(meta["condition"], ["Healthy", "SLE"])   # the reference level first, as R
meta["disease_state"] = pd.Categorical(meta["disease_state"], ["healthy", "managed", "flare", "treated"])
adata.obs["condition"] = pd.Categorical(adata.obs["sample"].map(meta["condition"]).astype(str), ["Healthy", "SLE"])
pd.crosstab(meta["condition"], meta["cohort"])
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th>cohort</th>
      <th>C1</th>
      <th>C2</th>
      <th>C3</th>
      <th>C4</th>
    </tr>
    <tr>
      <th>condition</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Healthy</th>
      <td>38</td>
      <td>12</td>
      <td>7</td>
      <td>42</td>
    </tr>
    <tr>
      <th>SLE</th>
      <td>0</td>
      <td>109</td>
      <td>17</td>
      <td>36</td>
    </tr>
  </tbody>
</table>
</div>



Cohort `C1` holds only healthy donors, and nearly all patients are in `C2` and `C4`. Women are 244 of the 261 donors.


```python
pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);
```


    
![png](sle_cacoa_files/output_5_0.png)
    


## The model

### The design

The associations among the sample-level variables (the tested one framed), and their balance between the two conditions:


```python
pl.design_associations(meta, test="condition");
```


    
![png](sle_cacoa_files/output_7_0.png)
    



```python
pl.design_balance(meta, "condition");
```


    
![png](sle_cacoa_files/output_8_0.png)
    


`disease_state` is defined only for the patients and determines the condition: it is the variable of a second contrast, not a
covariate of this one. The processing cohort is associated with the condition (`C1` holds only healthy donors) and with age and
ancestry: the cohorts differ in whom they recruited.

### What the covariates explain

The covariate screen tests each variable against the between-donor expression distances of every cell type, alone and next to
the others:


```python
covariates = ["condition", "cohort", "ethnicity", "sex", "age", "median.umi"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, n_permutations=199, seed=1)
pl.covariate_screen(screen);
```


    
![png](sle_cacoa_files/output_10_0.png)
    



```python
pl.covariate_summary(screen, mode="marginal");
```


    
![png](sle_cacoa_files/output_11_0.png)
    


The variance partition splits each cell type's between-donor variation into the parts only the condition, the cohort, the
ancestry or the age explains, and the shared part:


```python
parts = tl.variance_partition(adata, ["condition", "cohort", "ethnicity", "age"], sample_meta=meta)
pl.variance_partition(parts);
```


    
![png](sle_cacoa_files/output_13_0.png)
    


The processing cohort is associated with the expression of every screened cell type and explains far more of the
between-donor variation than the condition: about 14 % against 3 % in the CD4 T cells, 11 % against 4 % in the classical
monocytes. Ancestry, age and sex explain a percent or two each; the median UMI count per cell differs between the cohorts and is
associated with expression in its own right.

Metadata separation, every column of the sample table against the expression distances combined over all cell types:


```python
sep = tl.screen_covariates(adata, sample_meta=meta, n_permutations=199, seed=1)
pl.metadata_separation(sep);
```


    
![png](sle_cacoa_files/output_16_0.png)
    


The sample maps place the donors by the distances of their profiles (all cell types, composition); color is the cohort,
shape the condition:


```python
D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="cohort", shape_by="condition", title="all cell types");
```


    
![png](sle_cacoa_files/output_18_0.png)
    



```python
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="cohort", shape_by="condition", title="composition");
```


    
![png](sle_cacoa_files/output_19_0.png)
    


The donors group by cohort first (`C1` and `C4` apart from `C2`; 17 % of the distances) and by condition within a cohort
(6 %). The composition is much less structured by the cohort.

### Two models

Here we compare two models throughout. The **unadjusted** model tests the condition alone. The **adjusted** model adds age and
ancestry as covariates and controls for the processing cohort with the grouping term `(1 | cohort)`: the cohort is not estimated
as an effect, but the condition is permuted only within cohorts, so differences between cohorts cannot pass for a condition
effect. Sex (17 men) and the median UMI count are left out; the sensitivity analysis adds them.


```python
FORMULA = "~ condition + age + ethnicity + (1 | cohort)"
model = tl.set_model(adata, FORMULA, "condition", sample_meta=meta)
plain = tl.set_model(adata, "~ condition", "condition", sample_meta=meta)
model
```




    Model: ~ condition + age + ethnicity + (1 | cohort)
           grouping term (1 | cohort): not fitted; the tested variable is exchanged within its levels
    Test: condition: SLE vs Healthy  (reference 'Healthy': matched a control-like name; to change: test = "condition: Healthy vs SLE")
           adjusted for age, ethnicity; permutations: block within 9 strata (> 10 million distinct); 220 of 261 samples can change their value; smallest p-value 0.001
           shift > 0: SLE samples differ from Healthy samples in a common direction, beyond within-group variability
    Samples: 261 used.   Issues: 2 notes
      note: 'cohort': 1 of 4 levels hold one value of 'condition'; their samples keep it in every relabeling (220 of 261 samples can change their value)
      note: continuous covariate(s) age with grouping variable(s) cohort: the rows of the design are exchanged within the groups (the covariate moves with the tested variable; approximate)



The condition is exchanged within cohorts, and within each cohort among donors of the same ancestry (9 strata). The 38 healthy
donors of `C1` and the 3 African American patients of `C3` keep their label, so 220 of the 261 donors can change their value. Age
is continuous, so the exchange of rows within cohorts is approximate (the note).

## Composition

### Cluster-based

The composition test under both models:


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
comp_plain = tl.composition(adata, plain, n_randomizations=N_PERM)
fig, axs = plt.subplots(1, 2, figsize=(15, 6))
pl.composition(comp_plain, title="unadjusted: ~ condition", ax=axs[0], show=False)
pl.composition(comp, title=f"adjusted: {FORMULA}", ax=axs[1]);
```


    
![png](sle_cacoa_files/output_25_0.png)
    


Both models find the expansion of the classical monocytes and proliferating cells and the loss of CD4 T, B and NK cells. They
differ in the plasmacytoid dendritic cells (`pDC`): depleted without adjustment, not with it. The sensitivity
analysis below traces this to the grouping term.

The adjusted fit in more detail: the contrast tree, the predicted proportions, and the donors' own proportions (shape: sex):


```python
pl.contrast_tree(comp);
```


    
![png](sle_cacoa_files/output_27_0.png)
    



```python
pl.predicted_composition(comp);
```


    
![png](sle_cacoa_files/output_28_0.png)
    



```python
pl.composition_samples(comp, n_top=8, shape_by="sex", sample_meta=meta);
```


    
![png](sle_cacoa_files/output_29_0.png)
    


The changes are shifts of broad distributions, not of a few donors.

### Cluster-free

The density map under both models (adjusted z-scores; outlined: regions called):


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
dm_plain = tl.density_map(adata, plain, n_permutations=N_PERM, n_cores=N_CORES)
fig, axs = plt.subplots(1, 2, figsize=(13, 5.5))
pl.density_map(adata, dm_plain, panels=("z_adj",), ax=[axs[0]], titles=["unadjusted: ~ condition"], show=False)
pl.density_map(adata, dm, panels=("z_adj",), group_key=None, ax=[axs[1]], titles=[f"adjusted: {FORMULA}"]);
```


    
![png](sle_cacoa_files/output_32_0.png)
    


The two models differ most here. Without adjustment the map finds significant changes across the whole embedding: the monocyte
gain and the CD4 T-cell loss, and also lower density in the NK, B and plasmacytoid dendritic cells, higher in the proliferating
cells, and a mix of gains and losses in the CD8 T cells. With adjustment, only the monocyte gain and the CD4 T-cell loss remain.
When the condition is permuted across cohorts, the cohorts' different compositions are attributed to the condition; when it is
permuted within cohorts, they are not.

## Expression shifts

### Cluster-based

The expression shifts under both models (size from the distance model, significance from gsd):


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
gs_plain = tl.expression_shifts(adata, plain, n_permutations=N_PERM)
sh_plain = tl.expression_shifts(adata, plain, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
fig, axs = plt.subplots(1, 2, figsize=(15, 6))
pl.expression_shifts(sh_plain, gsd=gs_plain, show_genes=False, title="unadjusted: ~ condition", ax=axs[0], show=False)
pl.expression_shifts(sh, gsd=gs, show_genes=False, title=f"adjusted: {FORMULA}", ax=axs[1]);
```


    
![png](sle_cacoa_files/output_35_0.png)
    


All seven major populations shift under both models, the classical monocytes and CD4 T cells most, the conventional dendritic
cells and NK cells least. The adjustment shrinks the magnitudes somewhat. The plasmacytoid dendritic cells shift only without
adjustment, from a handful of donors with enough cells.

The genes behind the shifts of the cell types that change most:


```python
pl.shift_genes(gs);
```


    
![png](sle_cacoa_files/output_38_0.png)
    


The dispersion effect asks whether the patients differ more from each other than the healthy donors do:


```python
pl.expression_shifts(sh, effect="var");
```


    
![png](sle_cacoa_files/output_40_0.png)
    


They do, in all seven populations, most in the CD4 T cells. The classical monocytes in detail:


```python
pl.shift_detail(sh, "cM", meta);
```


    
![png](sle_cacoa_files/output_42_0.png)
    


### Cluster-free

The expression-shift map under both models (adjusted z-scores):


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
sm_plain = tl.shift_map(adata, plain, n_permutations=N_PERM, n_cores=N_CORES)
fig, axs = plt.subplots(1, 2, figsize=(13, 5.5))
pl.shift_map(adata, sm_plain, panels=("z_adj",), ax=[axs[0]], titles=["unadjusted: ~ condition"], show=False)
pl.shift_map(adata, sm, panels=("z_adj",), group_key=None, ax=[axs[1]], titles=[f"adjusted: {FORMULA}"]);
```


    
![png](sle_cacoa_files/output_44_0.png)
    


The shift map finds significant changes in nearly every cell under both models: the expression change of SLE reaches every
population, with or without adjustment.

Per cell type, a group-level test of each map (adjusted model): the density map, then the shift map.


```python
pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
```


    
![png](sle_cacoa_files/output_47_0.png)
    



    
![png](sle_cacoa_files/output_47_1.png)
    


The shift summaries are significant for every population. The density summaries largely repeat the composition and differ
from it for the CD8 T cells (density lost, loading not significant) and the NK cells (depleted in the composition, no significant
density change).

## Which results depend on the model

The sensitivity analysis refits the result under alternative adjustment sets: without covariates, without each adjusting
covariate, without the grouping term, with each covariate the screen flags (the median UMI count, sex) and with both (199
permutations per model).


```python
models = {"unadjusted": "~ condition + (1 | cohort)", "current": FORMULA, "minus age": "~ condition + ethnicity + (1 | cohort)",
          "minus ethnicity": "~ condition + age + (1 | cohort)", "minus (1 | cohort)": "~ condition + age + ethnicity",
          "plus median.umi": "~ condition + age + ethnicity + median.umi + (1 | cohort)",
          "plus sex": "~ condition + age + ethnicity + sex + (1 | cohort)",
          "all screened": "~ condition + age + ethnicity + median.umi + sex + (1 | cohort)"}   # R's automatic set (checkSensitivity())
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=199, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](sle_cacoa_files/output_51_0.png)
    


The seven major populations are significant in all eight models, with magnitudes in a narrow range: both conditions are
present in three of the four cohorts, so the cohort changes little for SLE against healthy donors. The same for the composition:


```python
csens = tl.check_composition_sensitivity(adata, model, formulas=models, n_permutations=199, current=comp)
pl.sensitivity(csens);
```


    
![png](sle_cacoa_files/output_53_0.png)
    


Five cell types are significant in all eight models. The pDC depletion is significant only without the grouping term (`minus (1
| cohort)`, as in the unadjusted model): it arises only when the condition is permuted across cohorts; the NK depletion holds in
every model except the one without age; the cDC depletion only without ancestry or without covariates.

## Differential expression and its function

Pseudobulk limma-voom on the same model; the grouping term enters as a random intercept per cohort (one within-cohort
correlation per cell type, estimated from its genes).


```python
de = tl.de_per_cell_type(adata, model, method="limma-voom")
pl.de_counts(de);
```


    
![png](sle_cacoa_files/output_56_0.png)
    



```python
pl.volcano(de, "cM");
```


    
![png](sle_cacoa_files/output_57_0.png)
    


The classical monocytes have the most DE genes, the conventional dendritic cells the fewest. Most of the top genes of the
classical monocytes are interferon-stimulated (EPSTI1, IFITM3, IRF7, LY6E, ISG15, IFI6, IFI44): the interferon signature known
from SLE blood, a positive control for the analysis.

Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type.


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
![png](sle_cacoa_files/output_60_0.png)
    


In every population the leading increased sets are the antiviral and interferon responses, and translation and ribosome
biogenesis go down in all but the conventional dendritic cells. The top increased sets of the classical monocytes:


```python
t = enr.results["cM"]
t[t["NES"] > 0].sort_values(["padj", "NES"], ascending=[True, False]).head(15)[["term", "size", "NES", "padj"]]
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>term</th>
      <th>size</th>
      <th>NES</th>
      <th>padj</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>86</th>
      <td>GOBP_INTERFERON_MEDIATED_SIGNALING_PATHWAY</td>
      <td>49</td>
      <td>2.397037</td>
      <td>0.000095</td>
    </tr>
    <tr>
      <th>138</th>
      <td>GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION</td>
      <td>63</td>
      <td>2.408688</td>
      <td>0.000104</td>
    </tr>
    <tr>
      <th>80</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_INNATE_IMMUNE_RESP...</td>
      <td>40</td>
      <td>2.441659</td>
      <td>0.000116</td>
    </tr>
    <tr>
      <th>125</th>
      <td>GOBP_REGULATION_OF_VIRAL_PROCESS</td>
      <td>79</td>
      <td>2.448280</td>
      <td>0.000130</td>
    </tr>
    <tr>
      <th>107</th>
      <td>GOBP_REGULATION_OF_VIRAL_GENOME_REPLICATION</td>
      <td>47</td>
      <td>2.466821</td>
      <td>0.000149</td>
    </tr>
    <tr>
      <th>116</th>
      <td>GOBP_RESPONSE_TO_TYPE_I_INTERFERON</td>
      <td>43</td>
      <td>2.477407</td>
      <td>0.000174</td>
    </tr>
    <tr>
      <th>139</th>
      <td>GOBP_RESPONSE_TO_TYPE_II_INTERFERON</td>
      <td>62</td>
      <td>2.556266</td>
      <td>0.000209</td>
    </tr>
    <tr>
      <th>102</th>
      <td>GOBP_RESPONSE_TO_VIRUS</td>
      <td>166</td>
      <td>2.632296</td>
      <td>0.000261</td>
    </tr>
    <tr>
      <th>97</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_VIRAL_PROCESS</td>
      <td>44</td>
      <td>2.738708</td>
      <td>0.000348</td>
    </tr>
    <tr>
      <th>164</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_VIRAL_GENOME_REPLI...</td>
      <td>31</td>
      <td>2.766837</td>
      <td>0.000521</td>
    </tr>
    <tr>
      <th>91</th>
      <td>GOBP_DEFENSE_RESPONSE_TO_VIRUS</td>
      <td>124</td>
      <td>2.795738</td>
      <td>0.001043</td>
    </tr>
    <tr>
      <th>130</th>
      <td>GOBP_INNATE_IMMUNE_RESPONSE</td>
      <td>364</td>
      <td>2.308816</td>
      <td>0.011026</td>
    </tr>
    <tr>
      <th>87</th>
      <td>GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PE...</td>
      <td>39</td>
      <td>2.318685</td>
      <td>0.011874</td>
    </tr>
    <tr>
      <th>169</th>
      <td>GOBP_RESPONSE_TO_INTERFERON_BETA</td>
      <td>21</td>
      <td>2.323232</td>
      <td>0.012864</td>
    </tr>
    <tr>
      <th>88</th>
      <td>GOBP_CELLULAR_RESPONSE_TO_TYPE_II_INTERFERON</td>
      <td>49</td>
      <td>2.271288</td>
      <td>0.021555</td>
    </tr>
  </tbody>
</table>
</div>



## Flare against managed disease


```python
pd.crosstab(meta["disease_state"], meta["cohort"])
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th>cohort</th>
      <th>C1</th>
      <th>C2</th>
      <th>C3</th>
      <th>C4</th>
    </tr>
    <tr>
      <th>disease_state</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>healthy</th>
      <td>38</td>
      <td>12</td>
      <td>7</td>
      <td>42</td>
    </tr>
    <tr>
      <th>managed</th>
      <td>0</td>
      <td>109</td>
      <td>1</td>
      <td>36</td>
    </tr>
    <tr>
      <th>flare</th>
      <td>0</td>
      <td>0</td>
      <td>13</td>
      <td>0</td>
    </tr>
    <tr>
      <th>treated</th>
      <td>0</td>
      <td>0</td>
      <td>3</td>
      <td>0</td>
    </tr>
  </tbody>
</table>
</div>



All 13 flare samples were processed in cohort `C3`, which holds a single managed patient; the other managed patients are in
`C2` and `C4`. Here we set the contrast with the cohort as a grouping term and read the model report:


```python
patients = meta.index[meta["disease_state"].isin(["flare", "managed"])]
ad_p = adata[adata.obs["sample"].isin(patients)].copy(); meta_p = meta.loc[patients].copy()
meta_p["disease_state"] = pd.Categorical(meta_p["disease_state"].astype(str), ["managed", "flare"])
tl.set_model(ad_p, "~ disease_state + age + ethnicity + (1 | cohort)", "disease_state: flare vs managed", sample_meta=meta_p)
```




    Model: ~ disease_state + age + ethnicity + (1 | cohort)
           grouping term (1 | cohort): not fitted; the tested variable is exchanged within its levels
    Test: disease_state: flare vs managed  (reference 'managed': given)
           adjusted for age, ethnicity; permutations: block within 8 strata (5 distinct); 5 of 159 samples can change their value; smallest p-value 0.2
           shift > 0: flare samples differ from managed samples in a common direction, beyond within-group variability
    Samples: 159 used.   Issues: 2 warnings, 2 notes
      warning: only 5 distinct permutations; the smallest attainable p-value is 0.2 -> fewer strata (grouping terms), or more samples
      note: 'cohort': 2 of 3 levels hold one value of 'disease_state'; their samples keep it in every relabeling (5 of 159 samples can change their value)
      note: continuous covariate(s) age with grouping variable(s) cohort: the rows of the design are exchanged within the groups (the covariate moves with the tested variable; approximate)
      warning: test 'disease_state': 88 of 146 'managed' samples have 'age' outside the range of 'flare' (22-40): adjusted for 'age', the disease_state effect there rests on a fitted trend of 'age' beyond the values observed in 'flare' -> compare with the samples in the common range of 'age'



5 of the 159 patients can change their value, there are 5 distinct permutations, and the smallest attainable p-value is 0.2:
nothing can be tested, and the model report says so before any analysis is run.


```python
Dp = tl.sample_space(ad_p, "expression", sample_meta=meta_p)
pl.sample_map(Dp, meta_p, color_by="cohort", shape_by="disease_state", title="patients, all cell types");
```


    
![png](sle_cacoa_files/output_68_0.png)
    


The flare samples (all in `C3`) lie in one region of the map, next to the managed patients of `C4`: on the map one cannot
tell whether the cohort or the disease state separates them.

Without the grouping term the contrast can be tested, but whatever differs between cohort `C3` and the others becomes part of
the flare effect. The composition and the shifts of that model:


```python
model_f = tl.set_model(ad_p, "~ disease_state + age + ethnicity", "disease_state: flare vs managed", sample_meta=meta_p)
comp_f = tl.composition(ad_p, model_f, n_randomizations=N_PERM)
gs_f = tl.expression_shifts(ad_p, model_f, n_permutations=N_PERM)
sh_f = tl.expression_shifts(ad_p, model_f, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.composition(comp_f, center="none"); pl.expression_shifts(sh_f, gsd=gs_f);
```


    
![png](sle_cacoa_files/output_71_0.png)
    



    
![png](sle_cacoa_files/output_71_1.png)
    


Without the cohort, flare and managed disease differ in the expression of every major population, with larger normalized
shifts (0.13-0.24) than between SLE and healthy donors; in the composition only the conventional dendritic cells are depleted.

The healthy donors, who have no disease state, show what the cohort alone does. Here we compare the healthy donors of `C3`
with those of the other cohorts, with the same covariates:


```python
healthy = meta.index[meta["condition"] == "Healthy"]
ad_h = adata[adata.obs["sample"].isin(healthy)].copy(); meta_h = meta.loc[healthy].copy()
meta_h["cohort.C3"] = pd.Categorical((meta_h["cohort"] == "C3").map({True: "C3", False: "other"}), ["other", "C3"])
model_h = tl.set_model(ad_h, "~ cohort.C3 + age + ethnicity", "cohort.C3: C3 vs other", sample_meta=meta_h)
comp_h = tl.composition(ad_h, model_h, n_randomizations=N_PERM)
gs_h = tl.expression_shifts(ad_h, model_h, n_permutations=N_PERM)
sh_h = tl.expression_shifts(ad_h, model_h, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.composition(comp_h, center="none"); pl.expression_shifts(sh_h, gsd=gs_h);
```


    
![png](sle_cacoa_files/output_74_0.png)
    



    
![png](sle_cacoa_files/output_74_1.png)
    


The 7 healthy donors of `C3` differ from the 92 others in the expression of all seven populations, in the T and B cells by
about as much as flare from managed disease (0.17-0.19); their composition does not differ. The expression differences between
flare and managed disease are of the kind the processing cohort alone produces, and these data cannot attribute them to the flare.
Separating the two would need flare and managed samples within the same cohorts.

## Robustness

How much each donor moves each shift when it is left out:


```python
pl.sample_influence(sh, meta);
```


    
![png](sle_cacoa_files/output_77_0.png)
    


The fit diagnostics place each donor relative to the model's fit (left: for the shifts, the distance of its profile from its
fitted position relative to a typical donor, log2; right: its influence on the estimate). What to look for: donors of one group
systematically above zero are more dispersed than the model's typical donor, below zero more homogeneous. A difference by
condition is the dispersion effect seen above; a difference by a variable outside the model points to structure the model does
not explain. Rows are ordered by the condition:


```python
pl.fit_diagnostics(sh, meta);
```


    
![png](sle_cacoa_files/output_79_0.png)
    


The patients (red bar) sit above zero and the healthy donors (blue bar) below in most cell types, most clearly in the CD4 and CD8
T cells and the classical monocytes: the patients are more dispersed, which is the dispersion effect found above. No donor
changes a shift by a standard error (right).

For the composition, the studentized residual of each cell type's log ratio; values beyond 3 mark donors whose proportion the
model does not anticipate:


```python
pl.fit_diagnostics(comp, meta);
```


    
![png](sle_cacoa_files/output_82_0.png)
    


No donor changes a loading by a standard error.

The donor distances left after the model's fixed part (condition, age, ancestry) is removed, colored by variables not included
in the model:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition", "age", "ethnicity"])
for col in ["cohort", "sex", "disease_state"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition", "age", "ethnicity"])
```


    
![png](sle_cacoa_files/output_85_0.png)
    



    
![png](sle_cacoa_files/output_85_1.png)
    



    
![png](sle_cacoa_files/output_85_2.png)
    


## Summary

- SLE against healthy donors: the classical monocytes and proliferating cells expand, the CD4 T, B and NK cells contract, and all
  seven major populations shift in expression, the classical monocytes and CD4 T cells most. The patients are also more
  heterogeneous than the healthy donors.
- The unadjusted and the adjusted model agree on all of this. They differ in the plasmacytoid dendritic cells, whose depletion and
  shift appear only when the condition is permuted across processing cohorts.
- The DE behind the shifts is led by the interferon response in every population; translation and ribosome biogenesis go down.
- The processing cohort is the largest structured source of variation in the expression, but both conditions are present in three
  of the four cohorts, so it changes little for SLE against healthy donors.
- Flare against managed disease cannot be separated from the processing cohort: with the cohort as a grouping term nothing can be
  tested (5 permutations), and without it the expression differences are as broad as those the cohort alone produces among healthy
  donors.
