# Aging of the blood immune system: age as a continuous variable (OneK1K, Yazar et al. 2022)

Yazar et al. (2022, Science) profiled the PBMCs of about 1,000 healthy donors aged 19-97 by scRNA-seq (OneK1K); the donors were
processed in pools of several donors per library. This notebook uses 200 of the donors, drawn evenly over age and sex, with at
most 800 cells per donor: about 159,000 cells in 22 populations, from 70 pools of one to seven donors. The R version of this
notebook (`onek1k_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a **continuous tested variable**: age, tested as a slope and reported per decade (the age divided by 10; R uses
  `numeric.step = 10`);
- a **grouping term** for the processing pool, `(1 | pool)`: age is compared only among donors processed together;
- how to find what structures the samples when the sample map shows groups that the tested variable does not explain (here:
  the processing pools, through sequencing depth);
- what is lost when age is cut into two groups, and what a pool costs when it is fitted as a factor.


```python
import anndata
import matplotlib.pyplot as plt
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = 4, 999
```

## Initialization

`prepare_onek1k_inputs.R` builds the input from a Harmony-aligned Seurat object of the 200 donors: raw counts in `X`, the donor and
cell type in `obs`, the UMAP and kNN graph in `obsm["X_umap"]` and `obsp["connectivities"]`, and the donor table in
`uns["sample_meta"]` (age, sex, pool and its number, cell numbers, and the median UMI and gene counts per cell of each donor).


```python
adata = anndata.read_h5ad("onek1k_inputs.h5ad")
meta = adata.uns["sample_meta"]
meta["age_decades"] = meta["age"] / 10
meta["sex"] = pd.Categorical(meta["sex"].astype(str), categories=["female", "male"], ordered=True)   # R's level order: the same colors
adata.obs["age"] = adata.obs["sample"].map(meta["age"]).astype(float).to_numpy()
meta.head()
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
      <th>age</th>
      <th>sex</th>
      <th>pool</th>
      <th>n.cells</th>
      <th>n.cells.all</th>
      <th>pool.number</th>
      <th>median.umi</th>
      <th>median.genes</th>
      <th>age_decades</th>
    </tr>
    <tr>
      <th>sample</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>1003_1004</th>
      <td>58</td>
      <td>female</td>
      <td>P13</td>
      <td>800</td>
      <td>1633</td>
      <td>13</td>
      <td>3872.5</td>
      <td>1040.5</td>
      <td>5.8</td>
    </tr>
    <tr>
      <th>101_101</th>
      <td>71</td>
      <td>female</td>
      <td>P41</td>
      <td>800</td>
      <td>1401</td>
      <td>41</td>
      <td>1868.5</td>
      <td>598.0</td>
      <td>7.1</td>
    </tr>
    <tr>
      <th>1027_1028</th>
      <td>70</td>
      <td>female</td>
      <td>P17</td>
      <td>799</td>
      <td>1194</td>
      <td>17</td>
      <td>4148.0</td>
      <td>1199.0</td>
      <td>7.0</td>
    </tr>
    <tr>
      <th>1032_1033</th>
      <td>59</td>
      <td>male</td>
      <td>P17</td>
      <td>799</td>
      <td>1468</td>
      <td>17</td>
      <td>4499.0</td>
      <td>1259.0</td>
      <td>5.9</td>
    </tr>
    <tr>
      <th>1039_1040</th>
      <td>75</td>
      <td>female</td>
      <td>P18</td>
      <td>799</td>
      <td>945</td>
      <td>18</td>
      <td>3210.0</td>
      <td>949.0</td>
      <td>7.5</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.embeddings(adata, ["cell_type", "age"], titles=["cell type", "donor age"]);
```


    
![png](onek1k_cacoa_files/output_4_0.png)
    


Cells of young and old donors overlap in most populations; the naive CD8 T cells come mostly from younger donors.

## The model

### The design

Here we test the dependency on *age*, a continuous variable. Its association with the other columns of the donor table:


```python
covs = ["age", "sex", "n.cells.all", "pool.number", "median.umi", "median.genes"]
pl.design_associations(meta, covariates=covs, test="age");
```


    
![png](onek1k_cacoa_files/output_6_0.png)
    



```python
pl.design_balance(meta, "age", covariates=covs[1:]);
```


    
![png](onek1k_cacoa_files/output_7_0.png)
    


Age is balanced against sex and the cell numbers by the sampling of the donors. It is associated with the pool number: older
donors were processed in earlier pools. The pool number is in turn associated with the sequencing depth. The pool itself (70
levels for 200 donors) enters the model as a grouping term.

### What the covariates explain

The covariate screen tests each column against the between-donor distances of each cell type, alone and next to the others:


```python
screen = tl.screen_covariates(adata, covariates=["age", "sex", "median.umi", "pool.number", "n.cells.all"], sample_meta=meta, seed=1)
pl.covariate_screen(screen);
```


    
![png](onek1k_cacoa_files/output_9_0.png)
    



```python
pl.covariate_summary(screen, mode="marginal");
```


    
![png](onek1k_cacoa_files/output_10_0.png)
    



```python
parts = tl.variance_partition(adata, ["age", "sex", "median.umi"], sample_meta=meta)
pl.variance_partition(parts);
```


    
![png](onek1k_cacoa_files/output_11_0.png)
    


The sample maps place the donors by the distances between their profiles: of the naive CD8 T cells, of all cell types together,
and of the composition.


```python
D8 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="CD8 Naive")
D = tl.sample_space(adata, "expression", sample_meta=meta)
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
fig, axs = plt.subplots(1, 3, figsize=(17, 4.6))
pl.sample_map(D8, meta, color_by="age", shape_by="sex", title="CD8 Naive", ax=axs[0], show=False)
pl.sample_map(D, meta, color_by="age", shape_by="sex", title="expression, all cell types", ax=axs[1], show=False)
pl.sample_map(Dc, meta, color_by="age", shape_by="sex", title="composition", ax=axs[2], show=False)
plt.tight_layout(); plt.show()
```


    
![png](onek1k_cacoa_files/output_13_0.png)
    


On the expression map (middle) the donors fall into two groups, which neither age nor sex explains. Colored by the sequencing
depth and by the pool:


```python
fig, axs = plt.subplots(1, 3, figsize=(17, 4.6))
pl.sample_map(D, meta, color_by="median.umi", shape_by="sex", title="expression, all cell types", ax=axs[0], show=False)
pl.sample_map(D, meta, color_by="pool.number", shape_by="sex", title="expression, all cell types", ax=axs[1], show=False)
pl.sample_map(Dc, meta, color_by="median.umi", shape_by="sex", title="composition", ax=axs[2], show=False)
plt.tight_layout(); plt.show()
```


    
![png](onek1k_cacoa_files/output_15_0.png)
    


The two groups are the processing pools. Donors of the earlier pools (median pool 18) were sequenced deeper, about 3,900 UMIs
per cell, than those of the later pools (median pool 55, about 2,500); the first axis of the expression map follows the depth
(r = -0.76) and the pool number (0.69), not age (-0.11), and only 2 of the 70 pools have donors on both sides. The composition is
not affected. The same structure in one view, every column of the donor table against the distances combined over all cell types
(the pool, with 70 levels, is named explicitly):


```python
sep = tl.screen_covariates(adata, covariates=["age", "sex", "pool", "pool.number", "median.umi", "median.genes", "n.cells.all"],
                           sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
![png](onek1k_cacoa_files/output_17_0.png)
    


The pool and the depth separate the donors most. Because the earlier pools also hold older donors, a difference between pools
could be taken for an age effect; the grouping term `(1 | pool)` prevents this, because the permutation test then exchanges ages
only among donors of the same pool.

### Setting the model

Age is tested per decade, adjusted for sex, with the pool as a grouping term:


```python
model = tl.set_model(adata, "~ age_decades + sex + (1 | pool)", "age_decades", sample_meta=meta)
model
```




    Model: ~ age_decades + sex + (1 | pool)
           grouping term (1 | pool): not fitted; the tested variable is exchanged within its levels; levels that hold one value of it are exchanged as wholes
    Test: slope of age_decades
           adjusted for sex; permutations: block within 95 strata (> 10 million distinct); 173 of 200 samples can change their value; smallest p-value 0.001
    Samples: 200 used.   Issues: 1 note
      note: levels of 'pool' holding one value of the tested variable are exchanged as wholes



## Composition

### Cluster-based

Here we estimate the change of each population's log proportion per decade, relative to the populations that do not change:


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);
```


    
![png](onek1k_cacoa_files/output_21_0.png)
    


Six populations change with age: naive CD8 T cells decline most (1.5-fold per decade), naive CD4 T cells decline, and CD16
monocytes, cytotoxic CD4 T cells, NK cells and effector-memory CD8 T cells expand.


```python
pl.contrast_tree(comp);
```


    
![png](onek1k_cacoa_files/output_23_0.png)
    


The donors' own proportions against their age:


```python
pl.composition_samples(comp, n_top=8, shape_by="sex", sample_meta=meta);
```


    
![png](onek1k_cacoa_files/output_25_0.png)
    


The naive CD8 fraction falls from about 10 % of the cells in the twenties to 1-2 % above 70, with a wide spread at every age.

### Cluster-free

The density map asks the same question without the annotation, in diffusion neighborhoods of the cell graph:


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
![png](onek1k_cacoa_files/output_27_0.png)
    


The map finds a significant loss of density with age in most of the naive CD8 T cells; the other changes are spread over whole
populations.

## Expression shifts

### Cluster-based

Here we estimate, for each cell type, the expression shift per decade (relative to the spread between donors of the same age)
and test it with gsd:


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM)
pl.expression_shifts(sh, gsd=gs);
```


    
![png](onek1k_cacoa_files/output_29_0.png)
    


12 of the 22 populations shift with age, the T and NK populations most; the shifts per decade are small but consistent over
many genes. The genes with the strongest age dependence in the most shifted cell types:


```python
pl.shift_genes(gs);
```


    
![png](onek1k_cacoa_files/output_31_0.png)
    


Do donors become more or less different from each other with age? The dispersion effect, then the naive CD4 T cells in
detail:


```python
pl.expression_shifts(sh, effect="var");
```


    
![png](onek1k_cacoa_files/output_33_0.png)
    



```python
pl.shift_detail(sh, "CD4 Naive", meta);
```


    
![png](onek1k_cacoa_files/output_34_0.png)
    


### Cluster-free

The expression-shift map tests the age effect on the expression of each cell's neighborhood:


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm);
```


    
![png](onek1k_cacoa_files/output_36_0.png)
    


Per cell type, both maps summarized by a group-level permutation test:


```python
pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
```


    
![png](onek1k_cacoa_files/output_38_0.png)
    



    
![png](onek1k_cacoa_files/output_38_1.png)
    


The density changes as a whole in the naive and central-memory T cells (loss) and in the NK, cytotoxic and effector-memory
populations (gain). With age shuffled among the donors (run outside this notebook), the shift map found no significant cells in
one permutation and a fifth to a third of the cells in two others, so a shift map significant over most cells should be
interpreted together with the cell-type test.

## Differential expression and its function

Here we test each gene by pseudobulk limma-voom on the same model; the pool enters as a random intercept. Fold changes are per
decade.


```python
de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["CD4 Naive"].head(10)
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
      <th>Gene</th>
      <th>log2FoldChange</th>
      <th>AveExpr</th>
      <th>stat</th>
      <th>pvalue</th>
      <th>padj</th>
      <th>Z</th>
      <th>Za</th>
      <th>CellFrac</th>
      <th>SampleFrac</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>TSHZ2</td>
      <td>0.128620</td>
      <td>7.318753</td>
      <td>7.746292</td>
      <td>3.792172e-13</td>
      <td>1.461124e-09</td>
      <td>7.262779</td>
      <td>6.048597</td>
      <td>0.373986</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>1</th>
      <td>LEF1-AS1</td>
      <td>-0.165724</td>
      <td>4.114344</td>
      <td>-7.061857</td>
      <td>2.288135e-11</td>
      <td>4.408092e-08</td>
      <td>-6.686345</td>
      <td>-5.473670</td>
      <td>0.055694</td>
      <td>0.994949</td>
    </tr>
    <tr>
      <th>2</th>
      <td>SYNE2</td>
      <td>0.132169</td>
      <td>5.503112</td>
      <td>6.627578</td>
      <td>2.748933e-10</td>
      <td>3.530546e-07</td>
      <td>6.312314</td>
      <td>5.092671</td>
      <td>0.136190</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>3</th>
      <td>ANKRD12</td>
      <td>0.080832</td>
      <td>7.359854</td>
      <td>6.438069</td>
      <td>7.890117e-10</td>
      <td>6.675607e-07</td>
      <td>6.147123</td>
      <td>4.970571</td>
      <td>0.399861</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>4</th>
      <td>AIF1</td>
      <td>-0.118175</td>
      <td>6.748851</td>
      <td>-6.421107</td>
      <td>8.662870e-10</td>
      <td>6.675607e-07</td>
      <td>-6.132280</td>
      <td>-4.970571</td>
      <td>0.273485</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>5</th>
      <td>TNFSF8</td>
      <td>0.158461</td>
      <td>5.116845</td>
      <td>6.359774</td>
      <td>1.212897e-09</td>
      <td>7.788820e-07</td>
      <td>6.078529</td>
      <td>4.940586</td>
      <td>0.110378</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>6</th>
      <td>PYHIN1</td>
      <td>0.175712</td>
      <td>4.286559</td>
      <td>5.940795</td>
      <td>1.142509e-08</td>
      <td>5.532171e-06</td>
      <td>5.708090</td>
      <td>4.543523</td>
      <td>0.062257</td>
      <td>0.984848</td>
    </tr>
    <tr>
      <th>7</th>
      <td>LRRN3</td>
      <td>-0.256779</td>
      <td>4.057752</td>
      <td>-5.939771</td>
      <td>1.148647e-08</td>
      <td>5.532171e-06</td>
      <td>-5.707178</td>
      <td>-4.543523</td>
      <td>0.059165</td>
      <td>0.959596</td>
    </tr>
    <tr>
      <th>8</th>
      <td>USP10</td>
      <td>0.160917</td>
      <td>5.395013</td>
      <td>5.895005</td>
      <td>1.450950e-08</td>
      <td>6.211678e-06</td>
      <td>5.667265</td>
      <td>4.519053</td>
      <td>0.120602</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>9</th>
      <td>NOG</td>
      <td>-0.157319</td>
      <td>4.060618</td>
      <td>-5.410148</td>
      <td>1.686235e-07</td>
      <td>5.935633e-05</td>
      <td>-5.230969</td>
      <td>-4.015355</td>
      <td>0.056546</td>
      <td>0.954545</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.de_counts(de);
```


    
![png](onek1k_cacoa_files/output_41_0.png)
    


The counts follow power: most genes in the naive CD4 and NK cells, none in some populations that shift significantly.


```python
pl.volcano(de, "CD4 Naive");
```


    
![png](onek1k_cacoa_files/output_43_0.png)
    


Gene-set enrichment: GSEA of the GO biological processes on the genes ranked by their signed DE z-score (red: up with age).


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
![png](onek1k_cacoa_files/output_45_0.png)
    


## Alternative models

### Age as a continuous variable or as a median split

A common alternative is to compare age groups. Here we refit the composition and the expression shifts with age split at the
median, keeping sex and the grouping term:


```python
meta["age_group"] = pd.Categorical(["old" if a > meta["age"].median() else "young" for a in meta["age"]], categories=["young", "old"])
model_g = tl.set_model(adata, "~ age_group + sex + (1 | pool)", "age_group", sample_meta=meta)
comp_g = tl.composition(adata, model_g, n_randomizations=N_PERM)
gs_g = tl.expression_shifts(adata, model_g, n_permutations=N_PERM)
```


```python
fig, axs = plt.subplots(1, 2, figsize=(15, 7.5))
pl.composition(comp, ax=axs[0], show=False); axs[0].set_title("~ age + sex + (1 | pool), per decade", loc="left", fontweight="bold")
pl.composition(comp_g, ax=axs[1], show=False); axs[1].set_title("~ age_group + sex + (1 | pool), median split", loc="left", fontweight="bold")
plt.tight_layout(); plt.show()
```


    
![png](onek1k_cacoa_files/output_48_0.png)
    



```python
fig, axs = plt.subplots(1, 2, figsize=(15, 6.5))
pl.expression_shifts(gs, ax=axs[0], show=False); axs[0].set_title("~ age + sex + (1 | pool), per decade", loc="left", fontweight="bold")
pl.expression_shifts(gs_g, ax=axs[1], show=False); axs[1].set_title("~ age_group + sex + (1 | pool), median split", loc="left", fontweight="bold")
plt.tight_layout(); plt.show()
```


    
![png](onek1k_cacoa_files/output_49_0.png)
    


The split loses evidence: 6 against 3 populations in the composition, 12 against 9 in the expression shifts. It discards the
order of the donors within each half, so a donor of 30 and one of 65 count the same. The naive CD8 T cells are the exception in the
expression shifts (significant only with the groups), perhaps because their change is not linear in age.

### The pool as a random or as a fixed effect

For the DE, the pool can also be fitted as a fixed factor (69 parameters for 200 donors) instead of a random intercept:


```python
de_fixed = tl.de_per_cell_type(adata, "~ age_decades + sex + pool", "age_decades", sample_meta=meta, method="limma-voom")
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5))
pl.de_counts(de, ax=axs[0], show=False); axs[0].set_title("~ age + sex + (1 | pool): pool as a random effect", loc="left", fontweight="bold")
pl.de_counts(de_fixed, ax=axs[1], show=False); axs[1].set_title("~ age + sex + pool: pool as a fixed effect", loc="left", fontweight="bold")
plt.tight_layout(); plt.show()
```


    
![png](onek1k_cacoa_files/output_51_0.png)
    


The DE genes of all cell types together:


```python
{name: sum(int((t["padj"] < 0.05).sum()) for t in d.results.values()) for name, d in [("pool random", de), ("pool fixed", de_fixed)]}
```




    {'pool random': 503, 'pool fixed': 35}



Note the different scales: the fixed factor finds 35 genes in all cell types together against 503 with the random intercept. The within-pool correlations are small, so a parameter per
pool costs more degrees of freedom than it removes variation.

## Robustness

How much each donor moves each shift when it is left out, in jackknife standard errors (values beyond 1 would mean that a result
rests on a single donor):


```python
pl.sample_influence(sh, meta);
```


    
![png](onek1k_cacoa_files/output_55_0.png)
    


The fit diagnostics show each donor's residual and influence per cell type. What to look for: a block of donors
systematically off the fit (for instance those of some pools) points to a variable missing from the model; single donors beyond
the thresholds are outliers that may drive the result.


```python
pl.fit_diagnostics(sh, meta);
```


    
![png](onek1k_cacoa_files/output_57_0.png)
    



```python
pl.fit_diagnostics(comp, meta);
```


    
![png](onek1k_cacoa_files/output_58_0.png)
    


The donor distances left once age and sex are removed, colored by variables not included in the model:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["age_decades", "sex"])
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
pl.sample_map(D_res, meta, color_by="median.umi", shape_by="sex", title="residual after the model", adjusted=["age_decades", "sex"], ax=axs[0], show=False)
pl.sample_map(D_res, meta, color_by="pool.number", shape_by="sex", title="residual after the model", adjusted=["age_decades", "sex"], ax=axs[1], show=False)
plt.tight_layout(); plt.show()
```


    
![png](onek1k_cacoa_files/output_60_0.png)
    


The pools, through sequencing depth, remain the main structure of the expression residuals: the grouping term guards the test
of age against them, but does not remove them from the distances.

Here we refit the shifts and the composition without sex, without the grouping term, and with the sequencing depth as a
covariate:


```python
models = {"current": model.formula, "without sex": "~ age_decades + (1 | pool)", "without the pool": "~ age_decades + sex",
          "plus median.umi": "~ age_decades + sex + median.umi + (1 | pool)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](onek1k_cacoa_files/output_62_0.png)
    



```python
csens = tl.check_composition_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);
```


    
![png](onek1k_cacoa_files/output_63_0.png)
    


The composition result does not depend on the model. The T and NK shifts hold as well; adding the sequencing depth changes
only shifts near the significance threshold.

## Summary

- Age, tested per decade with permutations within the processing pools, changes the composition of the blood: fewer naive CD8 and
  CD4 T cells, more cytotoxic and effector-memory T cells, NK cells and CD16 monocytes.
- Most T and NK populations shift in expression with age; the shifts are small per decade but consistent over many genes.
- The donors' expression profiles group by processing pool, through sequencing depth, not by age; the grouping term keeps this
  structure out of the test of age.
- Cutting age into two groups loses evidence; fitting the pool as a factor loses most of the DE genes.
