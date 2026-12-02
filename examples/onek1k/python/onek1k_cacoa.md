# Aging of the blood immune system: age as a continuous variable (OneK1K, Yazar et al. 2022)

Yazar et al. (2022, Science) profiled the PBMCs of about 1,000 healthy donors aged 19-97 by scRNA-seq (OneK1K); the donors were
processed in pools of several donors per library. This notebook uses 200 of the donors, drawn evenly over age and sex, with at
most 800 cells per donor: about 159,000 cells in 22 populations, from 70 pools of one to seven donors. The R version of this
notebook (`onek1k_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a **continuous tested variable**: age, tested as a slope and reported per decade (the age divided by 10; R uses
  `numeric.step = 10`);
- a **grouping term** for the processing pool, `(1 | pool)`: age is compared only among donors processed together;
- what is lost when the age is cut into two groups, and what a pool costs when it is fitted as a factor;
- a large cohort with small effects.


```python
import anndata
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = 16, 999
```

## Initialization

`prepare_onek1k_inputs.R` builds the input from a Harmony-aligned Seurat object of the 200 donors: raw counts in `X`, the donor and
cell type in `obs`, the UMAP and kNN graph in `obsm["X_umap"]` and `obsp["connectivities"]`, and the donor table in
`uns["sample_meta"]`. The tested variable is the age in decades.


```python
adata = anndata.read_h5ad("onek1k_inputs.h5ad")
meta = adata.uns["sample_meta"]
meta["age_decades"] = meta["age"] / 10
meta["sex"] = pd.Categorical(meta["sex"].astype(str), categories=["female", "male"], ordered=True)   # R's level order: the same colors
adata.obs["age"] = adata.obs["sample"].map(meta["age"]).astype(float).to_numpy()
adata
```




    AnnData object with n_obs × n_vars = 158866 × 21603
        obs: 'sample', 'cell_type', 'age'
        uns: 'sample_meta', 'source'
        obsm: 'X_umap'
        obsp: 'connectivities'
        layers: None (.X)




```python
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
      <td>7.5</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.embeddings(adata, ["cell_type", "age"], titles=["cell type", "age"]);
```


    
![png](onek1k_cacoa_files/output_5_0.png)
    


## The model

### The design


```python
pl.design_associations(meta, covariates=["age", "sex", "n.cells", "n.cells.all"], test="age");
```


    
![png](onek1k_cacoa_files/output_7_0.png)
    



```python
pl.design_balance(meta, "age", covariates=["sex", "n.cells", "n.cells.all"]);
```


    
![png](onek1k_cacoa_files/output_8_0.png)
    


Age and sex are not associated (the donors were drawn evenly over both), nor are the cell numbers. The pool has 70 levels for
200 donors; it enters the model as a grouping term.

### What the covariates explain


```python
screen = tl.screen_covariates(adata, covariates=["age", "sex", "n.cells", "n.cells.all"], sample_meta=meta, seed=1)
pl.covariate_screen(screen);
```


    
![png](onek1k_cacoa_files/output_10_0.png)
    



```python
pl.covariate_summary(screen, mode="marginal");
```


    
![png](onek1k_cacoa_files/output_11_0.png)
    



```python
parts = tl.variance_partition(adata, ["age", "sex"], sample_meta=meta)
pl.variance_partition(parts);
```


    
![png](onek1k_cacoa_files/output_12_0.png)
    


The sample maps: the donors in two dimensions, for the naive CD8 T cells, all cell types together and the composition.


```python
D8 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="CD8 Naive")
pl.sample_map(D8, meta, color_by="age", shape_by="sex", title="CD8 Naive");
```


    
![png](onek1k_cacoa_files/output_14_0.png)
    



```python
D = tl.sample_space(adata, "expression", sample_meta=meta)
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(D, meta, color_by="age", shape_by="sex", title="all cell types")
pl.sample_map(Dc, meta, color_by="age", shape_by="sex", title="composition");
```


    
![png](onek1k_cacoa_files/output_15_0.png)
    



    
![png](onek1k_cacoa_files/output_15_1.png)
    


Metadata separation: each column of the donor table against the expression distances combined over all cell types. The pool,
with 70 levels, is named explicitly (a screen leaves such columns out by default).


```python
sep = tl.screen_covariates(adata, covariates=["age", "sex", "pool", "pool.number", "n.cells", "n.cells.all"], sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
![png](onek1k_cacoa_files/output_17_0.png)
    


### Setting the model

Age (in decades) is the tested variable, adjusted for sex, with the pool as a grouping term: the ages are exchanged only among
donors of the same pool.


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

The change of each population's log proportion per decade:


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);
```


    
![png](onek1k_cacoa_files/output_21_0.png)
    


Six populations change: the naive CD8 T cells decline most (1.5-fold per decade), the naive CD4 T cells decline, and the CD16
monocytes, cytotoxic CD4 T cells, NK cells and effector-memory CD8 T cells increase.


```python
pl.contrast_tree(comp);
```


    
![png](onek1k_cacoa_files/output_23_0.png)
    


The donors' own proportions against their age:


```python
pl.composition_samples(comp, n_top=8);
```


    
![png](onek1k_cacoa_files/output_25_0.png)
    


### Cluster-free


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
![png](onek1k_cacoa_files/output_27_0.png)
    


The map calls one region, most of the naive CD8 T cells, which lose density with age; the other composition changes are spread
over whole populations.

## Expression shifts

### Cluster-based


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM)
pl.expression_shifts(sh, gsd=gs);
```


    
![png](onek1k_cacoa_files/output_30_0.png)
    


12 of the 22 populations shift in expression with age, most T and NK populations among them; the shifts are small per decade
but consistent over many genes (462 changed in the naive CD4 T cells at a gene-level FDR of 10 %). The genes behind the shifts:


```python
pl.shift_genes(gs);
```


    
![png](onek1k_cacoa_files/output_32_0.png)
    



```python
pl.expression_shifts(sh, effect="var");
```


    
![png](onek1k_cacoa_files/output_33_0.png)
    



```python
pl.shift_detail(sh, "CD4 Naive", meta);
```


    
![png](onek1k_cacoa_files/output_34_0.png)
    


### Cluster-free


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm);
```


    
![png](onek1k_cacoa_files/output_36_0.png)
    


Per cell type, the group test of each map:


```python
pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
```


    
![png](onek1k_cacoa_files/output_38_0.png)
    



    
![png](onek1k_cacoa_files/output_38_1.png)
    


The calls of the expression-shift map are protected at the level of the data set: about one data set in ten without any
effect produces calls, which then cover whole regions. With age shuffled among the donors (three shuffles, run outside this
notebook with the R package) the map called nothing in one shuffle and a fifth to a third of the cells in the other two; its calls
are read together with the cell-type test.

## Differential expression and its function

Pseudobulk limma-voom on the same model; the grouping term enters as a random intercept per pool. Fold changes are per decade.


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


    
![png](onek1k_cacoa_files/output_42_0.png)
    


The counts follow the power: most genes in the naive CD4 T cells (245) and NK cells (103), none in four populations that shift
significantly (CD16 monocytes, regulatory T cells, memory B cells, cytotoxic CD4 T cells).


```python
pl.volcano(de, "CD4 Naive");
```


    
![png](onek1k_cacoa_files/output_44_0.png)
    


Gene-set enrichment: GSEA of the GO biological processes on the genes ranked by their signed DE z-score (red: up with age).


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
![png](onek1k_cacoa_files/output_46_0.png)
    



```python
enr.results["CD4 Naive"].head(15)[["term", "size", "NES", "padj"]]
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
      <th>0</th>
      <td>GOBP_TRANSLATION</td>
      <td>367</td>
      <td>1.915335</td>
      <td>0.193562</td>
    </tr>
    <tr>
      <th>1</th>
      <td>GOBP_CELLULAR_RESPONSE_TO_ORGANIC_SUBSTANCE</td>
      <td>455</td>
      <td>1.595705</td>
      <td>0.280855</td>
    </tr>
    <tr>
      <th>2</th>
      <td>GOBP_REGULATION_OF_RESPONSE_TO_STRESS</td>
      <td>377</td>
      <td>1.578164</td>
      <td>0.292867</td>
    </tr>
    <tr>
      <th>3</th>
      <td>GOBP_RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS</td>
      <td>254</td>
      <td>1.490360</td>
      <td>0.415861</td>
    </tr>
    <tr>
      <th>4</th>
      <td>GOBP_REGULATION_OF_PROTEOLYSIS</td>
      <td>187</td>
      <td>1.706956</td>
      <td>0.255803</td>
    </tr>
    <tr>
      <th>5</th>
      <td>GOBP_RESPONSE_TO_CYTOKINE</td>
      <td>236</td>
      <td>1.671694</td>
      <td>0.297531</td>
    </tr>
    <tr>
      <th>6</th>
      <td>GOBP_APOPTOTIC_SIGNALING_PATHWAY</td>
      <td>196</td>
      <td>1.709538</td>
      <td>0.276970</td>
    </tr>
    <tr>
      <th>7</th>
      <td>GOBP_RESPONSE_TO_LIPID</td>
      <td>189</td>
      <td>1.695186</td>
      <td>0.262137</td>
    </tr>
    <tr>
      <th>8</th>
      <td>GOBP_CYTOPLASMIC_TRANSLATION</td>
      <td>129</td>
      <td>2.768373</td>
      <td>0.001084</td>
    </tr>
    <tr>
      <th>9</th>
      <td>GOBP_CELLULAR_RESPONSE_TO_HORMONE_STIMULUS</td>
      <td>144</td>
      <td>1.654656</td>
      <td>0.275995</td>
    </tr>
    <tr>
      <th>10</th>
      <td>GOBP_NON_MEMBRANE_BOUNDED_ORGANELLE_ASSEMBLY</td>
      <td>147</td>
      <td>1.642358</td>
      <td>0.277137</td>
    </tr>
    <tr>
      <th>11</th>
      <td>GOBP_RESPONSE_TO_BACTERIUM</td>
      <td>128</td>
      <td>1.665314</td>
      <td>0.299493</td>
    </tr>
    <tr>
      <th>12</th>
      <td>GOBP_CELLULAR_RESPONSE_TO_LIPID</td>
      <td>133</td>
      <td>1.850449</td>
      <td>0.206575</td>
    </tr>
    <tr>
      <th>13</th>
      <td>GOBP_INTRINSIC_APOPTOTIC_SIGNALING_PATHWAY</td>
      <td>113</td>
      <td>1.897591</td>
      <td>0.178226</td>
    </tr>
    <tr>
      <th>14</th>
      <td>GOBP_RIBOSOME_BIOGENESIS</td>
      <td>158</td>
      <td>1.854149</td>
      <td>0.214134</td>
    </tr>
  </tbody>
</table>
</div>



## Alternative models

### Age as a number or as two groups

The same donors and model with the age replaced by a split at the median:


```python
meta["age_group"] = pd.Categorical(["old" if a > meta["age"].median() else "young" for a in meta["age"]], categories=["young", "old"])
model_g = tl.set_model(adata, "~ age_group + sex + (1 | pool)", "age_group", sample_meta=meta)
comp_g = tl.composition(adata, model_g, n_randomizations=N_PERM)
gs_g = tl.expression_shifts(adata, model_g, n_permutations=N_PERM)
def n_sig(t, col="padj"): return int((t[col] < 0.05).sum())
pd.DataFrame({"continuous": [n_sig(comp.table()), n_sig(gs.results)], "two groups": [n_sig(comp_g.table()), n_sig(gs_g.results)]},
             index=["composition", "expression shifts"])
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
      <th>continuous</th>
      <th>two groups</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>composition</th>
      <td>6</td>
      <td>3</td>
    </tr>
    <tr>
      <th>expression shifts</th>
      <td>12</td>
      <td>9</td>
    </tr>
  </tbody>
</table>
</div>



Splitting the donors at the median age loses evidence: 6 against 3 cell types in the composition, 12 against 8 in the
expression shifts. The split discards the order of the donors within each half.

### The pool as a random intercept or as a fixed factor


```python
de_fixed = tl.de_per_cell_type(adata, "~ age_decades + sex + pool", "age_decades", sample_meta=meta, method="limma-voom")
pd.DataFrame({"random intercept": {ct: int((t["padj"] < 0.05).sum()) for ct, t in de.results.items()},
              "pool as a fixed factor": {ct: int((t["padj"] < 0.05).sum()) for ct, t in de_fixed.results.items()}})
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
      <th>random intercept</th>
      <th>pool as a fixed factor</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>B intermediate</th>
      <td>7</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>B memory</th>
      <td>0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>B naive</th>
      <td>3</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>CD14 Mono</th>
      <td>0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>CD16 Mono</th>
      <td>0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>CD4 CTL</th>
      <td>0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>CD4 Naive</th>
      <td>245</td>
      <td>22.0</td>
    </tr>
    <tr>
      <th>CD4 TCM</th>
      <td>46</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>CD4 TEM</th>
      <td>4</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>CD8 Naive</th>
      <td>45</td>
      <td>2.0</td>
    </tr>
    <tr>
      <th>CD8 TCM</th>
      <td>4</td>
      <td>2.0</td>
    </tr>
    <tr>
      <th>CD8 TEM</th>
      <td>33</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>MAIT</th>
      <td>0</td>
      <td>4.0</td>
    </tr>
    <tr>
      <th>NK</th>
      <td>103</td>
      <td>3.0</td>
    </tr>
    <tr>
      <th>NK_CD56bright</th>
      <td>0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>Plasmablast</th>
      <td>0</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>Treg</th>
      <td>0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>cDC2</th>
      <td>2</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>gdT</th>
      <td>11</td>
      <td>1.0</td>
    </tr>
  </tbody>
</table>
</div>



The fixed factor (69 parameters for 200 donors) finds 35 genes in all cell types together against 503 with the random intercept:
a parameter per pool costs more degrees of freedom than it removes variation.

## Robustness


```python
pl.sample_influence(sh, meta);
```


    
![png](onek1k_cacoa_files/output_53_0.png)
    



```python
pl.fit_diagnostics(sh, meta);
```


    
![png](onek1k_cacoa_files/output_54_0.png)
    



```python
pl.fit_diagnostics(comp, meta);
```


    
![png](onek1k_cacoa_files/output_55_0.png)
    


The donor distances left once age and sex are removed, colored by two technical variables the model leaves out:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["age_decades", "sex"])
for col in ["n.cells.all", "pool.number"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="sex", title="residual after the model", adjusted=["age_decades", "sex"])
```


    
![png](onek1k_cacoa_files/output_57_0.png)
    



    
![png](onek1k_cacoa_files/output_57_1.png)
    


The pool number structures the expression residuals (adjusted R² 0.04) and is associated with age; the grouping term keeps the
relabeling within pools, so pool differences do not enter the tests.

The shifts and the composition refitted without sex, without the grouping term and with the number of cells per donor:


```python
models = {"current": model.formula, "without sex": "~ age_decades + (1 | pool)", "without the pool": "~ age_decades + sex",
          "plus n.cells.all": "~ age_decades + sex + n.cells.all + (1 | pool)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](onek1k_cacoa_files/output_60_0.png)
    



```python
csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "plus n.cells.all"},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);
```


    
![png](onek1k_cacoa_files/output_61_0.png)
    


## Summary

- Age is tested as a continuous variable, per decade, adjusted for sex and relabeled within the processing pools.
- The composition shows fewer naive CD8 and CD4 T cells and more cytotoxic and effector-memory T cells, NK cells and CD16
  monocytes with age.
- Most T and NK populations shift in expression; the shifts are small per decade but consistent over many genes.
- Cutting the age into two groups loses evidence; fitting the pool as a factor loses most of the DE genes.


```python
import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}
```




    {'cacoa': '0.0.1',
     'numpy': '2.5.5',
     'pandas': '3.1.1',
     'scipy': '1.18.1',
     'anndata': '0.13.4'}


