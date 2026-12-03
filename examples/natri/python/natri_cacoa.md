# Pulmonary fibrosis at two centers: site, sex and age (Natri et al. 2024)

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
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.


```python
%config InlineBackend.figure_format = "retina"   # twice the pixels, shown at the figure's size: sharp on dense screens
import anndata
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from cacoa import tl, pl
N_CORES, N_PERM = 16, 999
```

## Initialization

`prepare_natri_inputs.R` builds the input: raw counts in `X`, the lung and cell type in `obs`, the UMAP and kNN graph of a Harmony
embedding in `obsm["X_umap"]` and `obsp["connectivities"]`, and the sample table in `uns["sample_meta"]` (with the number of
cells and the median UMI count per lung). Sex is missing for 8 lungs and age for 14.


```python
adata = anndata.read_h5ad("natri_inputs.h5ad")
meta = adata.uns["sample_meta"]
# the reference level first, as R's factor levels (it fixes the direction of the contrasts and the colors)
meta["condition"] = pd.Categorical(meta["condition"].astype(str), ["Control", "PF"])
meta["subtype"] = pd.Categorical(meta["subtype"].astype(str), ["Control", "IPF", "Other_ILD"])
adata.obs["condition"] = pd.Categorical(adata.obs["sample"].map(meta["condition"].astype(str)).to_numpy(), ["Control", "PF"])
adata
```




    AnnData object with n_obs × n_vars = 187756 × 25392
        obs: 'sample', 'cell_type', 'condition'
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
      <th>condition</th>
      <th>subtype</th>
      <th>cohort</th>
      <th>sex</th>
      <th>age</th>
      <th>smoking</th>
      <th>ethnicity</th>
      <th>n.cells</th>
      <th>median.umi</th>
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
      <th>THD0001</th>
      <td>Control</td>
      <td>Control</td>
      <td>TGen</td>
      <td>M</td>
      <td>36.0</td>
      <td>Y</td>
      <td>European</td>
      <td>2000</td>
      <td>11185.0</td>
    </tr>
    <tr>
      <th>THD0002</th>
      <td>Control</td>
      <td>Control</td>
      <td>TGen</td>
      <td>F</td>
      <td>39.0</td>
      <td>N</td>
      <td>American_Indian</td>
      <td>2000</td>
      <td>8164.0</td>
    </tr>
    <tr>
      <th>THD0005</th>
      <td>Control</td>
      <td>Control</td>
      <td>TGen</td>
      <td>M</td>
      <td>59.0</td>
      <td>Y</td>
      <td>European</td>
      <td>1282</td>
      <td>4683.0</td>
    </tr>
    <tr>
      <th>THD0006</th>
      <td>Control</td>
      <td>Control</td>
      <td>TGen</td>
      <td>M</td>
      <td>35.0</td>
      <td>N</td>
      <td>European</td>
      <td>1022</td>
      <td>5416.0</td>
    </tr>
    <tr>
      <th>THD0007</th>
      <td>Control</td>
      <td>Control</td>
      <td>TGen</td>
      <td>M</td>
      <td>57.0</td>
      <td>Former</td>
      <td>European</td>
      <td>2000</td>
      <td>7931.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);
```


    
<img src="natri_cacoa_files/output_5_0.png" width="979" />
    


## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the two arms:


```python
pl.design_associations(meta, test="condition");
```


    
<img src="natri_cacoa_files/output_7_0.png" width="672" />
    



```python
pl.design_balance(meta, "condition");
```


    
<img src="natri_cacoa_files/output_8_0.png" width="968" />
    


The subtype refines the condition and cannot be its covariate. Age is associated with the condition: 16 of the 37 controls
with a recorded age are younger than the youngest PF lung. The two centers have the same share of PF lungs.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample expression distances of every cell type, alone (marginal)
and next to the other covariates (partial):


```python
covariates = ["condition", "cohort", "sex", "age", "smoking", "ethnicity", "n.cells", "median.umi"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);
```


    
<img src="natri_cacoa_files/output_10_0.png" width="918" />
    



```python
pl.covariate_summary(screen, mode="marginal");
```


    
<img src="natri_cacoa_files/output_11_0.png" width="758" />
    


The center is the strongest covariate, ahead of the condition; smoking and age follow, sex and ancestry explain nothing.

The variance partition: the share of the between-lung variation that only the condition, the center, sex or age explains:


```python
parts = tl.variance_partition(adata, ["condition", "cohort", "sex", "age"], sample_meta=meta)
pl.variance_partition(parts);
```


    
<img src="natri_cacoa_files/output_13_0.png" width="817" />
    


In most cell types the center explains more than the condition.

The sample maps: the lungs placed by the distances between their AT2 profiles, all cell types together, and the composition.


```python
D_at2 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="AT2")
D = tl.sample_space(adata, "expression", sample_meta=meta)
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map([D_at2, D, Dc], meta, color_by=["cohort", "age", "cohort"], shape_by="condition", title=["AT2", "all cell types", "composition"]);
```


    
<img src="natri_cacoa_files/output_15_0.png" width="979" />
    


The AT2 profiles separate the lungs by both condition and center; over all cell types, condition and age order the lungs along
the same direction.

Metadata separation, every column of the sample table on the distances combined over all cell types:


```python
sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
<img src="natri_cacoa_files/output_17_0.png" width="599" />
    


### Setting the model

The center enters as a grouping term: rather than a fitted covariate, it restricts the permutations of the condition labels to
lungs of the same center, so differences between the centers cannot enter the test. Sex is a covariate; the lungs without a
recorded sex are left out.


```python
model = tl.set_model(adata, "~ condition + sex + (1 | cohort)", "condition", sample_meta=meta)
model
```




    Model: ~ condition + sex + (1 | cohort)
           grouping term (1 | cohort): not fitted; the tested variable is exchanged within its levels
    Test: condition: PF vs Control  (reference 'Control': matched a control-like name; to change: test = "condition: Control vs PF")
           adjusted for sex; permutations: block within 4 strata (> 10 million distinct); 103 of 103 samples can change their value; smallest p-value 0.001
           shift > 0: PF samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 103 used.   Issues: none



The model uses the 103 lungs with a recorded sex.

## Composition

### Cluster-based


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);
```


    
<img src="natri_cacoa_files/output_22_0.png" width="864" />
    


Thirteen cell types change: AT1 and AT2 cells are lost, the capillary, lymphatic and arteriole endothelium and the monocytes
decline, and the basal, secretory and `KRT5-KRT17+` cells expand.


```python
pl.contrast_tree(comp);
```


    
<img src="natri_cacoa_files/output_24_0.png" width="911" />
    



```python
pl.predicted_composition(comp);
```


    
<img src="natri_cacoa_files/output_25_0.png" width="978" />
    


The lungs' own proportions of the cell types that change most (open symbols: lungs without the cell type):


```python
pl.composition_samples(comp, n_top=8, shape_by="sex", sample_meta=meta);
```


    
<img src="natri_cacoa_files/output_27_0.png" width="1008" />
    


Each change is a shift of a broad distribution; many lungs of either condition have no `KRT5-KRT17+` cells.

### Cluster-free

The density map asks the composition question without the annotation, in diffusion neighborhoods of the cell graph:


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
<img src="natri_cacoa_files/output_30_0.png" width="979" />
    


AT1 and AT2 cells lose density; secretory, basal, ciliated and mesothelial cells gain it.

## Expression shifts

### Cluster-based

The size of each cell type's shift from the distances between the lungs' pseudobulk profiles, its significance from gsd; the
margin counts the genes changed at a gene-level FDR of 10 %.


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);
```


    
<img src="natri_cacoa_files/output_33_0.png" width="916" />
    


22 of 25 populations shift, the venous endothelial cells, macrophages and AT2 cells most. The pericyte, basal and `PLIN2+ FB`
estimates are wide: few control lungs have enough of these cells.

The genes behind the shifts of the cell types that change most:


```python
pl.shift_genes(gs);
```


    
<img src="natri_cacoa_files/output_36_0.png" width="544" />
    


The dispersion change (`effect="var"`): are the PF lungs more different from each other than the controls?


```python
pl.expression_shifts(sh, effect="var");
```


    
<img src="natri_cacoa_files/output_38_0.png" width="881" />
    


They are, in the populations that change most. The AT2 cells in detail:


```python
pl.shift_detail(sh, "AT2", meta);
```


    
<img src="natri_cacoa_files/output_40_0.png" width="980" />
    


### Cluster-free

The expression-shift map tests every neighborhood with the same per-gene statistic:


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm);
```


    
<img src="natri_cacoa_files/output_43_0.png" width="979" />
    


The disease shifts expression throughout the lung. Both maps per cell type, by a group-level test of the type's mean statistic:


```python
pl.map_summary_plot(adata, [dm, sm], title=["density map", "expression-shift map"]);
```


    
<img src="natri_cacoa_files/output_45_0.png" width="980" />
    


## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted; its counts follow the statistical power,
which is why the shift plot shows them only as a margin. Pseudobulk limma-voom on the same model; the grouping term enters as a
random intercept per center; the ten strongest genes of the AT2 cells:


```python
de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["AT2"].head(10)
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
      <td>GAS6</td>
      <td>2.485710</td>
      <td>4.621173</td>
      <td>12.590620</td>
      <td>8.835214e-22</td>
      <td>7.654829e-18</td>
      <td>9.589688</td>
      <td>8.604653</td>
      <td>0.096545</td>
      <td>0.953488</td>
    </tr>
    <tr>
      <th>1</th>
      <td>DCXR</td>
      <td>-1.359156</td>
      <td>8.280438</td>
      <td>-11.687557</td>
      <td>6.257746e-20</td>
      <td>2.710856e-16</td>
      <td>-9.139784</td>
      <td>-8.185540</td>
      <td>0.811641</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>2</th>
      <td>CRIP2</td>
      <td>2.708525</td>
      <td>5.268834</td>
      <td>10.758015</td>
      <td>5.388483e-18</td>
      <td>1.401557e-14</td>
      <td>8.644831</td>
      <td>7.696215</td>
      <td>0.139717</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>3</th>
      <td>CD24</td>
      <td>3.053917</td>
      <td>5.770031</td>
      <td>10.720086</td>
      <td>6.470718e-18</td>
      <td>1.401557e-14</td>
      <td>8.623908</td>
      <td>7.696215</td>
      <td>0.133655</td>
      <td>0.976744</td>
    </tr>
    <tr>
      <th>4</th>
      <td>GRK3</td>
      <td>1.887459</td>
      <td>3.878026</td>
      <td>10.645325</td>
      <td>9.283736e-18</td>
      <td>1.608686e-14</td>
      <td>8.582495</td>
      <td>7.678575</td>
      <td>0.087526</td>
      <td>0.930233</td>
    </tr>
    <tr>
      <th>5</th>
      <td>PDLIM4</td>
      <td>3.720620</td>
      <td>3.438153</td>
      <td>10.554514</td>
      <td>1.439873e-17</td>
      <td>1.902528e-14</td>
      <td>8.531881</td>
      <td>7.657050</td>
      <td>0.053817</td>
      <td>0.848837</td>
    </tr>
    <tr>
      <th>6</th>
      <td>LBH</td>
      <td>2.411355</td>
      <td>3.878091</td>
      <td>10.513478</td>
      <td>1.755946e-17</td>
      <td>1.902528e-14</td>
      <td>8.508898</td>
      <td>7.657050</td>
      <td>0.060372</td>
      <td>0.930233</td>
    </tr>
    <tr>
      <th>7</th>
      <td>FN1</td>
      <td>2.355318</td>
      <td>4.830570</td>
      <td>10.513387</td>
      <td>1.756720e-17</td>
      <td>1.902528e-14</td>
      <td>8.508847</td>
      <td>7.657050</td>
      <td>0.115568</td>
      <td>0.976744</td>
    </tr>
    <tr>
      <th>8</th>
      <td>RAB31</td>
      <td>1.395985</td>
      <td>5.801086</td>
      <td>10.029501</td>
      <td>1.833822e-16</td>
      <td>1.765359e-13</td>
      <td>8.232476</td>
      <td>7.365461</td>
      <td>0.232123</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>9</th>
      <td>TIMP1</td>
      <td>2.290585</td>
      <td>6.150849</td>
      <td>9.939646</td>
      <td>2.837254e-16</td>
      <td>2.458197e-13</td>
      <td>8.180050</td>
      <td>7.321169</td>
      <td>0.194076</td>
      <td>0.988372</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.de_counts(de);
```


    
<img src="natri_cacoa_files/output_48_0.png" width="976" />
    



```python
pl.volcano(de, "AT2");
```


    
<img src="natri_cacoa_files/output_49_0.png" width="600" />
    


Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type (red: up in PF).


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
<img src="natri_cacoa_files/output_51_0.png" width="1261" />
    


The fifteen strongest gene sets of the AT2 cells:


```python
enr.results["AT2"].sort_values(["padj", "NES"], ascending=[True, False]).head(15)[["term", "size", "NES", "padj"]]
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
      <th>647</th>
      <td>GOBP_SALIVARY_GLAND_DEVELOPMENT</td>
      <td>20</td>
      <td>2.010210</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>610</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_MIRNA_METABOLIC_PR...</td>
      <td>17</td>
      <td>2.014223</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>503</th>
      <td>GOBP_MEMBRANE_PROTEIN_PROTEOLYSIS</td>
      <td>39</td>
      <td>2.015015</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>602</th>
      <td>GOBP_BRANCHING_INVOLVED_IN_BLOOD_VESSEL_MORPHO...</td>
      <td>13</td>
      <td>2.016532</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>677</th>
      <td>GOBP_REGULATION_OF_CELL_MIGRATION_INVOLVED_IN_...</td>
      <td>23</td>
      <td>2.021991</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>84</th>
      <td>GOBP_MAPK_CASCADE</td>
      <td>347</td>
      <td>2.022548</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>364</th>
      <td>GOBP_REGULATION_OF_CELL_SUBSTRATE_JUNCTION_ORG...</td>
      <td>51</td>
      <td>2.022777</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>518</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_CELLULAR_RESPONSE_...</td>
      <td>45</td>
      <td>2.022887</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>574</th>
      <td>GOBP_REGULATION_OF_LEUKOCYTE_PROLIFERATION</td>
      <td>103</td>
      <td>2.025267</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>590</th>
      <td>GOBP_REGULATION_OF_NEURON_MIGRATION</td>
      <td>15</td>
      <td>2.025603</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>419</th>
      <td>GOBP_REGULATION_OF_CARTILAGE_DEVELOPMENT</td>
      <td>27</td>
      <td>2.026552</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>391</th>
      <td>GOBP_RESPONSE_TO_MECHANICAL_STIMULUS</td>
      <td>96</td>
      <td>2.026878</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>462</th>
      <td>GOBP_POSITIVE_REGULATION_OF_PEPTIDYL_TYROSINE_...</td>
      <td>62</td>
      <td>2.028044</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>23</th>
      <td>GOBP_CELL_ACTIVATION</td>
      <td>488</td>
      <td>2.028088</td>
      <td>0.000007</td>
    </tr>
    <tr>
      <th>344</th>
      <td>GOBP_AXON_EXTENSION</td>
      <td>54</td>
      <td>2.029306</td>
      <td>0.000007</td>
    </tr>
  </tbody>
</table>
</div>



Up in PF: adhesion, migration and morphogenesis in nearly every population; down: translation, mitochondrial gene expression
and metabolism.

## Adding age

The controls are younger than the patients. Here we compare the model without age to the model with age, on the 97 lungs with a
recorded sex and age, and then repeat the comparison on the lungs within the common age range.


```python
meta.groupby("condition", observed=True)["age"].describe()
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
      <th>count</th>
      <th>mean</th>
      <th>std</th>
      <th>min</th>
      <th>25%</th>
      <th>50%</th>
      <th>75%</th>
      <th>max</th>
    </tr>
    <tr>
      <th>condition</th>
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
      <th>Control</th>
      <td>37.0</td>
      <td>45.729730</td>
      <td>14.096195</td>
      <td>17.0</td>
      <td>35.00</td>
      <td>47.0</td>
      <td>57.0</td>
      <td>71.0</td>
    </tr>
    <tr>
      <th>PF</th>
      <td>60.0</td>
      <td>62.433333</td>
      <td>6.892311</td>
      <td>43.0</td>
      <td>57.75</td>
      <td>64.0</td>
      <td>68.0</td>
      <td>74.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
complete = meta.index[meta["age"].notna() & meta["sex"].notna()]
common = complete[meta.loc[complete, "age"] >= meta.loc[meta["condition"] == "PF", "age"].min()]
ranges = {"all": complete, "common": common}
{k: len(v) for k, v in ranges.items()}
```




    {'all': 97, 'common': 81}



We fit the composition and the expression shifts of the four models (all lungs and the common age range, without and with age),
and the two cluster-free maps for all lungs without and with age:


```python
formulas = {"plain": "~ condition + sex + (1 | cohort)", "age": "~ condition + sex + age + (1 | cohort)"}
fits, maps = {}, {}
for r, samples in ranges.items():
    ad_r = adata[adata.obs["sample"].isin(samples)].copy(); meta_r = meta.loc[samples]
    for k, f in formulas.items():
        m = tl.set_model(ad_r, f, "condition", sample_meta=meta_r)
        fits[f"{r}.{k}"] = (tl.composition(ad_r, m, n_randomizations=N_PERM),
                            tl.expression_shifts(ad_r, m, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2),
                            tl.expression_shifts(ad_r, m, n_permutations=N_PERM))
        if r == "all":
            maps[k] = (ad_r, tl.density_map(ad_r, m, n_permutations=N_PERM, n_cores=N_CORES), tl.shift_map(ad_r, m, n_permutations=N_PERM, n_cores=N_CORES))
```

The composition on all 97 lungs, without (left) and with (right) adjustment for age:


```python
pl.composition([fits["all.plain"][0], fits["all.age"][0]], title=[formulas["plain"], formulas["age"]]);
```


    
<img src="natri_cacoa_files/output_61_0.png" width="973" />
    


The expression shifts, without (left) and with (right) adjustment for age:


```python
pl.expression_shifts([fits["all.plain"][1], fits["all.age"][1]], gsd=[fits["all.plain"][2], fits["all.age"][2]], title=[formulas["plain"], formulas["age"]]);
```


    
<img src="natri_cacoa_files/output_63_0.png" width="973" />
    


The cluster-free maps (adjusted z-scores) without (left) and with (right) adjustment for age: density (top) and expression
shifts (bottom).


```python
ads = [maps["plain"][0], maps["age"][0]]   # the cells of each model's samples
pl.density_map(ads, [maps["plain"][1], maps["age"][1]], panels="z_adj", titles=["density, unadjusted for age", "density, adjusted for age"])
pl.shift_map(ads, [maps["plain"][2], maps["age"][2]], panels="z_adj", titles=["expression shift, unadjusted for age", "expression shift, adjusted for age"]);
```


    
<img src="natri_cacoa_files/output_65_0.png" width="979" />
    



    
<img src="natri_cacoa_files/output_65_1.png" width="979" />
    


Adjusting for age leaves the strongest changes (AT1, AT2, basal and `KRT5-KRT17+` cells) at about the same size but widens
every interval, because age absorbs part of the variation associated with the condition: the secretory, ciliated, mesothelial,
dendritic, capillary, lymphatic and activated myofibroblast changes lose significance, and the T-cell loading moves from about
zero to positive. Among the expression shifts the T cells, lymphatic and mesothelial cells lose significance. On the maps the
ciliated and macrophage regions of the density map are no longer significant, and neither are the T and lymphoid cells on the
expression-shift map.

Does the adjusted result rest on the young controls? The number of significant cell types in the four models:


```python
L = pd.DataFrame({k: f[0].table()["loading"] / np.log(2) for k, f in fits.items()})
P = pd.DataFrame({k: f[0].table()["padj"] for k, f in fits.items()})
Q = pd.DataFrame({k: f[2].results.set_index("celltype")["padj"] for k, f in fits.items()})
pd.DataFrame({"composition": (P < 0.05).sum(), "expression shifts": (Q < 0.05).sum()}).T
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
      <th>all.plain</th>
      <th>all.age</th>
      <th>common.plain</th>
      <th>common.age</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>composition</th>
      <td>12</td>
      <td>4</td>
      <td>7</td>
      <td>4</td>
    </tr>
    <tr>
      <th>expression shifts</th>
      <td>20</td>
      <td>16</td>
      <td>16</td>
      <td>15</td>
    </tr>
  </tbody>
</table>
</div>



The cell types whose composition result differs between the four models (log2 loadings, adjusted p):


```python
differ = (P < 0.05).nunique(axis=1) > 1
pd.concat({"loading": L[differ].round(2), "padj": P[differ].round(3)}, axis=1)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead tr th {
        text-align: left;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr>
      <th></th>
      <th colspan="4" halign="left">loading</th>
      <th colspan="4" halign="left">padj</th>
    </tr>
    <tr>
      <th></th>
      <th>all.plain</th>
      <th>all.age</th>
      <th>common.plain</th>
      <th>common.age</th>
      <th>all.plain</th>
      <th>all.age</th>
      <th>common.plain</th>
      <th>common.age</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Arteriole</th>
      <td>-0.92</td>
      <td>-1.16</td>
      <td>-1.18</td>
      <td>-1.13</td>
      <td>0.028</td>
      <td>0.061</td>
      <td>0.005</td>
      <td>0.083</td>
    </tr>
    <tr>
      <th>Capillary</th>
      <td>-1.58</td>
      <td>-1.33</td>
      <td>-1.60</td>
      <td>-1.42</td>
      <td>0.015</td>
      <td>0.101</td>
      <td>0.026</td>
      <td>0.095</td>
    </tr>
    <tr>
      <th>Ciliated</th>
      <td>1.11</td>
      <td>0.77</td>
      <td>0.90</td>
      <td>0.71</td>
      <td>0.028</td>
      <td>0.321</td>
      <td>0.225</td>
      <td>0.424</td>
    </tr>
    <tr>
      <th>Dendritic cells</th>
      <td>1.06</td>
      <td>0.57</td>
      <td>0.89</td>
      <td>0.64</td>
      <td>0.009</td>
      <td>0.504</td>
      <td>0.164</td>
      <td>0.424</td>
    </tr>
    <tr>
      <th>Lymphatic</th>
      <td>-1.08</td>
      <td>-0.96</td>
      <td>-1.07</td>
      <td>-0.98</td>
      <td>0.020</td>
      <td>0.117</td>
      <td>0.078</td>
      <td>0.151</td>
    </tr>
    <tr>
      <th>Mesothelial</th>
      <td>1.14</td>
      <td>1.18</td>
      <td>0.93</td>
      <td>1.08</td>
      <td>0.021</td>
      <td>0.094</td>
      <td>0.186</td>
      <td>0.151</td>
    </tr>
    <tr>
      <th>MyoFB - Activated</th>
      <td>1.07</td>
      <td>1.23</td>
      <td>1.11</td>
      <td>1.19</td>
      <td>0.020</td>
      <td>0.089</td>
      <td>0.113</td>
      <td>0.146</td>
    </tr>
    <tr>
      <th>Secretory</th>
      <td>1.52</td>
      <td>1.14</td>
      <td>1.27</td>
      <td>1.04</td>
      <td>0.005</td>
      <td>0.061</td>
      <td>0.026</td>
      <td>0.134</td>
    </tr>
  </tbody>
</table>
</div>



On the common age range the adjusted result is the same as on all lungs, so the adjustment does not rest on the young controls.
Without age, the common range already loses the ciliated, dendritic, mesothelial and activated myofibroblast changes: these came
from the young controls. The capillary and secretory changes hold on the common range without age and fade only with it: here
these data cannot tell disease from age. (The arterioles sit at the threshold with age, so R and Python can fall on either side
of 0.05.)

### Age among the controls

Do the controls alone show the age trends that the adjustment removes? We fit age per decade among the 37 controls and compare
it with what it predicts over the age difference between the groups (the eight cell types with the strongest trend):


```python
controls = complete[meta.loc[complete, "condition"] == "Control"]
ad_c = adata[adata.obs["sample"].isin(controls)].copy()
comp_age = tl.composition(ad_c, "~ age + sex + (1 | cohort)", "age", sample_meta=meta.loc[controls], n_randomizations=N_PERM)
gap = meta.loc[complete].groupby("condition")["age"].mean().diff().iloc[-1] / 10   # PF minus control, in decades
t = comp_age.table(); per_decade = 10 * t["loading"] / np.log(2)
pd.DataFrame({"per_decade": per_decade, "padj": t["padj"], "predicted_from_age_gap": per_decade * gap,
              "PF_without_age": L["all.plain"], "PF_with_age": L["all.age"]}).round(2).sort_values("per_decade", key=abs, ascending=False).head(8)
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
      <th>per_decade</th>
      <th>padj</th>
      <th>predicted_from_age_gap</th>
      <th>PF_without_age</th>
      <th>PF_with_age</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>T cells</th>
      <td>-0.37</td>
      <td>0.95</td>
      <td>-0.62</td>
      <td>-0.13</td>
      <td>0.78</td>
    </tr>
    <tr>
      <th>Lymphoid</th>
      <td>-0.24</td>
      <td>0.95</td>
      <td>-0.40</td>
      <td>-0.98</td>
      <td>-0.33</td>
    </tr>
    <tr>
      <th>Basal</th>
      <td>0.22</td>
      <td>0.95</td>
      <td>0.37</td>
      <td>3.15</td>
      <td>2.85</td>
    </tr>
    <tr>
      <th>KRT5-KRT17+</th>
      <td>-0.21</td>
      <td>0.95</td>
      <td>-0.35</td>
      <td>1.64</td>
      <td>1.88</td>
    </tr>
    <tr>
      <th>Fibroblast</th>
      <td>0.21</td>
      <td>0.95</td>
      <td>0.34</td>
      <td>0.36</td>
      <td>0.21</td>
    </tr>
    <tr>
      <th>Bcells</th>
      <td>-0.20</td>
      <td>0.95</td>
      <td>-0.33</td>
      <td>-0.09</td>
      <td>0.18</td>
    </tr>
    <tr>
      <th>Arteriole</th>
      <td>0.20</td>
      <td>0.95</td>
      <td>0.33</td>
      <td>-0.92</td>
      <td>-1.16</td>
    </tr>
    <tr>
      <th>PNEC</th>
      <td>-0.18</td>
      <td>0.95</td>
      <td>-0.30</td>
      <td>-0.06</td>
      <td>-0.18</td>
    </tr>
  </tbody>
</table>
</div>



No cell type changes significantly with age among so few lungs, but the strongest trends point the way the adjustment moves the
PF loadings: the T and lymphoid cells decline with age among the controls, and the adjustment raises their PF loadings; the
arterioles rise with age, and the adjustment lowers theirs.

## IPF against the other interstitial lung diseases

Here we compare IPF with the other interstitial lung diseases. The controls stay in the model as a third level of the subtype, but
the permutations exchange the subtype labels only among the PF lungs.


```python
model_sub = tl.set_model(adata, "~ subtype + sex + (1 | cohort)", "subtype: IPF vs Other_ILD", sample_meta=meta)
comp_sub = tl.composition(adata, model_sub, n_randomizations=N_PERM)
gs_sub = tl.expression_shifts(adata, model_sub, n_permutations=N_PERM)
sh_sub = tl.expression_shifts(adata, model_sub, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.composition(comp_sub, title="composition")
pl.expression_shifts(sh_sub, gsd=gs_sub, show_genes=False, title="expression shifts");
```


    
<img src="natri_cacoa_files/output_75_0.png" width="865" />
    



    
<img src="natri_cacoa_files/output_75_1.png" width="868" />
    


At most small differences: the PNEC cells are higher and the AT1 cells lower in IPF (adjusted p about 0.03-0.04; the
myeloid cells are at the threshold), and no population shifts in expression.

## Robustness

How much each lung moves each shift when it is left out, in jackknife standard errors; a dark cell marks a lung that carries much
of a cell type's estimate:


```python
pl.sample_influence(sh, meta);
```


    
<img src="natri_cacoa_files/output_78_0.png" width="977" />
    


No lung moves a shift by more than about one standard error, except in the sparsely measured populations.

The fit diagnostics show each lung's distance from the model's fit (left) and its influence on the estimate (right), per cell type.
What to look for: a column where the lungs of one condition are systematically redder means that condition fits worse, that is,
it is more dispersed; a row red across many cell types marks a lung unusual as a whole; a block of rows marks a covariate not in
the model. The shifts, by condition:


```python
pl.fit_diagnostics(sh, meta);
```


    
<img src="natri_cacoa_files/output_80_0.png" width="979" />
    


The PF lungs lie further from their fitted position than the controls in the macrophage, AT2, secretory and venous columns:
the dispersion effect seen above. The strongest influences are those of single control lungs in sparsely measured populations.

The composition, with the rows ordered by center, which is not a fitted covariate:


```python
pl.fit_diagnostics(comp, meta, variable="cohort");
```


    
<img src="natri_cacoa_files/output_82_0.png" width="979" />
    


No block of rows marks a center, and no lung moves a loading by a standard error.

The sample distances that remain after the condition and sex are accounted for, colored by covariates not in the model:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition", "sex"])
pl.sample_map([D_res] * 3, meta, color_by=["cohort", "smoking", "age"], shape_by="condition", title="residual after the model", adjusted=["condition", "sex"]);
```


    
<img src="natri_cacoa_files/output_85_0.png" width="977" />
    


The center still structures the residuals: as a grouping term it is not fitted, but the permutations stay within centers.

The shifts and the composition refitted without sex, without the grouping term and with the median UMI count:


```python
models = {"current": model.formula, "minus sex": "~ condition + (1 | cohort)", "minus (1 | cohort)": "~ condition + sex",
          "plus median.umi": "~ condition + sex + median.umi + (1 | cohort)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
<img src="natri_cacoa_files/output_87_0.png" width="991" />
    



```python
csens = tl.check_composition_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);
```


    
<img src="natri_cacoa_files/output_88_0.png" width="991" />
    


## Summary

- PF against control, with permutations within centers and adjustment for sex: loss of AT1, AT2 and capillary cells, expansion of the basal,
  `KRT5-KRT17+` and secretory cells, and expression shifts in almost every population.
- The center is balanced between the arms and changes nothing of the result.
- Adjusting for age keeps the strongest changes but makes fewer significant; the common age range gives the same adjusted
  result, and some unadjusted results came from the youngest controls.
- IPF and the other interstitial lung diseases differ at most slightly: two or three cell types in composition at the edge of
  significance, no expression shift.
