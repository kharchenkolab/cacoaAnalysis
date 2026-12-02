# Pulmonary fibrosis at two centers: site, sex and age (Natri et al. 2024)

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
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.


```python
import anndata
import pandas as pd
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
meta.describe(include="all").T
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
      <th>unique</th>
      <th>top</th>
      <th>freq</th>
      <th>mean</th>
      <th>std</th>
      <th>min</th>
      <th>25%</th>
      <th>50%</th>
      <th>75%</th>
      <th>max</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>condition</th>
      <td>111</td>
      <td>2</td>
      <td>PF</td>
      <td>65</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>subtype</th>
      <td>111</td>
      <td>3</td>
      <td>Control</td>
      <td>46</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>cohort</th>
      <td>111</td>
      <td>2</td>
      <td>Vanderbilt</td>
      <td>65</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>sex</th>
      <td>103</td>
      <td>2</td>
      <td>M</td>
      <td>75</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>age</th>
      <td>97.0</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>56.061856</td>
      <td>13.047042</td>
      <td>17.0</td>
      <td>50.0</td>
      <td>59.0</td>
      <td>65.0</td>
      <td>74.0</td>
    </tr>
    <tr>
      <th>smoking</th>
      <td>86</td>
      <td>3</td>
      <td>N</td>
      <td>35</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>ethnicity</th>
      <td>92</td>
      <td>6</td>
      <td>European</td>
      <td>75</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>n.cells</th>
      <td>111.0</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>1691.495495</td>
      <td>513.424508</td>
      <td>324.0</td>
      <td>1465.5</td>
      <td>2000.0</td>
      <td>2000.0</td>
      <td>2000.0</td>
    </tr>
    <tr>
      <th>median.umi</th>
      <td>111.0</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>5320.864865</td>
      <td>1849.947494</td>
      <td>2767.0</td>
      <td>4018.25</td>
      <td>4827.0</td>
      <td>6205.75</td>
      <td>11615.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);
```


    
![png](natri_cacoa_files/output_5_0.png)
    


## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the two arms:


```python
pl.design_associations(meta, test="condition");
```


    
![png](natri_cacoa_files/output_7_0.png)
    



```python
pl.design_balance(meta, "condition");
```


    
![png](natri_cacoa_files/output_8_0.png)
    


The subtype refines the condition and cannot be a covariate of this contrast. Age is strongly associated with the condition;
the two centers have nearly the same share of PF lungs.

### What the covariates explain


```python
covariates = ["condition", "cohort", "sex", "age", "smoking", "ethnicity", "n.cells", "median.umi"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);
```






    
![png](natri_cacoa_files/output_10_2.png)
    



```python
pl.covariate_summary(screen, mode="marginal");
```


    
![png](natri_cacoa_files/output_11_0.png)
    



```python
parts = tl.variance_partition(adata, ["condition", "cohort", "sex", "age"], sample_meta=meta)
pl.variance_partition(parts);
```


    
![png](natri_cacoa_files/output_12_0.png)
    


The sample maps: the lungs in two dimensions (MDS of their distances), for the AT2 cells, all cell types together and the
composition.


```python
D_at2 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="AT2")
pl.sample_map(D_at2, meta, color_by="cohort", shape_by="condition", title="AT2");
```


    
![png](natri_cacoa_files/output_14_0.png)
    



```python
D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="age", shape_by="condition", title="all cell types");
```


    
![png](natri_cacoa_files/output_15_0.png)
    



```python
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="cohort", shape_by="condition", title="composition");
```


    
![png](natri_cacoa_files/output_16_0.png)
    


Metadata separation: every usable column of the sample table against the expression distances combined over all cell types.


```python
sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
![png](natri_cacoa_files/output_18_0.png)
    


### Setting the model

The center as a grouping term (the condition is relabeled within centers) and sex as a covariate, which drops the lungs without
it.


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



The model uses the 103 lungs with a recorded sex (8 are dropped); the relabelings exchange the condition within the four
strata of center and sex.

## Composition

### Cluster-based


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);
```


    
![png](natri_cacoa_files/output_23_0.png)
    



```python
pl.contrast_tree(comp);
```


    
![png](natri_cacoa_files/output_24_0.png)
    



```python
pl.predicted_composition(comp);
```


    
![png](natri_cacoa_files/output_25_0.png)
    


The lungs' own proportions of the cell types that change most:


```python
pl.composition_samples(comp, n_top=8);
```


    
![png](natri_cacoa_files/output_27_0.png)
    


Thirteen cell types change: the AT1 and AT2 cells are lost (about -3 log2 units), the capillary, lymphatic and arteriole
endothelium and the monocytes decline, and the basal, secretory and `KRT5-KRT17+` cells expand, with smaller expansions of the
activated myofibroblasts, mesothelial, ciliated and dendritic cells.

### Cluster-free

The density map in diffusion neighborhoods of the cell graph: the density change (log2 fold change), its z-score against the pooled
null and the adjusted z-score.


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
print(dm)
```


    
![png](natri_cacoa_files/output_30_0.png)
    


    DensityMap(auto; 112203 of 173793 cells at q < 0.1)
                                        p         q    effect  best  z_pooled  \
    F01157_AGAGCGAAGGTCATCT-1_4  0.027133  0.047031 -0.458437  0.01 -2.209592   
    F01174_CGTCCATCATACGCCG-1_4  0.017758  0.032250 -0.489257  0.01 -2.370621   
    F01157_TTAGGCATCAGAGGTG-1_4  0.222164  0.296614 -0.245077  0.05 -1.220795   
    F01157_TATTACCAGTGTGGCA-1_4  0.183653  0.250933 -0.279655  0.01 -1.329590   
    F01157_CTAGCCTCATAGACTC-1_4  0.212327  0.285041 -0.261479  0.01 -1.247193   
    
                                    z_adj  
    F01157_AGAGCGAAGGTCATCT-1_4 -1.986021  
    F01174_CGTCCATCATACGCCG-1_4 -2.141299  
    F01157_TTAGGCATCAGAGGTG-1_4 -1.043723  
    F01157_TATTACCAGTGTGGCA-1_4 -1.148086  
    F01157_CTAGCCTCATAGACTC-1_4 -1.069063  


## Expression shifts

### Cluster-based

The size of each cell type's shift from the distance model, its significance from gsd; the margin counts the genes changed at a
gene-level FDR of 10 %.


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);
```


    
![png](natri_cacoa_files/output_32_0.png)
    


22 of the 25 tested populations shift; the venous endothelial cells, macrophages and AT2 cells most. The pericyte, basal and
`PLIN2+ FB` estimates are wide: few control lungs have enough of these cells.

The genes behind the shifts of the cell types that change most:


```python
pl.shift_genes(gs);
```


    
![png](natri_cacoa_files/output_35_0.png)
    


The dispersion change (`effect="var"`) and one cell type in detail:


```python
pl.expression_shifts(sh, effect="var");
```


    
![png](natri_cacoa_files/output_37_0.png)
    



```python
pl.shift_detail(sh, "AT2", meta);
```


    
![png](natri_cacoa_files/output_38_0.png)
    


### Cluster-free


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm);
print(sm)
```


    
![png](natri_cacoa_files/output_40_0.png)
    


    ShiftMap(auto; 172755 of 173793 cells at q < 0.1)
                                      stat             p      q     shift  best  \
    F01157_AGAGCGAAGGTCATCT-1_4  17.500169  5.759731e-09  0.001  1.951166  0.01   
    F01174_CGTCCATCATACGCCG-1_4  17.686754  5.759731e-09  0.001  2.099089  0.01   
    F01157_TTAGGCATCAGAGGTG-1_4  17.196012  5.759731e-09  0.001  2.002294  0.01   
    F01157_TATTACCAGTGTGGCA-1_4  17.258013  5.759731e-09  0.001  2.082390  0.01   
    F01157_CTAGCCTCATAGACTC-1_4  16.204355  5.759731e-09  0.001  1.937450  0.01   
    
                                 z_pooled     z_adj  
    F01157_AGAGCGAAGGTCATCT-1_4   5.70669  3.090232  
    F01174_CGTCCATCATACGCCG-1_4   5.70669  3.090232  
    F01157_TTAGGCATCAGAGGTG-1_4   5.70669  3.090232  
    F01157_TATTACCAGTGTGGCA-1_4   5.70669  3.090232  
    F01157_CTAGCCTCATAGACTC-1_4   5.70669  3.090232  


Per cell type, the group test of each map: the density map, then the shift map.


```python
pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
```


    
![png](natri_cacoa_files/output_42_0.png)
    



    
![png](natri_cacoa_files/output_42_1.png)
    


## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted; its counts follow the statistical power,
which is why the shift plot shows them only as a margin. Pseudobulk limma-voom on the same model; the grouping term enters as a
random intercept per center.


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


    
![png](natri_cacoa_files/output_45_0.png)
    



```python
pl.volcano(de, "AT2");
```


    
![png](natri_cacoa_files/output_46_0.png)
    


Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type (red: up in PF).


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
![png](natri_cacoa_files/output_48_0.png)
    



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



## Adding age

The controls are younger than the patients. Four models on the lungs with a recorded sex and age: without and with age on all of
them, and without and with age on the lungs at least as old as the youngest PF lung (the common age range).


```python
meta.groupby("condition")["age"].describe()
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




```python
fits = {}
for r, samples in ranges.items():
    ad_r = adata[adata.obs["sample"].isin(samples)].copy(); meta_r = meta.loc[samples]
    for with_age in (False, True):
        f = "~ condition + sex + age + (1 | cohort)" if with_age else "~ condition + sex + (1 | cohort)"
        m = tl.set_model(ad_r, f, "condition", sample_meta=meta_r)
        fits[r + (".age" if with_age else "")] = (tl.composition(ad_r, m, n_randomizations=N_PERM),
                                                  tl.expression_shifts(ad_r, m, n_permutations=N_PERM))
```

The composition loadings (log2), their adjusted p-values and the number of significant cell types in the four models:


```python
import numpy as np
L = pd.DataFrame({k: c.table()["loading"] / np.log(2) for k, (c, _) in fits.items()})
P = pd.DataFrame({k: c.table()["padj"] for k, (c, _) in fits.items()})
pd.concat({"loading": L.round(2), "padj": P.round(3)}, axis=1).sort_values(("padj", "all"))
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
      <th>all</th>
      <th>all.age</th>
      <th>common</th>
      <th>common.age</th>
      <th>all</th>
      <th>all.age</th>
      <th>common</th>
      <th>common.age</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>AT1</th>
      <td>-3.23</td>
      <td>-3.12</td>
      <td>-3.25</td>
      <td>-3.25</td>
      <td>0.005</td>
      <td>0.007</td>
      <td>0.005</td>
      <td>0.007</td>
    </tr>
    <tr>
      <th>AT2</th>
      <td>-2.85</td>
      <td>-2.87</td>
      <td>-2.93</td>
      <td>-2.87</td>
      <td>0.005</td>
      <td>0.007</td>
      <td>0.005</td>
      <td>0.007</td>
    </tr>
    <tr>
      <th>Basal</th>
      <td>3.15</td>
      <td>2.85</td>
      <td>2.89</td>
      <td>2.82</td>
      <td>0.005</td>
      <td>0.007</td>
      <td>0.005</td>
      <td>0.007</td>
    </tr>
    <tr>
      <th>KRT5-KRT17+</th>
      <td>1.64</td>
      <td>1.88</td>
      <td>1.84</td>
      <td>1.91</td>
      <td>0.005</td>
      <td>0.007</td>
      <td>0.005</td>
      <td>0.007</td>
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
      <th>Monocyte</th>
      <td>-0.63</td>
      <td>-1.06</td>
      <td>-0.59</td>
      <td>-0.84</td>
      <td>0.080</td>
      <td>0.111</td>
      <td>0.373</td>
      <td>0.250</td>
    </tr>
    <tr>
      <th>MyoFB</th>
      <td>-0.61</td>
      <td>-0.50</td>
      <td>-0.49</td>
      <td>-0.38</td>
      <td>0.080</td>
      <td>0.288</td>
      <td>0.293</td>
      <td>0.424</td>
    </tr>
    <tr>
      <th>Venous</th>
      <td>0.70</td>
      <td>0.64</td>
      <td>0.77</td>
      <td>0.69</td>
      <td>0.114</td>
      <td>0.288</td>
      <td>0.225</td>
      <td>0.322</td>
    </tr>
    <tr>
      <th>Lymphoid</th>
      <td>-0.98</td>
      <td>-0.33</td>
      <td>-0.47</td>
      <td>-0.50</td>
      <td>0.146</td>
      <td>0.807</td>
      <td>0.664</td>
      <td>0.734</td>
    </tr>
    <tr>
      <th>Myeloid</th>
      <td>-0.69</td>
      <td>-1.01</td>
      <td>-1.05</td>
      <td>-1.00</td>
      <td>0.176</td>
      <td>0.250</td>
      <td>0.186</td>
      <td>0.250</td>
    </tr>
    <tr>
      <th>Pericyte</th>
      <td>0.63</td>
      <td>1.06</td>
      <td>0.71</td>
      <td>1.08</td>
      <td>0.209</td>
      <td>0.111</td>
      <td>0.315</td>
      <td>0.177</td>
    </tr>
    <tr>
      <th>PLIN2+ FB</th>
      <td>0.59</td>
      <td>0.92</td>
      <td>0.46</td>
      <td>0.81</td>
      <td>0.222</td>
      <td>0.142</td>
      <td>0.534</td>
      <td>0.250</td>
    </tr>
    <tr>
      <th>Fibroblast</th>
      <td>0.36</td>
      <td>0.21</td>
      <td>0.18</td>
      <td>0.22</td>
      <td>0.433</td>
      <td>0.786</td>
      <td>0.738</td>
      <td>0.771</td>
    </tr>
    <tr>
      <th>Inflamed</th>
      <td>-0.25</td>
      <td>-0.05</td>
      <td>-0.22</td>
      <td>0.03</td>
      <td>0.473</td>
      <td>0.904</td>
      <td>0.664</td>
      <td>0.984</td>
    </tr>
    <tr>
      <th>Macrophage</th>
      <td>0.20</td>
      <td>-0.19</td>
      <td>0.38</td>
      <td>-0.00</td>
      <td>0.808</td>
      <td>0.808</td>
      <td>0.664</td>
      <td>0.999</td>
    </tr>
    <tr>
      <th>Bcells</th>
      <td>-0.09</td>
      <td>0.18</td>
      <td>0.03</td>
      <td>0.18</td>
      <td>0.870</td>
      <td>0.807</td>
      <td>0.972</td>
      <td>0.820</td>
    </tr>
    <tr>
      <th>PNEC</th>
      <td>-0.06</td>
      <td>-0.18</td>
      <td>0.02</td>
      <td>-0.15</td>
      <td>0.870</td>
      <td>0.722</td>
      <td>0.972</td>
      <td>0.808</td>
    </tr>
    <tr>
      <th>T cells</th>
      <td>-0.13</td>
      <td>0.78</td>
      <td>0.65</td>
      <td>0.71</td>
      <td>0.870</td>
      <td>0.530</td>
      <td>0.584</td>
      <td>0.573</td>
    </tr>
    <tr>
      <th>Proliferating</th>
      <td>-0.05</td>
      <td>-0.64</td>
      <td>-0.17</td>
      <td>-0.60</td>
      <td>0.885</td>
      <td>0.204</td>
      <td>0.721</td>
      <td>0.250</td>
    </tr>
  </tbody>
</table>
</div>




```python
(P < 0.05).sum()
```




    all           12
    all.age        4
    common         7
    common.age     4
    dtype: int64



The expression shifts in the four models: gsd's standardized magnitude (`estimate.norm` of the gsd result, on another scale
than the distance model's normalized shift of the R table) and its adjusted p-value:


```python
Q = pd.DataFrame({k: s.results.set_index("celltype")["padj"] for k, (_, s) in fits.items()})
S = pd.DataFrame({k: s.results.set_index("celltype")["estimate.norm"] for k, (_, s) in fits.items()})
pd.concat({"shift": S.round(2), "padj": Q.round(3)}, axis=1).sort_values(("padj", "all"))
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

    .dataframe thead tr:last-of-type th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr>
      <th></th>
      <th colspan="4" halign="left">shift</th>
      <th colspan="4" halign="left">padj</th>
    </tr>
    <tr>
      <th></th>
      <th>all</th>
      <th>all.age</th>
      <th>common</th>
      <th>common.age</th>
      <th>all</th>
      <th>all.age</th>
      <th>common</th>
      <th>common.age</th>
    </tr>
    <tr>
      <th>celltype</th>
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
      <th>AT1</th>
      <td>0.31</td>
      <td>0.25</td>
      <td>0.25</td>
      <td>0.24</td>
      <td>0.001</td>
      <td>0.005</td>
      <td>0.003</td>
      <td>0.010</td>
    </tr>
    <tr>
      <th>AT2</th>
      <td>0.55</td>
      <td>0.51</td>
      <td>0.42</td>
      <td>0.46</td>
      <td>0.001</td>
      <td>0.004</td>
      <td>0.002</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>Arteriole</th>
      <td>0.45</td>
      <td>0.42</td>
      <td>0.35</td>
      <td>0.37</td>
      <td>0.001</td>
      <td>0.004</td>
      <td>0.002</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>Basal</th>
      <td>0.61</td>
      <td>0.69</td>
      <td>0.77</td>
      <td>0.79</td>
      <td>0.001</td>
      <td>0.005</td>
      <td>0.003</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>Capillary</th>
      <td>0.31</td>
      <td>0.28</td>
      <td>0.28</td>
      <td>0.27</td>
      <td>0.001</td>
      <td>0.006</td>
      <td>0.009</td>
      <td>0.013</td>
    </tr>
    <tr>
      <th>Ciliated</th>
      <td>0.13</td>
      <td>0.14</td>
      <td>0.13</td>
      <td>0.14</td>
      <td>0.001</td>
      <td>0.004</td>
      <td>0.002</td>
      <td>0.004</td>
    </tr>
    <tr>
      <th>Dendritic cells</th>
      <td>0.31</td>
      <td>0.20</td>
      <td>0.28</td>
      <td>0.20</td>
      <td>0.001</td>
      <td>0.005</td>
      <td>0.002</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>Fibroblast</th>
      <td>0.37</td>
      <td>0.32</td>
      <td>0.30</td>
      <td>0.30</td>
      <td>0.001</td>
      <td>0.005</td>
      <td>0.002</td>
      <td>0.004</td>
    </tr>
    <tr>
      <th>Monocyte</th>
      <td>0.27</td>
      <td>0.21</td>
      <td>0.23</td>
      <td>0.21</td>
      <td>0.001</td>
      <td>0.005</td>
      <td>0.002</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>Lymphatic</th>
      <td>0.25</td>
      <td>0.13</td>
      <td>0.15</td>
      <td>0.12</td>
      <td>0.001</td>
      <td>0.232</td>
      <td>0.206</td>
      <td>0.330</td>
    </tr>
    <tr>
      <th>Mesothelial</th>
      <td>0.34</td>
      <td>0.23</td>
      <td>0.32</td>
      <td>0.26</td>
      <td>0.001</td>
      <td>0.118</td>
      <td>0.011</td>
      <td>0.052</td>
    </tr>
    <tr>
      <th>Macrophage</th>
      <td>0.60</td>
      <td>0.57</td>
      <td>0.65</td>
      <td>0.57</td>
      <td>0.001</td>
      <td>0.004</td>
      <td>0.002</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>Pericyte</th>
      <td>0.53</td>
      <td>0.39</td>
      <td>0.35</td>
      <td>0.35</td>
      <td>0.001</td>
      <td>0.020</td>
      <td>0.003</td>
      <td>0.009</td>
    </tr>
    <tr>
      <th>Proliferating</th>
      <td>0.28</td>
      <td>0.23</td>
      <td>0.35</td>
      <td>0.28</td>
      <td>0.001</td>
      <td>0.009</td>
      <td>0.002</td>
      <td>0.008</td>
    </tr>
    <tr>
      <th>Secretory</th>
      <td>0.34</td>
      <td>0.31</td>
      <td>0.29</td>
      <td>0.33</td>
      <td>0.001</td>
      <td>0.004</td>
      <td>0.002</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>T cells</th>
      <td>0.15</td>
      <td>0.05</td>
      <td>0.09</td>
      <td>0.08</td>
      <td>0.001</td>
      <td>0.428</td>
      <td>0.310</td>
      <td>0.294</td>
    </tr>
    <tr>
      <th>Venous</th>
      <td>0.78</td>
      <td>0.70</td>
      <td>0.67</td>
      <td>0.69</td>
      <td>0.001</td>
      <td>0.004</td>
      <td>0.002</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>Bcells</th>
      <td>0.15</td>
      <td>0.22</td>
      <td>0.16</td>
      <td>0.20</td>
      <td>0.003</td>
      <td>0.023</td>
      <td>0.010</td>
      <td>0.022</td>
    </tr>
    <tr>
      <th>KRT5-KRT17+</th>
      <td>1.36</td>
      <td>1.54</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>0.003</td>
      <td>0.009</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>PLIN2+ FB</th>
      <td>0.29</td>
      <td>0.30</td>
      <td>0.24</td>
      <td>0.30</td>
      <td>0.036</td>
      <td>0.131</td>
      <td>0.064</td>
      <td>0.082</td>
    </tr>
    <tr>
      <th>Myeloid</th>
      <td>0.14</td>
      <td>0.02</td>
      <td>0.19</td>
      <td>0.05</td>
      <td>0.069</td>
      <td>0.265</td>
      <td>0.065</td>
      <td>0.294</td>
    </tr>
    <tr>
      <th>Lymphoid</th>
      <td>0.07</td>
      <td>0.03</td>
      <td>-0.01</td>
      <td>0.00</td>
      <td>0.083</td>
      <td>0.265</td>
      <td>0.573</td>
      <td>0.437</td>
    </tr>
    <tr>
      <th>MyoFB</th>
      <td>0.52</td>
      <td>0.77</td>
      <td>0.57</td>
      <td>0.75</td>
      <td>0.119</td>
      <td>0.265</td>
      <td>0.127</td>
      <td>0.188</td>
    </tr>
    <tr>
      <th>MyoFB - Activated</th>
      <td>0.00</td>
      <td>0.14</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>0.232</td>
      <td>0.593</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>Inflamed</th>
      <td>NaN</td>
      <td>1.08</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>0.657</td>
      <td>0.323</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
  </tbody>
</table>
</div>




```python
(Q < 0.05).sum()
```




    all           20
    all.age       16
    common        16
    common.age    15
    dtype: int64



Adding age on all lungs keeps the strongest changes (AT1, AT2, basal and `KRT5-KRT17+` cells) but makes most of the other
composition changes non-significant, and the significant expression shifts drop from about 20 to 16 populations. On the common
age range the adjusted result is the same, so it does not rest on the youngest controls. The T-cell loading (-0.13 on all lungs
without age, about +0.7 in the three other models) and the T-cell and lymphatic shifts (significant only on all lungs without
age) came from the young controls. (Borderline cell types, such as the arterioles, can fall on either side of 0.05 in R and
Python: their relabeling p-values are close to the threshold.)

### Age among the controls

The age effect among the controls alone (per decade), and what it would predict for the age difference between the groups:


```python
controls = complete[meta.loc[complete, "condition"] == "Control"]
ad_c = adata[adata.obs["sample"].isin(controls)].copy()
comp_age = tl.composition(ad_c, "~ age + sex + (1 | cohort)", "age", sample_meta=meta.loc[controls], n_randomizations=N_PERM)
gap = meta.loc[complete].groupby("condition")["age"].mean().diff().iloc[-1] / 10   # PF minus control, in decades
t = comp_age.table(); per_decade = 10 * t["loading"] / np.log(2)
pd.DataFrame({"per_decade": per_decade, "padj": t["padj"], "predicted_from_age_gap": per_decade * gap,
              "PF_without_age": L["all"], "PF_with_age": L["all.age"]}).round(3).sort_values("padj")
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
      <th>AT1</th>
      <td>-0.064</td>
      <td>0.954</td>
      <td>-0.107</td>
      <td>-3.233</td>
      <td>-3.118</td>
    </tr>
    <tr>
      <th>AT2</th>
      <td>0.026</td>
      <td>0.954</td>
      <td>0.044</td>
      <td>-2.853</td>
      <td>-2.875</td>
    </tr>
    <tr>
      <th>Arteriole</th>
      <td>0.200</td>
      <td>0.954</td>
      <td>0.334</td>
      <td>-0.920</td>
      <td>-1.164</td>
    </tr>
    <tr>
      <th>Basal</th>
      <td>0.221</td>
      <td>0.954</td>
      <td>0.369</td>
      <td>3.150</td>
      <td>2.851</td>
    </tr>
    <tr>
      <th>Bcells</th>
      <td>-0.197</td>
      <td>0.954</td>
      <td>-0.328</td>
      <td>-0.095</td>
      <td>0.179</td>
    </tr>
    <tr>
      <th>Capillary</th>
      <td>0.119</td>
      <td>0.954</td>
      <td>0.198</td>
      <td>-1.583</td>
      <td>-1.329</td>
    </tr>
    <tr>
      <th>Ciliated</th>
      <td>0.073</td>
      <td>0.954</td>
      <td>0.122</td>
      <td>1.112</td>
      <td>0.774</td>
    </tr>
    <tr>
      <th>Dendritic cells</th>
      <td>0.110</td>
      <td>0.954</td>
      <td>0.184</td>
      <td>1.056</td>
      <td>0.566</td>
    </tr>
    <tr>
      <th>Fibroblast</th>
      <td>0.205</td>
      <td>0.954</td>
      <td>0.343</td>
      <td>0.356</td>
      <td>0.208</td>
    </tr>
    <tr>
      <th>Inflamed</th>
      <td>0.011</td>
      <td>0.954</td>
      <td>0.018</td>
      <td>-0.253</td>
      <td>-0.051</td>
    </tr>
    <tr>
      <th>KRT5-KRT17+</th>
      <td>-0.208</td>
      <td>0.954</td>
      <td>-0.347</td>
      <td>1.639</td>
      <td>1.879</td>
    </tr>
    <tr>
      <th>Lymphatic</th>
      <td>-0.031</td>
      <td>0.954</td>
      <td>-0.052</td>
      <td>-1.077</td>
      <td>-0.956</td>
    </tr>
    <tr>
      <th>Lymphoid</th>
      <td>-0.241</td>
      <td>0.954</td>
      <td>-0.403</td>
      <td>-0.979</td>
      <td>-0.330</td>
    </tr>
    <tr>
      <th>Macrophage</th>
      <td>-0.112</td>
      <td>0.954</td>
      <td>-0.186</td>
      <td>0.200</td>
      <td>-0.188</td>
    </tr>
    <tr>
      <th>Mesothelial</th>
      <td>0.090</td>
      <td>0.954</td>
      <td>0.150</td>
      <td>1.138</td>
      <td>1.185</td>
    </tr>
    <tr>
      <th>Monocyte</th>
      <td>0.071</td>
      <td>0.954</td>
      <td>0.119</td>
      <td>-0.633</td>
      <td>-1.061</td>
    </tr>
    <tr>
      <th>Myeloid</th>
      <td>0.148</td>
      <td>0.954</td>
      <td>0.248</td>
      <td>-0.688</td>
      <td>-1.013</td>
    </tr>
    <tr>
      <th>MyoFB</th>
      <td>-0.062</td>
      <td>0.954</td>
      <td>-0.104</td>
      <td>-0.613</td>
      <td>-0.495</td>
    </tr>
    <tr>
      <th>MyoFB - Activated</th>
      <td>-0.146</td>
      <td>0.954</td>
      <td>-0.244</td>
      <td>1.071</td>
      <td>1.226</td>
    </tr>
    <tr>
      <th>PLIN2+ FB</th>
      <td>-0.051</td>
      <td>0.954</td>
      <td>-0.085</td>
      <td>0.590</td>
      <td>0.918</td>
    </tr>
    <tr>
      <th>PNEC</th>
      <td>-0.178</td>
      <td>0.954</td>
      <td>-0.297</td>
      <td>-0.057</td>
      <td>-0.182</td>
    </tr>
    <tr>
      <th>Pericyte</th>
      <td>0.018</td>
      <td>0.954</td>
      <td>0.030</td>
      <td>0.629</td>
      <td>1.060</td>
    </tr>
    <tr>
      <th>Proliferating</th>
      <td>0.169</td>
      <td>0.954</td>
      <td>0.282</td>
      <td>-0.049</td>
      <td>-0.638</td>
    </tr>
    <tr>
      <th>Secretory</th>
      <td>0.064</td>
      <td>0.954</td>
      <td>0.107</td>
      <td>1.523</td>
      <td>1.139</td>
    </tr>
    <tr>
      <th>T cells</th>
      <td>-0.372</td>
      <td>0.954</td>
      <td>-0.622</td>
      <td>-0.134</td>
      <td>0.776</td>
    </tr>
    <tr>
      <th>Venous</th>
      <td>0.134</td>
      <td>0.954</td>
      <td>0.224</td>
      <td>0.702</td>
      <td>0.639</td>
    </tr>
  </tbody>
</table>
</div>



No cell type changes significantly with age among the 37 controls alone, but the trends point the way the adjustment moves
the PF loadings: the T cells decline by 0.37 log2 units per decade, which over the 17-year age difference predicts -0.62, and
the adjustment moves their PF loading from -0.13 to +0.78.

## IPF against the other interstitial lung diseases

The controls stay in the model as a third level of the subtype, but only the PF lungs change their label.


```python
model_sub = tl.set_model(adata, "~ subtype + sex + (1 | cohort)", "subtype: IPF vs Other_ILD", sample_meta=meta)
comp_sub = tl.composition(adata, model_sub, n_randomizations=N_PERM)
pl.composition(comp_sub);
```


    
![png](natri_cacoa_files/output_65_0.png)
    



```python
gs_sub = tl.expression_shifts(adata, model_sub, n_permutations=N_PERM)
sh_sub = tl.expression_shifts(adata, model_sub, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh_sub, gsd=gs_sub);
```


    
![png](natri_cacoa_files/output_66_0.png)
    


At most small differences: the PNEC cells are higher and the AT1 cells lower in IPF (adjusted p about 0.03-0.04; the
myeloid cells are at the threshold), and no population shifts in expression.

## Robustness

How much each lung moves each shift when it is left out:


```python
pl.sample_influence(sh, meta);
```


    
![png](natri_cacoa_files/output_69_0.png)
    


The fit diagnostics: each lung's residual in each cell type and its influence on the estimate, for the shifts and the
composition.


```python
pl.fit_diagnostics(sh, meta);
```


    
![png](natri_cacoa_files/output_71_0.png)
    



```python
pl.fit_diagnostics(comp, meta);
```


    
![png](natri_cacoa_files/output_72_0.png)
    


The sample distances left after the condition and sex are removed, colored by covariates the model leaves out:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition", "sex"])
for col in ["cohort", "smoking", "age"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition", "sex"])
```


    
![png](natri_cacoa_files/output_74_0.png)
    



    
![png](natri_cacoa_files/output_74_1.png)
    



    
![png](natri_cacoa_files/output_74_2.png)
    


The shifts refitted without sex, without the grouping term and with the median UMI count:


```python
models = {"current": model.formula, "minus sex": "~ condition + (1 | cohort)", "minus (1 | cohort)": "~ condition + sex",
          "plus median.umi": "~ condition + sex + median.umi + (1 | cohort)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](natri_cacoa_files/output_76_0.png)
    



```python
csens = tl.check_composition_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);
```


    
![png](natri_cacoa_files/output_77_0.png)
    


## Summary

- PF against control, relabeled within centers and adjusted for sex: loss of AT1, AT2 and capillary cells, expansion of the basal,
  `KRT5-KRT17+` and secretory cells, and expression shifts in almost every population.
- The center is balanced between the arms and changes nothing of the result.
- Age is strongly associated with the disease; adjusting for it keeps the strongest changes, and the common age range gives the
  same adjusted result.
- IPF and the other interstitial lung diseases differ at most slightly: two or three cell types in composition at the edge of
  significance, no expression shift.


```python
import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}
```




    {'cacoa': '0.0.1',
     'numpy': '2.5.5',
     'pandas': '3.1.1',
     'scipy': '1.18.1',
     'anndata': '0.13.4'}


