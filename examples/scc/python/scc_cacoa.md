# Squamous cell carcinoma: tumor against normal skin of the same patients (Ji et al. 2020)

Ji et al. (2020, Cell) profiled cutaneous squamous cell carcinomas and normal skin of the same patients by scRNA-seq. The cohort of
the Cacoa preprint: 17 samples of 10 patients, 7 of them with both a tumor and a normal sample. The R version of this notebook
(`scc_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a **paired design**: the grouping term `(1 | patient)` relabels the condition within patients, compared with the unpaired model,
  with the patient as a fitted factor and, for the composition and the DE, with a random intercept per patient;
- populations present in one condition only (the tumor-specific keratinocytes), left out of the composition test;
- the expression-shift map on two cell graphs;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.


```python
import anndata
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = 16, 999
```

## Initialization


```python
adata = anndata.read_h5ad("scc_inputs.h5ad")
meta = adata.uns["sample_meta"]
meta["condition"] = pd.Categorical(meta["condition"], ['Normal', 'Tumor'])   # the reference first: as R, for the colors and the contrast
adata.obs["condition"] = pd.Categorical(adata.obs["sample"].map(meta["condition"]).astype(str), ['Normal', 'Tumor'])
meta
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
      <th>patient</th>
      <th>n.cells</th>
      <th>median.umi</th>
    </tr>
    <tr>
      <th>sample</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>P10_Normal</th>
      <td>Normal</td>
      <td>P10</td>
      <td>2032</td>
      <td>10040.5</td>
    </tr>
    <tr>
      <th>P10_Tumor</th>
      <td>Tumor</td>
      <td>P10</td>
      <td>2244</td>
      <td>9672.5</td>
    </tr>
    <tr>
      <th>P1_Normal</th>
      <td>Normal</td>
      <td>P1</td>
      <td>937</td>
      <td>10694.0</td>
    </tr>
    <tr>
      <th>P1_Tumor</th>
      <td>Tumor</td>
      <td>P1</td>
      <td>1378</td>
      <td>22269.0</td>
    </tr>
    <tr>
      <th>P2_Normal</th>
      <td>Normal</td>
      <td>P2</td>
      <td>3972</td>
      <td>7447.5</td>
    </tr>
    <tr>
      <th>P2_Tumor</th>
      <td>Tumor</td>
      <td>P2</td>
      <td>2438</td>
      <td>10499.0</td>
    </tr>
    <tr>
      <th>P3_Normal</th>
      <td>Normal</td>
      <td>P3</td>
      <td>1224</td>
      <td>2759.0</td>
    </tr>
    <tr>
      <th>P4_Tumor</th>
      <td>Tumor</td>
      <td>P4</td>
      <td>2987</td>
      <td>6751.0</td>
    </tr>
    <tr>
      <th>P5_Normal</th>
      <td>Normal</td>
      <td>P5</td>
      <td>982</td>
      <td>8040.0</td>
    </tr>
    <tr>
      <th>P5_Tumor</th>
      <td>Tumor</td>
      <td>P5</td>
      <td>1477</td>
      <td>7744.0</td>
    </tr>
    <tr>
      <th>P6_Normal</th>
      <td>Normal</td>
      <td>P6</td>
      <td>4329</td>
      <td>7869.0</td>
    </tr>
    <tr>
      <th>P6_Tumor</th>
      <td>Tumor</td>
      <td>P6</td>
      <td>2008</td>
      <td>11222.5</td>
    </tr>
    <tr>
      <th>P7_Normal</th>
      <td>Normal</td>
      <td>P7</td>
      <td>2161</td>
      <td>9377.0</td>
    </tr>
    <tr>
      <th>P7_Tumor</th>
      <td>Tumor</td>
      <td>P7</td>
      <td>3190</td>
      <td>12070.0</td>
    </tr>
    <tr>
      <th>P8_Tumor</th>
      <td>Tumor</td>
      <td>P8</td>
      <td>1441</td>
      <td>5899.0</td>
    </tr>
    <tr>
      <th>P9_Normal</th>
      <td>Normal</td>
      <td>P9</td>
      <td>4641</td>
      <td>8667.0</td>
    </tr>
    <tr>
      <th>P9_Tumor</th>
      <td>Tumor</td>
      <td>P9</td>
      <td>1633</td>
      <td>12283.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);
```


    
![png](scc_cacoa_files/output_4_0.png)
    


## The model

### The design


```python
pl.design_balance(meta, "condition", covariates=["n.cells", "median.umi"]);
```


    
![png](scc_cacoa_files/output_6_0.png)
    


Every patient holds at most one sample per condition: the patient is a grouping factor, not a covariate.

### What the covariates explain


```python
screen = tl.screen_covariates(adata, covariates=["condition", "patient", "n.cells", "median.umi"], sample_meta=meta, seed=1)
pl.covariate_screen(screen);
```


    
![png](scc_cacoa_files/output_8_0.png)
    



```python
parts = tl.variance_partition(adata, ["condition", "patient"], sample_meta=meta)
pl.variance_partition(parts);
```


    
![png](scc_cacoa_files/output_9_0.png)
    


Metadata separation: every usable column of the sample table against the expression distances combined over all cell types.


```python
sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
![png](scc_cacoa_files/output_11_0.png)
    


Once the condition is accounted for, the patient explains about as much of the between-sample variation as the condition in
most cell types (its unique share in the variance partition). On its own it explains nothing (adjusted R² below zero on the
sample map): the tumor-normal difference dominates the distances, and the patient differences show only within each arm. The
condition separates the arms along the first axis:


```python
D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="patient", shape_by="condition", title="all cell types");
```


    
![png](scc_cacoa_files/output_13_0.png)
    


### Setting the model

The pairing as a grouping term: `(1 | patient)` is not fitted, it restricts the relabeling of the condition to within patients.


```python
model = tl.set_model(adata, "~ condition + (1 | patient)", "condition", sample_meta=meta)
model
```




    Model: ~ condition + (1 | patient)
           grouping term (1 | patient): not fitted; the tested variable is exchanged within its levels; levels that hold one value of it are exchanged as wholes
    Test: condition: Tumor vs Normal  (reference 'Normal': matched a control-like name; to change: test = "condition: Normal vs Tumor")
           unadjusted; permutations: block within 8 strata (384 distinct); 17 of 17 samples can change their value; smallest p-value 0.0026
           shift > 0: Tumor samples differ from Normal samples in a common direction, beyond within-group variability
    Samples: 17 used.   Issues: 1 warning, 2 notes
      warning: only 384 distinct permutations; the smallest attainable p-value is 0.0026 -> fewer strata (grouping terms), or more samples
      note: 'patient': 3 of 10 levels hold one value of 'condition'; their samples keep it in every relabeling (17 of 17 samples can change their value)
      note: levels of 'patient' holding one value of the tested variable are exchanged as wholes



## Composition

### Cluster-based

The tumor-specific keratinocytes (`TSK`) occur in tumors only and are left out of the test (`exclude_types`).


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM, exclude_types="TSK")
pl.composition(comp);
```


    
![png](scc_cacoa_files/output_17_0.png)
    


The tumor-enriched dendritic cells (`PDC`, `ASDC`), B cells and macrophages rise; the differentiated and cycling keratinocytes
and the eccrine cells take a smaller share of the tumors.


```python
pl.contrast_tree(comp);
```


    
![png](scc_cacoa_files/output_19_0.png)
    



```python
pl.predicted_composition(comp);
```


    
![png](scc_cacoa_files/output_20_0.png)
    


The samples' own proportions:


```python
pl.composition_samples(comp, n_top=8);
```


    
![png](scc_cacoa_files/output_22_0.png)
    


### Cluster-free


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
![png](scc_cacoa_files/output_24_0.png)
    


The density map finds the same changes without the annotation: denser in the tumors are the plasmacytoid dendritic cells, the
macrophage and `CD1C` region and the `CLEC9A` dendritic cells; less dense are the basal and the differentiated keratinocytes.

## Expression shifts

### Cluster-based


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);
```


    
![png](scc_cacoa_files/output_27_0.png)
    


The genes behind the shifts of the cell types that change most:

The tumor-only populations (`TSK`, `PDC`, B cells) cannot be tested. Of the 13 cell types with a measured shift, 12 shift
significantly; only the MDSC do not. The keratinocyte states change most, followed by the fibroblasts and a group of immune and
adnexal populations.


```python
pl.shift_genes(gs);
```


    
![png](scc_cacoa_files/output_30_0.png)
    



```python
pl.expression_shifts(sh, effect="var");
```


    
![png](scc_cacoa_files/output_31_0.png)
    



```python
pl.shift_detail(sh, "Fibroblast", meta);
```


    
![png](scc_cacoa_files/output_32_0.png)
    


### Cluster-free

`keep_genes=True` keeps the per-gene evidence of the map, for the gene programs below.


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
pl.shift_map(adata, sm);
```


    
![png](scc_cacoa_files/output_35_0.png)
    


#### The map on another graph

The same map on the Harmony graph of the same cells (`graph_key`, `basis`):


```python
sm_h = tl.shift_map(adata, model, graph_key="connectivities_harmony", n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm_h, basis="X_umap_harmony");
```


    
![png](scc_cacoa_files/output_37_0.png)
    


Per cell type, the group test of each map: the density map and the shift map on the preprint's graph, then the shift map on
the Harmony graph.


```python
pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
pl.map_summary_plot(adata, sm_h);
```


    
![png](scc_cacoa_files/output_39_0.png)
    



    
![png](scc_cacoa_files/output_39_1.png)
    



    
![png](scc_cacoa_files/output_39_2.png)
    


The shift map calls every cell type on both graphs. On the Harmony graph the tumor-only B cells and plasmacytoid dendritic
cells are called in only 6 % and 4 % of their cells: there they form their own neighborhoods without normal cells, which cannot be
compared between the conditions. Whether a population present in one condition only is compared at all depends on how the graph
links it to the rest.

#### Gene programs

Which genes change together, and where: the genes changed in the shift map, clustered into programs by the correlation of their
changes over the cells (descriptive: found and described on the same data). The 1,000 genes changed in the most cells are
clustered (`max_genes`). Python clusters by the precision-weighted correlation of the changes, so its programs are not those of
R's `estimateGenePrograms()`.


```python
programs, _ = tl.gene_programs(adata, model, shift_map=sm, max_genes=1000, n_programs=15)
pl.program_scores(adata, programs);
```


    
![png](scc_cacoa_files/output_42_0.png)
    



```python
programs.genes.sort_values(["program", "cell_frac"], ascending=[True, False]).groupby("program").head(8)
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
      <th>gene</th>
      <th>program</th>
      <th>cell_frac</th>
      <th>mean_abs_z</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>80</th>
      <td>HIF1A</td>
      <td>P1</td>
      <td>0.800411</td>
      <td>3.324814</td>
    </tr>
    <tr>
      <th>106</th>
      <td>PELI1</td>
      <td>P1</td>
      <td>0.769315</td>
      <td>3.366705</td>
    </tr>
    <tr>
      <th>109</th>
      <td>FLOT1</td>
      <td>P1</td>
      <td>0.767337</td>
      <td>3.356522</td>
    </tr>
    <tr>
      <th>146</th>
      <td>AP2S1</td>
      <td>P1</td>
      <td>0.737022</td>
      <td>3.055810</td>
    </tr>
    <tr>
      <th>148</th>
      <td>YPEL5</td>
      <td>P1</td>
      <td>0.736189</td>
      <td>3.195946</td>
    </tr>
    <tr>
      <th>...</th>
      <td>...</td>
      <td>...</td>
      <td>...</td>
      <td>...</td>
    </tr>
    <tr>
      <th>35</th>
      <td>BST2</td>
      <td>P9</td>
      <td>0.875407</td>
      <td>3.808105</td>
    </tr>
    <tr>
      <th>42</th>
      <td>TOB2</td>
      <td>P9</td>
      <td>0.862239</td>
      <td>3.723703</td>
    </tr>
    <tr>
      <th>48</th>
      <td>EMP1</td>
      <td>P9</td>
      <td>0.855916</td>
      <td>4.056477</td>
    </tr>
    <tr>
      <th>59</th>
      <td>MIDN</td>
      <td>P9</td>
      <td>0.835957</td>
      <td>3.798811</td>
    </tr>
    <tr>
      <th>67</th>
      <td>SRSF5</td>
      <td>P9</td>
      <td>0.817534</td>
      <td>3.486202</td>
    </tr>
  </tbody>
</table>
<p>118 rows × 4 columns</p>
</div>



As in R, 15 programs (`n_programs`; None chooses the number by the silhouette).

The split-sample test finds programs on a random half of the samples and tests each one on the other half:


```python
split = tl.gene_program_split_test(adata, model, n_programs=8, n_cores=N_CORES, scale=sm.scale if sm.scale is not None else 0.05)
split.summary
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
      <th>n_genes</th>
      <th>n_cells_tested</th>
      <th>called</th>
      <th>median_z</th>
      <th>group_p_min</th>
    </tr>
    <tr>
      <th>program</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>P1</th>
      <td>133</td>
      <td>23723</td>
      <td>0.644480</td>
      <td>1.882088</td>
      <td>0.085</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>314</td>
      <td>23723</td>
      <td>0.771066</td>
      <td>2.144671</td>
      <td>0.085</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>79</td>
      <td>23723</td>
      <td>0.772457</td>
      <td>1.986240</td>
      <td>0.085</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>51</td>
      <td>23723</td>
      <td>0.423682</td>
      <td>1.815638</td>
      <td>0.085</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>98</td>
      <td>23723</td>
      <td>0.655735</td>
      <td>1.955293</td>
      <td>0.085</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>84</td>
      <td>23723</td>
      <td>0.701429</td>
      <td>1.934457</td>
      <td>0.085</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>120</td>
      <td>23723</td>
      <td>0.678582</td>
      <td>1.939200</td>
      <td>0.085</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>121</td>
      <td>23723</td>
      <td>0.000000</td>
      <td>1.733032</td>
      <td>0.085</td>
    </tr>
  </tbody>
</table>
</div>



On the test half, the programs are called in 37-77 % of the tested cells. The group-level p-value is 0.085 for all of them:
with about half of the 17 samples that is the smallest value the relabeling allows, so the per-cell calls carry the evidence.

## Differential expression and its function

Pseudobulk limma-voom on the same model; the grouping term enters as a random intercept per patient (one within-patient
correlation per cell type, estimated from its genes).


```python
de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["KC_Diff"].head(10)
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
      <td>RORA</td>
      <td>-3.660672</td>
      <td>6.273612</td>
      <td>-17.371658</td>
      <td>5.281906e-12</td>
      <td>5.056369e-08</td>
      <td>-6.897786</td>
      <td>-5.449317</td>
      <td>0.734368</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>CYBA</td>
      <td>2.483761</td>
      <td>5.709357</td>
      <td>15.455208</td>
      <td>3.246851e-11</td>
      <td>1.554105e-07</td>
      <td>6.634917</td>
      <td>5.246031</td>
      <td>0.323554</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>GYG1</td>
      <td>1.878359</td>
      <td>5.461155</td>
      <td>14.293300</td>
      <td>1.078181e-10</td>
      <td>2.868325e-07</td>
      <td>6.455562</td>
      <td>5.131900</td>
      <td>0.318007</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>3</th>
      <td>COBL</td>
      <td>-2.660606</td>
      <td>3.101670</td>
      <td>-14.194600</td>
      <td>1.198506e-10</td>
      <td>2.868325e-07</td>
      <td>-6.439522</td>
      <td>-5.131900</td>
      <td>0.162388</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>4</th>
      <td>SDC4</td>
      <td>-2.020311</td>
      <td>6.026872</td>
      <td>-13.788619</td>
      <td>1.864508e-10</td>
      <td>3.209350e-07</td>
      <td>-6.372105</td>
      <td>-5.110719</td>
      <td>0.581758</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>5</th>
      <td>NMB</td>
      <td>1.764405</td>
      <td>4.196740</td>
      <td>13.712545</td>
      <td>2.027975e-10</td>
      <td>3.209350e-07</td>
      <td>6.359207</td>
      <td>5.110719</td>
      <td>0.164457</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>6</th>
      <td>TXNDC17</td>
      <td>1.766639</td>
      <td>8.245185</td>
      <td>13.581235</td>
      <td>2.346752e-10</td>
      <td>3.209350e-07</td>
      <td>6.336742</td>
      <td>5.110719</td>
      <td>0.770193</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>7</th>
      <td>PTTG1</td>
      <td>1.865171</td>
      <td>5.986922</td>
      <td>13.332204</td>
      <td>3.105635e-10</td>
      <td>3.716281e-07</td>
      <td>6.293412</td>
      <td>5.082945</td>
      <td>0.324307</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>8</th>
      <td>TPPP3</td>
      <td>-4.020132</td>
      <td>6.694347</td>
      <td>-13.031532</td>
      <td>4.381660e-10</td>
      <td>4.468121e-07</td>
      <td>-6.239787</td>
      <td>-5.047849</td>
      <td>0.669299</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>9</th>
      <td>TIPARP</td>
      <td>-2.111340</td>
      <td>4.750200</td>
      <td>-12.976965</td>
      <td>4.667420e-10</td>
      <td>4.468121e-07</td>
      <td>-6.229897</td>
      <td>-5.047849</td>
      <td>0.356935</td>
      <td>1.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.de_counts(de);
```


    
![png](scc_cacoa_files/output_49_0.png)
    



```python
pl.volcano(de, "Fibroblast");
```


    
![png](scc_cacoa_files/output_50_0.png)
    



```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
![png](scc_cacoa_files/output_51_0.png)
    


As in R, the keratinocytes carry the most enriched sets, and the immune populations lose cytoplasmic translation. The top gene
sets of one cell type:


```python
enr.results["Fibroblast"].head(15)[["term", "size", "NES", "padj"]]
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
      <td>GOBP_REGULATION_OF_CELL_ADHESION</td>
      <td>422</td>
      <td>-1.419104</td>
      <td>0.408777</td>
    </tr>
    <tr>
      <th>1</th>
      <td>GOBP_CELL_CELL_ADHESION</td>
      <td>421</td>
      <td>-1.417797</td>
      <td>0.406707</td>
    </tr>
    <tr>
      <th>2</th>
      <td>GOBP_REGULATION_OF_ANATOMICAL_STRUCTURE_MORPHO...</td>
      <td>434</td>
      <td>-1.431470</td>
      <td>0.402983</td>
    </tr>
    <tr>
      <th>3</th>
      <td>GOBP_CENTRAL_NERVOUS_SYSTEM_DEVELOPMENT</td>
      <td>486</td>
      <td>-1.557204</td>
      <td>0.373104</td>
    </tr>
    <tr>
      <th>4</th>
      <td>GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EN...</td>
      <td>14</td>
      <td>2.006961</td>
      <td>0.000104</td>
    </tr>
    <tr>
      <th>5</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_CELL_KILLING</td>
      <td>14</td>
      <td>2.060978</td>
      <td>0.000133</td>
    </tr>
    <tr>
      <th>6</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_CYTOKINE_PRODUCTIO...</td>
      <td>14</td>
      <td>2.063227</td>
      <td>0.000156</td>
    </tr>
    <tr>
      <th>7</th>
      <td>GOBP_CARDIAC_ATRIUM_MORPHOGENESIS</td>
      <td>14</td>
      <td>1.846681</td>
      <td>0.083091</td>
    </tr>
    <tr>
      <th>8</th>
      <td>GOBP_FATTY_ACID_METABOLIC_PROCESS</td>
      <td>199</td>
      <td>-1.604289</td>
      <td>0.355178</td>
    </tr>
    <tr>
      <th>9</th>
      <td>GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EN...</td>
      <td>16</td>
      <td>2.058582</td>
      <td>0.000117</td>
    </tr>
    <tr>
      <th>10</th>
      <td>GOBP_DEVELOPMENTAL_GROWTH</td>
      <td>342</td>
      <td>-1.522962</td>
      <td>0.392432</td>
    </tr>
    <tr>
      <th>11</th>
      <td>GOBP_NUCLEOTIDE_BINDING_DOMAIN_LEUCINE_RICH_RE...</td>
      <td>17</td>
      <td>1.967038</td>
      <td>0.014357</td>
    </tr>
    <tr>
      <th>12</th>
      <td>GOBP_PROTEIN_HYDROXYLATION</td>
      <td>17</td>
      <td>1.877377</td>
      <td>0.039438</td>
    </tr>
    <tr>
      <th>13</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_NATURAL_KILLER_CEL...</td>
      <td>12</td>
      <td>1.935667</td>
      <td>0.023001</td>
    </tr>
    <tr>
      <th>14</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_MYOBLAST_DIFFERENT...</td>
      <td>12</td>
      <td>1.894194</td>
      <td>0.034485</td>
    </tr>
  </tbody>
</table>
</div>



## What the pairing changes

The shifts refitted without the pairing, with the patient as a fitted factor and with the technical summaries:


```python
models = {"current": model.formula, "unpaired": "~ condition", "patient as a factor": "~ condition + patient",
          "plus n.cells": "~ condition + n.cells + (1 | patient)", "plus median.umi": "~ condition + median.umi + (1 | patient)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](scc_cacoa_files/output_55_0.png)
    


For the composition, the loadings without the pairing, with it, and with a random intercept per patient (`random_baseline=True`):


```python
comp_unpaired = tl.composition(adata, "~ condition", "condition", sample_meta=meta, n_randomizations=N_PERM, exclude_types="TSK")
comp_random = tl.composition(adata, model, n_randomizations=N_PERM, exclude_types="TSK", random_baseline=True)
for c, title in [(comp_unpaired, "unpaired"), (comp, "paired: relabeling within patients"), (comp_random, "random intercept per patient")]:
    print(title); pl.composition(c, center="none");
```

    unpaired



    
![png](scc_cacoa_files/output_57_1.png)
    


    paired: relabeling within patients



    
![png](scc_cacoa_files/output_57_3.png)
    


    random intercept per patient



    
![png](scc_cacoa_files/output_57_5.png)
    


The share of each cell type's log-ratio variance that lies between patients, from the random-intercept fit:

Without the pairing, two cell types pass the adjustment (`PDC`, `ASDC`); with the relabeling within patients, seven. With the
random intercept the loadings are as in R, but here no cell type passes (adjusted p 0.053 or more), while R's random-intercept
fit calls nine: the random-baseline p-values differ between the two implementations.


```python
comp_random.random["icc"].round(2)
```




    ASDC                0.00
    B Cell              0.50
    CD1C                0.82
    CLEC9A              0.76
    Eccrine             0.50
    Endothelial Cell    0.59
    Fibroblast          0.09
    KC_Basal            0.82
    KC_Cyc              0.94
    KC_Diff             0.91
    LC                  0.76
    MDSC                0.87
    Mac                 0.82
    Melanocyte          0.82
    NK                  0.50
    PDC                 0.00
    Pilosebaceous       0.50
    Tcell               0.50
    dtype: float64



For the DE, the random intercept against the unpaired model and the patient as a fixed factor:


```python
de_unpaired = tl.de_per_cell_type(adata, "~ condition", "condition", sample_meta=meta, method="limma-voom")
de_fixed = tl.de_per_cell_type(adata, "~ condition + patient", "condition", sample_meta=meta, method="limma-voom")
pd.DataFrame({name: {ct: int((t["padj"] < 0.05).sum()) for ct, t in d.results.items()}
              for name, d in [("unpaired", de_unpaired), ("random intercept", de), ("patient as a fixed factor", de_fixed)]})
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
      <th>unpaired</th>
      <th>random intercept</th>
      <th>patient as a fixed factor</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>CD1C</th>
      <td>629</td>
      <td>838</td>
      <td>705</td>
    </tr>
    <tr>
      <th>CLEC9A</th>
      <td>191</td>
      <td>228</td>
      <td>296</td>
    </tr>
    <tr>
      <th>Endothelial Cell</th>
      <td>16</td>
      <td>27</td>
      <td>11</td>
    </tr>
    <tr>
      <th>Fibroblast</th>
      <td>898</td>
      <td>979</td>
      <td>643</td>
    </tr>
    <tr>
      <th>KC_Basal</th>
      <td>2517</td>
      <td>3337</td>
      <td>2908</td>
    </tr>
    <tr>
      <th>KC_Cyc</th>
      <td>2602</td>
      <td>3380</td>
      <td>3034</td>
    </tr>
    <tr>
      <th>KC_Diff</th>
      <td>4008</td>
      <td>4891</td>
      <td>4812</td>
    </tr>
    <tr>
      <th>LC</th>
      <td>934</td>
      <td>1227</td>
      <td>1125</td>
    </tr>
    <tr>
      <th>MDSC</th>
      <td>0</td>
      <td>14</td>
      <td>185</td>
    </tr>
    <tr>
      <th>Mac</th>
      <td>861</td>
      <td>975</td>
      <td>828</td>
    </tr>
    <tr>
      <th>Melanocyte</th>
      <td>615</td>
      <td>804</td>
      <td>344</td>
    </tr>
    <tr>
      <th>Pilosebaceous</th>
      <td>1025</td>
      <td>1704</td>
      <td>1135</td>
    </tr>
    <tr>
      <th>Tcell</th>
      <td>346</td>
      <td>436</td>
      <td>358</td>
    </tr>
  </tbody>
</table>
</div>



## Robustness


```python
pl.sample_influence(sh, meta);
```


    
![png](scc_cacoa_files/output_64_0.png)
    



```python
pl.fit_diagnostics(sh, meta);
```


    
![png](scc_cacoa_files/output_65_0.png)
    



```python
pl.fit_diagnostics(comp, meta);
```


    
![png](scc_cacoa_files/output_66_0.png)
    


The sample distances left after the condition is removed, colored by the technical summaries the model leaves out:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition"])
for col in ["median.umi", "n.cells"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition"])
```


    
![png](scc_cacoa_files/output_68_0.png)
    



    
![png](scc_cacoa_files/output_68_1.png)
    



```python
csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "patient as a factor"},
                                         n_permutations=N_PERM, current=comp, exclude_types="TSK")
pl.sensitivity(csens);
```


    
![png](scc_cacoa_files/output_69_0.png)
    


## Summary

- Tumor against normal skin is a strong contrast in almost every population, led by the keratinocyte states.
- The patient pairing is a large second source of variation: as a grouping term it makes the composition test sharper, for the
  expression shifts it changes little here, and as a fitted factor it spends most of the degrees of freedom.
- In the DE, the random intercept per patient finds more genes than the unpaired model (in `KC_Diff`, 4,891 against 4,008).


```python
import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}
```




    {'cacoa': '0.0.1',
     'numpy': '2.5.5',
     'pandas': '3.1.1',
     'scipy': '1.18.1',
     'anndata': '0.13.4'}


