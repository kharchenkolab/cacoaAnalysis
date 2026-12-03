# Squamous cell carcinoma: tumor against normal skin of the same patients (Ji et al. 2020)

Ji et al. (2020, Cell) profiled cutaneous squamous cell carcinomas and normal skin of the same patients by scRNA-seq. The cohort of
the Cacoa preprint: 17 samples of 10 patients, 7 of them with both a tumor and a normal sample. The R version of this notebook
(`scc_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a **paired design**: the grouping term `(1 | patient)` restricts the permutations of the condition to within patients, so each tumor is compared
  with the normal skin of the same patient. Each main result is shown for
  the unpaired and the paired model side by side, and for the patient as a fitted factor or a random intercept where these apply;
- populations present in one condition only (the tumor-specific keratinocytes), left out of the composition test;
- the expression-shift map on two cell graphs;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.


```python
import anndata
import pandas as pd
import matplotlib.pyplot as plt
from cacoa import tl, pl
N_CORES, N_PERM = 4, 999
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
    



```python
sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
![png](scc_cacoa_files/output_10_0.png)
    


Once the condition is accounted for, the patient explains about as much of the between-sample variation as the condition in most
cell types. On the sample maps the condition separates the arms along the first axis:


```python
D_kc = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="KC_Diff")
pl.sample_map(D_kc, meta, color_by="patient", shape_by="condition", title="KC_Diff");
```


    
![png](scc_cacoa_files/output_12_0.png)
    



```python
D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="patient", shape_by="condition", title="all cell types");
```


    
![png](scc_cacoa_files/output_13_0.png)
    


### Setting the model

The pairing as a grouping term: `(1 | patient)` is not estimated as an effect; it restricts the permutations of the condition to within
patients.
Below, each main analysis is run with this model and with the unpaired model `~ condition`.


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

The tumor-specific keratinocytes (`TSK`) occur in tumors only and are left out (`exclude_types`). Here we estimate the loadings
without the pairing, with permutation within patients, and with a random intercept per patient (`random_baseline=True`):


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM, exclude_types="TSK")
comp_unpaired = tl.composition(adata, "~ condition", "condition", sample_meta=meta, n_randomizations=N_PERM, exclude_types="TSK")
comp_random = tl.composition(adata, model, n_randomizations=N_PERM, exclude_types="TSK", random_baseline=True)
```


```python
fig, axs = plt.subplots(1, 3, figsize=(18, 7))
pl.composition(comp_unpaired, title="unpaired: ~ condition", ax=axs[0], show=False)
pl.composition(comp, title="paired: ~ condition + (1 | patient)", ax=axs[1], show=False)
pl.composition(comp_random, title="random intercept per patient", ax=axs[2]);
```


    
![png](scc_cacoa_files/output_18_0.png)
    


The loadings hardly change; what changes is how far they stand out from the permutation null. Comparing samples within
patients removes the patient differences: 2 cell types pass without the pairing, 7 with permutation within patients. With the
random intercept the loadings are the same, but here the adjusted p-values stay just above 0.05 (R's random-intercept fit finds
9). The share of each cell type's log-ratio variance between patients, from the random-intercept fit:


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



The samples' own proportions:


```python
pl.composition_samples(comp, n_top=8, ncols=4);
```


    
![png](scc_cacoa_files/output_22_0.png)
    



```python
pl.contrast_tree(comp);
```


    
![png](scc_cacoa_files/output_23_0.png)
    



```python
pl.predicted_composition(comp);
```


    
![png](scc_cacoa_files/output_24_0.png)
    


### Cluster-free

Here we compute the density map with the paired and the unpaired model:


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
dm_unpaired = tl.density_map(adata, "~ condition", "condition", sample_meta=meta, n_permutations=N_PERM, n_cores=N_CORES)
```


```python
pl.density_map(adata, dm);
```


    
![png](scc_cacoa_files/output_27_0.png)
    



```python
fig, axs = plt.subplots(1, 2, figsize=(12, 5.5))
pl.density_map(adata, dm_unpaired, panels=("z_adj",), ax=axs[0], titles=["unpaired: ~ condition"], show=False)
pl.density_map(adata, dm, panels=("z_adj",), group_key=None, ax=axs[1], titles=["paired: ~ condition + (1 | patient)"]);
```


    
![png](scc_cacoa_files/output_28_0.png)
    


## Expression shifts

### Cluster-based

Here we estimate the shifts with the paired model, the unpaired model and the patient as a fitted factor:


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
alt = {"unpaired: ~ condition": "~ condition", "patient as a factor": "~ condition + patient"}
alt_gs = {k: tl.expression_shifts(adata, f, "condition", sample_meta=meta, n_permutations=N_PERM) for k, f in alt.items()}
alt_sh = {k: tl.expression_shifts(adata, f, "condition", sample_meta=meta, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
          for k, f in alt.items()}
```


```python
pl.expression_shifts(sh, gsd=gs);
```


    
![png](scc_cacoa_files/output_31_0.png)
    



```python
fig, axs = plt.subplots(1, 3, figsize=(26, 6.5))
pl.expression_shifts(alt_sh["unpaired: ~ condition"], gsd=alt_gs["unpaired: ~ condition"], show_genes=False, title="unpaired: ~ condition", ax=axs[0], show=False)
pl.expression_shifts(sh, gsd=gs, show_genes=False, title="paired: ~ condition + (1 | patient)", ax=axs[1], show=False)
pl.expression_shifts(alt_sh["patient as a factor"], gsd=alt_gs["patient as a factor"], show_genes=False, title="patient as a factor", ax=axs[2]);
```


    
![png](scc_cacoa_files/output_32_0.png)
    


The grouping term only restricts the permutations, so the shifts are those of the unpaired model; what changes is the p-values.
Permuting within patients allows far fewer distinct permutations, so the smallest attainable p-value rises (adjusted 0.014-0.019
against 0.0018 unpaired) and the MDSC fall below the threshold: the paired analysis gains validity rather than power. The patient as a fitted factor
makes the normalized shifts larger but leaves 6 residual degrees of freedom, and nothing passes. The genes behind the largest
shifts:


```python
pl.shift_genes(gs);
```


    
![png](scc_cacoa_files/output_34_0.png)
    



```python
pl.expression_shifts(sh, effect="var");
```


    
![png](scc_cacoa_files/output_35_0.png)
    



```python
pl.shift_detail(sh, "Fibroblast", meta);
```


    
![png](scc_cacoa_files/output_36_0.png)
    


### Cluster-free

Here we compute the expression-shift map with the paired model, keeping the per-gene evidence (`keep_genes=True`) for the gene
programs below, and with the unpaired model:


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
sm_unpaired = tl.shift_map(adata, "~ condition", "condition", sample_meta=meta, n_permutations=N_PERM, n_cores=N_CORES)
```


```python
pl.shift_map(adata, sm);
```


    
![png](scc_cacoa_files/output_39_0.png)
    



```python
fig, axs = plt.subplots(1, 2, figsize=(12, 5.5))
pl.shift_map(adata, sm_unpaired, panels=("z_adj",), ax=axs[0], titles=["unpaired: ~ condition"], show=False)
pl.shift_map(adata, sm, panels=("z_adj",), group_key=None, ax=axs[1], titles=["paired: ~ condition + (1 | patient)"]);
```


    
![png](scc_cacoa_files/output_40_0.png)
    


#### The map on another graph

Here we compute the same map on the Harmony graph of the same cells (`graph_key`, `basis`):


```python
sm_h = tl.shift_map(adata, model, graph_key="connectivities_harmony", n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm_h, basis="X_umap_harmony");
```


    
![png](scc_cacoa_files/output_42_0.png)
    


Per cell type, the group test of each map: the density map and the shift map on the preprint's graph, then the shift map on
the Harmony graph.


```python
pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
pl.map_summary_plot(adata, sm_h);
```


    
![png](scc_cacoa_files/output_44_0.png)
    



    
![png](scc_cacoa_files/output_44_1.png)
    



    
![png](scc_cacoa_files/output_44_2.png)
    


#### Gene programs

Gene programs group the genes whose changes follow the same pattern over the map. We take the 1,000 genes changed in the most
cells and cluster their effects (log fold changes) by their correlation over the cells, each cell weighted by the precision of
its estimate, into 10 programs (as in R). Clustering the effects rather than the z-scores keeps the statistical power, which is
high for every gene in well-sampled regions, out of the similarity. The programs are numbered from the most localized (program 1)
to the broadest; they are found and described on the same data, so they are descriptive.


```python
programs, _ = tl.gene_programs(adata, model, shift_map=sm, max_genes=1000)
pl.program_scores(adata, programs);
```


    
![png](scc_cacoa_files/output_46_0.png)
    


Per program, its genes most correlated with the program's score:


```python
programs.top_genes()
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
      <th>localization</th>
      <th>top_genes</th>
    </tr>
    <tr>
      <th>program</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>P1</th>
      <td>62</td>
      <td>0.8348</td>
      <td>RPL23A, RPL18A, RPS2, RPL31, RPL21, EEF1D</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>109</td>
      <td>0.6044</td>
      <td>ANKRD22, GRINA, FAM26F, ZNF706, GNB4, CD81</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>61</td>
      <td>0.5761</td>
      <td>IGSF8, KLK11, PSMB8, BAIAP2, ANO1, EMP2</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>266</td>
      <td>0.4433</td>
      <td>YWHAZ, TRIM29, PER2, SH3GL1, JUND, SIK1</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>76</td>
      <td>0.3566</td>
      <td>PLA2G4E, ITPKC, NDEL1, CMIP, TLE3, LGALSL</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>115</td>
      <td>0.2982</td>
      <td>ACTR3, PSMA5, TAP1, SLC25A25, PSMB10, CNDP2</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>65</td>
      <td>0.2898</td>
      <td>IFFO2, ACTN4, TMEM154, PKP1, GPC1, MACF1</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>71</td>
      <td>0.1928</td>
      <td>ERRFI1, TIPARP, WNT7B, AC025335.1, FOXQ1, ERF</td>
    </tr>
    <tr>
      <th>P9</th>
      <td>114</td>
      <td>0.1501</td>
      <td>TXNDC17, GJB2, TUFM, CLCA2, KRT6B, AGTRAP</td>
    </tr>
    <tr>
      <th>P10</th>
      <td>61</td>
      <td>0.1169</td>
      <td>AP2M1, PKM, BSG, SERINC2, PSMB5, PSMA7</td>
    </tr>
  </tbody>
</table>
</div>



The programs separate the two compartments. P1, ribosomal-protein genes (`RPL23A`, `RPL18A`, `RPS2`), is higher in the tumor
keratinocytes and lower in the macrophages and the CD1C dendritic cells. P2, P3 and P6 rise in the myeloid cells (P3 and P6 also in
the T cells and the fibroblasts) and hold interferon-induced and antigen-processing genes (`ANKRD22`, `PSMB8`, `TAP1`). P4, P5, P7
and P8 are lower in the tumor keratinocytes, P9 and P10 higher, P9 with the genes of activated keratinocytes `KRT6B` and `GJB2`.
The programs and their order are those of R.

To test the programs, the split-sample test finds them on a random half of the samples and tests each on the other half:


```python
split = tl.gene_program_split_test(adata, model, n_programs=8, n_permutations=N_PERM, n_cores=N_CORES)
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
      <td>23803</td>
      <td>0.994539</td>
      <td>2.644364</td>
      <td>0.029</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>117</td>
      <td>23803</td>
      <td>0.914255</td>
      <td>2.443243</td>
      <td>0.029</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>88</td>
      <td>23803</td>
      <td>0.984036</td>
      <td>2.235728</td>
      <td>0.029</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>160</td>
      <td>23803</td>
      <td>0.990884</td>
      <td>2.353737</td>
      <td>0.029</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>73</td>
      <td>23803</td>
      <td>0.987060</td>
      <td>2.639041</td>
      <td>0.029</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>84</td>
      <td>23803</td>
      <td>0.896442</td>
      <td>2.134076</td>
      <td>0.029</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>226</td>
      <td>23803</td>
      <td>1.000000</td>
      <td>2.960141</td>
      <td>0.029</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>119</td>
      <td>23803</td>
      <td>0.986094</td>
      <td>2.334623</td>
      <td>0.029</td>
    </tr>
  </tbody>
</table>
</div>

On the test half, all eight programs are called in 89-100 % of the tested cells (`called`), and the group-level p-value is 0.029
for each of them.

## Differential expression and its function

Here we run pseudobulk limma-voom with the pairing as a random intercept per patient (one within-patient correlation per cell type),
with the unpaired model and with the patient as a fixed factor:


```python
de = tl.de_per_cell_type(adata, model, method="limma-voom")
de_unpaired = tl.de_per_cell_type(adata, "~ condition", "condition", sample_meta=meta, method="limma-voom")
de_fixed = tl.de_per_cell_type(adata, "~ condition + patient", "condition", sample_meta=meta, method="limma-voom")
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



The number of DE genes (adjusted p < 0.05) per cell type under the three models:


```python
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




```python
pl.de_counts(de);
```


    
![png](scc_cacoa_files/output_56_0.png)
    



```python
pl.volcano(de, "Fibroblast");
```


    
![png](scc_cacoa_files/output_57_0.png)
    


Gene-set enrichment (GSEA of the GO biological processes on the signed DE z-scores):


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
![png](scc_cacoa_files/output_59_0.png)
    


The top gene sets of the fibroblasts:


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



## Robustness

### Single samples

The fit diagnostics show, for each sample and cell type, how far the sample lies from the fit (left) and how much leaving it out
moves the estimate (right), colored by the median UMI count. Patterns to look for: a row with many dark tiles (one sample driving
several results), a column (a cell type fit poorly), or a gradient along the color (a technical covariate missing from the model).


```python
pl.fit_diagnostics(sh, meta, variable="median.umi");
```


    
![png](scc_cacoa_files/output_63_0.png)
    


The normal skin of patient P10 lies far from the other normal samples in the keratinocyte states and moves their shifts; the
melanocyte shift rests mostly on one tumor (P2's).


```python
pl.fit_diagnostics(comp, meta, variable="median.umi");
```


    
![png](scc_cacoa_files/output_65_0.png)
    


The sample distances left after the condition is removed, colored by the technical summaries:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition"])
for col in ["median.umi", "n.cells"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition"])
```


    
![png](scc_cacoa_files/output_67_0.png)
    



    
![png](scc_cacoa_files/output_67_1.png)
    


### Other models

Here we refit the shifts and the composition with the technical summaries added to the paired model:


```python
models = {"current": model.formula, "unpaired": "~ condition", "patient as a factor": "~ condition + patient",
          "plus n.cells": "~ condition + n.cells + (1 | patient)", "plus median.umi": "~ condition + median.umi + (1 | patient)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](scc_cacoa_files/output_69_0.png)
    



```python
csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "patient as a factor"},
                                         n_permutations=N_PERM, current=comp, exclude_types="TSK")
pl.sensitivity(csens);
```


    
![png](scc_cacoa_files/output_70_0.png)
    


## Summary

- Tumor against normal skin is a strong contrast in almost every population, led by the keratinocyte states.
- The patient pairing is a large second source of variation: as a grouping term it sharpens the composition test (7 cell types
  against 2), for the expression shifts it leaves the estimates unchanged and raises the smallest attainable p-value, and as a
  fitted factor it spends most of the degrees of freedom.
- In the DE, the random intercept per patient finds more genes than the unpaired model.
