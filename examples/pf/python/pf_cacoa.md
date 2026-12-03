# Pulmonary fibrosis: IPF against control lungs (Habermann et al. 2020)

Habermann et al. (2020, Science Advances) profiled lungs of pulmonary fibrosis patients and of organ donors by scRNA-seq. As in the
Cacoa preprint, we keep the idiopathic pulmonary fibrosis (IPF) lungs and the controls: 22 samples (12 IPF, 10 control) and about
89,000 cells in 31 populations of the paper's annotation. The lungs were processed at two sites. The R version of this notebook
(`pf_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a covariate that **cannot** be adjusted for: age is almost aliased with the diagnosis;
- a covariate that is strong in the data but balanced between the arms: the processing site, with the results without and with adjustment for it side by side;
- the dependence of the **cluster-free maps on the cell graph**: the density map on the preprint's alignment graph and on a
  Harmony graph of the same cells;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.


```python
import anndata
import pandas as pd
import matplotlib.pyplot as plt
from cacoa import tl, pl
N_CORES, N_PERM = 8, 999
```

## Initialization

`prepare_pf_inputs.R` builds the input from the preprint's Conos object: raw counts in `X`, the sample and cell type in `obs`, the
Conos UMAP and graph in `obsm["X_umap"]` and `obsp["connectivities"]`, a Harmony UMAP and graph of the same cells
(`X_umap_harmony`, `connectivities_harmony`), and the sample table in `uns["sample_meta"]`.


```python
adata = anndata.read_h5ad("pf_inputs.h5ad")
meta = adata.uns["sample_meta"]
meta["Diagnosis"] = pd.Categorical(meta["Diagnosis"], ['Control', 'IPF'])   # the reference first: as R, for the colors and the contrast
adata.obs["Diagnosis"] = pd.Categorical(adata.obs["sample"].map(meta["Diagnosis"]).astype(str), ['Control', 'IPF'])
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
      <th>Diagnosis</th>
      <th>Processing_site</th>
      <th>Sample_Source</th>
      <th>Chemistry</th>
      <th>Gender</th>
      <th>Age</th>
      <th>Tobacco</th>
      <th>Flowcell_ID</th>
      <th>n.cells</th>
      <th>median.umi</th>
      <th>percent.mt</th>
      <th>seq.saturation</th>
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
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>THD0001</th>
      <td>Control</td>
      <td>TGen</td>
      <td>DNA</td>
      <td>5_prime</td>
      <td>M</td>
      <td>36.0</td>
      <td>Y</td>
      <td>H75C7DRXX</td>
      <td>2218</td>
      <td>11270.0</td>
      <td>4.202246</td>
      <td>69.30</td>
    </tr>
    <tr>
      <th>THD0002</th>
      <td>Control</td>
      <td>TGen</td>
      <td>DNA</td>
      <td>5_prime</td>
      <td>NaN</td>
      <td>40.0</td>
      <td>NaN</td>
      <td>H75C7DRXX</td>
      <td>2647</td>
      <td>8138.0</td>
      <td>3.583093</td>
      <td>53.00</td>
    </tr>
    <tr>
      <th>THD0005</th>
      <td>Control</td>
      <td>TGen</td>
      <td>DNA</td>
      <td>5_prime</td>
      <td>M</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>H75C7DRXX</td>
      <td>3494</td>
      <td>4566.0</td>
      <td>3.975558</td>
      <td>68.10</td>
    </tr>
    <tr>
      <th>TILD001</th>
      <td>IPF</td>
      <td>TGen</td>
      <td>NTI</td>
      <td>5_prime</td>
      <td>M</td>
      <td>65.0</td>
      <td>N</td>
      <td>HWYTFBBXX</td>
      <td>2128</td>
      <td>7156.5</td>
      <td>3.363597</td>
      <td>50.60</td>
    </tr>
    <tr>
      <th>TILD006</th>
      <td>IPF</td>
      <td>TGen</td>
      <td>NTI</td>
      <td>5_prime</td>
      <td>F</td>
      <td>72.0</td>
      <td>Y</td>
      <td>H75C7DRXX</td>
      <td>3313</td>
      <td>5209.0</td>
      <td>4.424607</td>
      <td>39.30</td>
    </tr>
    <tr>
      <th>TILD010</th>
      <td>IPF</td>
      <td>TGen</td>
      <td>NTI</td>
      <td>5_prime</td>
      <td>F</td>
      <td>74.0</td>
      <td>N</td>
      <td>H75C7DRXX</td>
      <td>1584</td>
      <td>5526.0</td>
      <td>4.158644</td>
      <td>28.40</td>
    </tr>
    <tr>
      <th>TILD015</th>
      <td>IPF</td>
      <td>TGen</td>
      <td>NTI</td>
      <td>5_prime</td>
      <td>M</td>
      <td>67.0</td>
      <td>Y</td>
      <td>H75C7DRXX</td>
      <td>6402</td>
      <td>6243.5</td>
      <td>3.412665</td>
      <td>64.25</td>
    </tr>
    <tr>
      <th>TILD028</th>
      <td>IPF</td>
      <td>TGen</td>
      <td>NTI</td>
      <td>5_prime</td>
      <td>F</td>
      <td>54.0</td>
      <td>Y</td>
      <td>H75C7DRXX</td>
      <td>4393</td>
      <td>5084.0</td>
      <td>4.645477</td>
      <td>33.00</td>
    </tr>
    <tr>
      <th>VUHD071</th>
      <td>Control</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>M</td>
      <td>38.0</td>
      <td>Y</td>
      <td>H75C7DRXX</td>
      <td>2195</td>
      <td>3582.0</td>
      <td>6.028051</td>
      <td>24.70</td>
    </tr>
    <tr>
      <th>VUHD65</th>
      <td>Control</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>M</td>
      <td>17.0</td>
      <td>Y</td>
      <td>H5LLNDSXX</td>
      <td>2552</td>
      <td>10526.5</td>
      <td>4.888157</td>
      <td>90.50</td>
    </tr>
    <tr>
      <th>VUHD66</th>
      <td>Control</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>M</td>
      <td>30.0</td>
      <td>Y</td>
      <td>H5LLFDSXX</td>
      <td>2802</td>
      <td>7210.5</td>
      <td>6.333184</td>
      <td>83.50</td>
    </tr>
    <tr>
      <th>VUHD67</th>
      <td>Control</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>F</td>
      <td>30.0</td>
      <td>Y</td>
      <td>H5LLFDSXX</td>
      <td>7612</td>
      <td>6708.5</td>
      <td>4.581390</td>
      <td>71.50</td>
    </tr>
    <tr>
      <th>VUHD68</th>
      <td>Control</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>M</td>
      <td>41.0</td>
      <td>Y</td>
      <td>H5LM5DSXX</td>
      <td>5815</td>
      <td>9263.0</td>
      <td>6.579316</td>
      <td>67.80</td>
    </tr>
    <tr>
      <th>VUHD69</th>
      <td>Control</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>F</td>
      <td>31.0</td>
      <td>N</td>
      <td>HWYTFBBXX</td>
      <td>800</td>
      <td>2771.5</td>
      <td>3.962241</td>
      <td>77.80</td>
    </tr>
    <tr>
      <th>VUHD70</th>
      <td>Control</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>M</td>
      <td>54.0</td>
      <td>Y</td>
      <td>HCKWNDSXX</td>
      <td>1509</td>
      <td>6938.0</td>
      <td>4.507594</td>
      <td>91.60</td>
    </tr>
    <tr>
      <th>VUILD53</th>
      <td>IPF</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>3_prime_V2</td>
      <td>F</td>
      <td>56.0</td>
      <td>Y</td>
      <td>H5LLGDSXX</td>
      <td>1116</td>
      <td>4502.5</td>
      <td>5.240760</td>
      <td>94.90</td>
    </tr>
    <tr>
      <th>VUILD59</th>
      <td>IPF</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>M</td>
      <td>69.0</td>
      <td>N</td>
      <td>H5LM5DSXX</td>
      <td>15142</td>
      <td>6804.0</td>
      <td>6.595235</td>
      <td>61.45</td>
    </tr>
    <tr>
      <th>VUILD60</th>
      <td>IPF</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>M</td>
      <td>59.0</td>
      <td>Y</td>
      <td>H5LM5DSXX</td>
      <td>8463</td>
      <td>7572.0</td>
      <td>9.379491</td>
      <td>77.15</td>
    </tr>
    <tr>
      <th>VUILD61</th>
      <td>IPF</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>M</td>
      <td>66.0</td>
      <td>Y</td>
      <td>HC73FDSXX</td>
      <td>8408</td>
      <td>8780.5</td>
      <td>8.576853</td>
      <td>78.90</td>
    </tr>
    <tr>
      <th>VUILD63</th>
      <td>IPF</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>F</td>
      <td>64.0</td>
      <td>N</td>
      <td>HH7HWDSXX</td>
      <td>2124</td>
      <td>4651.0</td>
      <td>6.564424</td>
      <td>80.90</td>
    </tr>
    <tr>
      <th>VUILD64</th>
      <td>IPF</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>M</td>
      <td>68.0</td>
      <td>N</td>
      <td>H75C7DRXX</td>
      <td>1419</td>
      <td>4229.0</td>
      <td>9.849521</td>
      <td>45.20</td>
    </tr>
    <tr>
      <th>VUILD65</th>
      <td>IPF</td>
      <td>Vanderbilt</td>
      <td>Vanderbilt</td>
      <td>5_prime</td>
      <td>M</td>
      <td>68.0</td>
      <td>N</td>
      <td>H75C7DRXX</td>
      <td>3190</td>
      <td>5734.0</td>
      <td>7.016695</td>
      <td>53.60</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.embeddings(adata, ["cell_type", "Diagnosis"], titles=["cell type", "diagnosis"]);
```


    
![png](pf_cacoa_files/output_4_0.png)
    


IPF cells dominate the ciliated and secretory epithelium, control cells the AT2 cells and part of the macrophages.

## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the arms:


```python
pl.design_associations(meta, test="Diagnosis");
```


    
![png](pf_cacoa_files/output_7_0.png)
    



```python
pl.design_balance(meta, "Diagnosis");
```


    
![png](pf_cacoa_files/output_8_0.png)
    


Age is the problem: the controls are 17-54 years old, the IPF patients 54-74. The processing site, the chemistry and the sex
are balanced between the arms.

### What the covariates explain

Here we test each covariate against the sample-to-sample expression distances of every cell type, alone and adjusted for the
others:


```python
covariates = ["Diagnosis", "Processing_site", "Age", "Gender", "Tobacco", "seq.saturation", "n.cells", "median.umi", "percent.mt"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);
```


    
![png](pf_cacoa_files/output_10_0.png)
    



```python
pl.covariate_summary(screen, mode="marginal");
```


    
![png](pf_cacoa_files/output_11_0.png)
    


The processing site is the strongest covariate, followed by the mitochondrial fraction, the diagnosis and age. The variance
partition splits the between-sample variation into the parts only the diagnosis, the site or age explain, and the shared part:


```python
parts = tl.variance_partition(adata, ["Diagnosis", "Processing_site", "Age"], sample_meta=meta)
pl.variance_partition(parts);
```


    
![png](pf_cacoa_files/output_13_0.png)
    


The sample maps (MDS of the sample distances) for one cell type, all cell types together, and the composition:


```python
D_tat2 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="Transitional AT2")
pl.sample_map(D_tat2, meta, color_by="Processing_site", shape_by="Diagnosis", title="Transitional AT2");
```


    
![png](pf_cacoa_files/output_15_0.png)
    



```python
D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="Diagnosis", shape_by="Processing_site", title="all cell types");
```


    
![png](pf_cacoa_files/output_16_0.png)
    



```python
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="Diagnosis", shape_by="Processing_site", title="composition");
```


    
![png](pf_cacoa_files/output_17_0.png)
    


Colored by age, the samples order along the same axis as the diagnosis:


```python
pl.sample_map(D, meta, color_by="Age", shape_by="Diagnosis", title="all cell types");
```


    
![png](pf_cacoa_files/output_19_0.png)
    


Metadata separation tests every usable column of the sample table on the distances combined over all cell types:


```python
sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
![png](pf_cacoa_files/output_21_0.png)
    


### Setting the model

The model tests the diagnosis. Below, each main result is shown next to the same analysis adjusted for the processing site.


```python
model = tl.set_model(adata, "~ Diagnosis", "Diagnosis", sample_meta=meta)
model
```




    Model: ~ Diagnosis
    Test: Diagnosis: IPF vs Control  (reference 'Control': matched a control-like name; to change: test = "Diagnosis: Control vs IPF")
           unadjusted; permutations: block (646,646 distinct); 22 of 22 samples can change their value; smallest p-value 0.001
           shift > 0: IPF samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 22 used.   Issues: none



Age cannot be added. The report of the age-adjusted model:


```python
tl.set_model(adata, "~ Diagnosis + Age", "Diagnosis", sample_meta=meta)
```




    Model: ~ Diagnosis + Age
    Test: Diagnosis: IPF vs Control  (reference 'Control': matched a control-like name; to change: test = "Diagnosis: Control vs IPF")
           adjusted for Age; permutations: freedman-lane (> 10 million distinct); 21 of 21 samples can change their value; smallest p-value 0.001
           shift > 0: IPF samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 21 used.   Issues: 1 warning
      warning: test 'Diagnosis': 11 of 12 'IPF' samples have 'Age' above the range of 'Control' (17-54): adjusted for 'Age', the Diagnosis effect there rests on a fitted trend of 'Age' beyond the values observed in 'Control' -> compare with the samples in the common range of 'Age'



11 of the 12 IPF lungs are older than every control: adjusted for age, the IPF effect would rest on a straight-line age trend extrapolated beyond the controls' ages.

## Composition

### Cluster-based

Here we estimate the change of each cell type's proportion without and with adjustment for the processing site:


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
comp_site = tl.composition(adata, "~ Diagnosis + Processing_site", "Diagnosis", sample_meta=meta, n_randomizations=N_PERM)
```


```python
fig, axs = plt.subplots(1, 2, figsize=(15, 10))
pl.composition(comp, title="~ Diagnosis", ax=axs[0], show=False)
pl.composition(comp_site, title="~ Diagnosis + Processing_site", ax=axs[1]);
```


    
![png](pf_cacoa_files/output_29_0.png)
    


The basal, `SCGB3A2+` and aberrant basaloid `KRT5-/KRT17+` cells expand in IPF, the AT1 and transitional AT2 cells contract.
Adjusting for the site changes neither the loadings nor which cell types are significant.

The samples behind the loadings (open symbols: samples without cells of the type):


```python
pl.composition_samples(comp, n_top=8, ncols=4, shape_by="Gender", sample_meta=meta);
```


    
![png](pf_cacoa_files/output_31_0.png)
    


The contrast tree and the predicted proportions are two other views of the same fit:


```python
pl.contrast_tree(comp);
```


    
![png](pf_cacoa_files/output_33_0.png)
    



```python
pl.predicted_composition(comp);
```


    
![png](pf_cacoa_files/output_34_0.png)
    


### Cluster-free

The density map in diffusion neighborhoods of the cell graph: the density change (log2 fold change), its z-score against the pooled
null and the adjusted z-score.


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
![png](pf_cacoa_files/output_36_0.png)
    


#### The map depends on the graph

On the preprint's alignment graph the map detects little: the alignment links each lung's cells to populations that lung lacks, so
the neighborhood of an IPF-emergent population spreads into other cell types. Here we run the same test on the Harmony graph of the
same cells (`graph_key`, `basis`), without and with adjustment for the processing site:


```python
dm_h = tl.density_map(adata, model, graph_key="connectivities_harmony", n_permutations=N_PERM, n_cores=N_CORES)
dm_h_site = tl.density_map(adata, "~ Diagnosis + Processing_site", "Diagnosis", sample_meta=meta, graph_key="connectivities_harmony",
                           n_permutations=N_PERM, n_cores=N_CORES)
```


```python
fig, axs = plt.subplots(1, 3, figsize=(18, 5.5))
pl.density_map(adata, dm, panels=("z_adj",), ax=axs[0], titles=["Conos graph, ~ Diagnosis"], show=False)
pl.density_map(adata, dm_h, panels=("z_adj",), basis="X_umap_harmony", ax=axs[1], titles=["Harmony graph, ~ Diagnosis"], show=False)
pl.density_map(adata, dm_h_site, panels=("z_adj",), basis="X_umap_harmony", group_key=None, ax=axs[2],
               titles=["Harmony graph, ~ Diagnosis + Processing_site"]);
```


    
![png](pf_cacoa_files/output_39_0.png)
    


On the Harmony graph the map detects a significant region of the basal, `KRT5-/KRT17+` and `SCGB3A2+` cells, in agreement with the
composition; the site adjustment leaves these regions significant.

## Expression shifts

### Cluster-based

The size of each cell type's shift comes from the distance model, its significance from gsd; the margin counts the genes changed at
a gene-level FDR of 10 %. Here we fit the model without and with adjustment for the processing site:


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
gs_site = tl.expression_shifts(adata, "~ Diagnosis + Processing_site", "Diagnosis", sample_meta=meta, n_permutations=N_PERM)
sh_site = tl.expression_shifts(adata, "~ Diagnosis + Processing_site", "Diagnosis", sample_meta=meta, statistic="distance",
                               n_permutations=N_PERM, min_samp_per_level=2)
```


```python
pl.expression_shifts(sh, gsd=gs);
```


    
![png](pf_cacoa_files/output_43_0.png)
    



```python
fig, axs = plt.subplots(1, 2, figsize=(16, 8))
pl.expression_shifts(sh, gsd=gs, show_genes=False, title="~ Diagnosis", ax=axs[0], show=False)
pl.expression_shifts(sh_site, gsd=gs_site, show_genes=False, title="~ Diagnosis + Processing_site", ax=axs[1]);
```


    
![png](pf_cacoa_files/output_44_0.png)
    


Most epithelial populations and the endothelium shift, the lymphocytes do not; the site-adjusted fit gives the same order.
The genes behind the largest shifts (dots: changed at a gene-level FDR of 10 %, size |z|, color the log2 fold change):


```python
pl.shift_genes(gs);
```


    
![png](pf_cacoa_files/output_46_0.png)
    


The dispersion change (`effect="var"`) and one cell type in detail:


```python
pl.expression_shifts(sh, effect="var");
```


    
![png](pf_cacoa_files/output_48_0.png)
    



```python
pl.shift_detail(sh, "Transitional AT2", meta);
```


    
![png](pf_cacoa_files/output_49_0.png)
    


### Cluster-free

Here we compute the expression-shift map without adjustment for the site, keeping the per-gene evidence (`keep_genes=True`) for the gene
programs below, and with the site-adjusted model:


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
sm_site = tl.shift_map(adata, "~ Diagnosis + Processing_site", "Diagnosis", sample_meta=meta, n_permutations=N_PERM, n_cores=N_CORES)
```


```python
pl.shift_map(adata, sm);
```


    
![png](pf_cacoa_files/output_52_0.png)
    



```python
fig, axs = plt.subplots(1, 2, figsize=(12, 5.5))
pl.shift_map(adata, sm, panels=("z_adj",), ax=axs[0], titles=["~ Diagnosis"], show=False)
pl.shift_map(adata, sm_site, panels=("z_adj",), group_key=None, ax=axs[1], titles=["~ Diagnosis + Processing_site"]);
```


    
![png](pf_cacoa_files/output_53_0.png)
    


The map agrees with the cluster-based result and extends it to the `KRT5-/KRT17+` cells and the disease-associated fibroblast
states, untestable per cell type; the site adjustment does not change it. Per cell type, the group test of each map:


```python
pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
```


    
![png](pf_cacoa_files/output_55_0.png)
    



    
![png](pf_cacoa_files/output_55_1.png)
    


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


    
![png](pf_cacoa_files/output_57_0.png)
    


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
      <td>54</td>
      <td>0.9504</td>
      <td>MATR3.1, CDS2, ZCCHC7, RIN2, RNF13, RARRES1</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>124</td>
      <td>0.9503</td>
      <td>FAM173A, ZDHHC12, DCTN2, TLN1, CCDC124, SPPL2A</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>99</td>
      <td>0.7110</td>
      <td>IRS2, MAP3K5, TMEM63A, STOM, DPYD, RAB8A</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>109</td>
      <td>0.6787</td>
      <td>TRIM22, FCGR2A, CTNNB1, PHLDA3, AKR1B1, B4GALT1</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>86</td>
      <td>0.5850</td>
      <td>ZMAT3, ABCC3, RRBP1, PDLIM4, MPZL2, RRS1</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>76</td>
      <td>0.3738</td>
      <td>TAZ, FLI1, ARRB1, RNPC3, CDKN1B, USF1</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>189</td>
      <td>0.3449</td>
      <td>SLC7A7, SARAF, UBXN1, EIF1, DBNDD2, PHF3</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>128</td>
      <td>0.3423</td>
      <td>MMP7, SAA1, GCLC, MT1X, PLPP5, CYBA</td>
    </tr>
    <tr>
      <th>P9</th>
      <td>67</td>
      <td>0.3365</td>
      <td>C15orf48, PRDX1, G0S2, METTL1, IFI6, LIMS1</td>
    </tr>
    <tr>
      <th>P10</th>
      <td>68</td>
      <td>0.1842</td>
      <td>LDHA, ANKH, MANF, PFN1, CDC42, FAM107B</td>
    </tr>
  </tbody>
</table>
</div>

Most programs span several cell types and split along the compartments of the lung. P2 is higher in the IPF macrophages, ciliated
and secretory cells and lower in the monocytes, the T cells and the AT2 cells (`FAM173A`, `TLN1`); P1 and P2 are tied in
localization and come in the opposite order in R. P3 and P4 are higher in the IPF epithelium, P3 lower in the immune and
endothelial cells, P4 lower in the macrophages. P8 rises in the epithelium and the macrophages and holds `MMP7`, a marker of IPF,
with `SAA1` and the metallothionein `MT1X`. P6 and P7 are lower in IPF, the first most in the T cells, the second in the monocytes
and macrophages; P9 is higher there (`C15orf48`, `G0S2`, `IFI6`).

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
      <td>127</td>
      <td>29060</td>
      <td>0.623675</td>
      <td>1.918685</td>
      <td>0.005</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>104</td>
      <td>29060</td>
      <td>0.708121</td>
      <td>2.377245</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>108</td>
      <td>29060</td>
      <td>0.944597</td>
      <td>2.779574</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>110</td>
      <td>29060</td>
      <td>0.830145</td>
      <td>2.088761</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>139</td>
      <td>29060</td>
      <td>0.727632</td>
      <td>1.982539</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>203</td>
      <td>29060</td>
      <td>0.491535</td>
      <td>1.822927</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>132</td>
      <td>29060</td>
      <td>0.250413</td>
      <td>1.444042</td>
      <td>0.003</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>77</td>
      <td>29060</td>
      <td>0.069270</td>
      <td>1.071110</td>
      <td>0.003</td>
    </tr>
  </tbody>
</table>
</div>

All eight programs found on the discovery half have a group-level p-value of 0.005 or less on the test half (`group_p_min`); most
are also called cell by cell in a large part of the map (`called`, 7-94 % of the tested cells). R draws the same halves and finds
nearly the same programs.

## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted; its counts follow the statistical power.
Here we run pseudobulk limma-voom on the same model:


```python
de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["Transitional AT2"].head(10)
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
      <td>PDLIM3</td>
      <td>4.350143</td>
      <td>3.511947</td>
      <td>9.581881</td>
      <td>5.460202e-08</td>
      <td>0.000549</td>
      <td>5.435634</td>
      <td>3.455757</td>
      <td>0.170898</td>
      <td>0.8</td>
    </tr>
    <tr>
      <th>1</th>
      <td>SCG5</td>
      <td>3.704458</td>
      <td>2.720301</td>
      <td>8.563996</td>
      <td>2.460857e-07</td>
      <td>0.001237</td>
      <td>5.160656</td>
      <td>3.230305</td>
      <td>0.097656</td>
      <td>0.6</td>
    </tr>
    <tr>
      <th>2</th>
      <td>CRIP2</td>
      <td>2.953931</td>
      <td>7.159942</td>
      <td>7.943421</td>
      <td>6.544311e-07</td>
      <td>0.002169</td>
      <td>4.974421</td>
      <td>3.066054</td>
      <td>0.625977</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>3</th>
      <td>DKK3</td>
      <td>4.681394</td>
      <td>3.056559</td>
      <td>7.635131</td>
      <td>1.083223e-06</td>
      <td>0.002169</td>
      <td>4.875884</td>
      <td>3.066054</td>
      <td>0.141602</td>
      <td>0.6</td>
    </tr>
    <tr>
      <th>4</th>
      <td>SPOCK2</td>
      <td>3.828859</td>
      <td>4.081251</td>
      <td>7.621099</td>
      <td>1.108680e-06</td>
      <td>0.002169</td>
      <td>4.871297</td>
      <td>3.066054</td>
      <td>0.130859</td>
      <td>0.8</td>
    </tr>
    <tr>
      <th>5</th>
      <td>LGALS1</td>
      <td>3.933488</td>
      <td>6.121385</td>
      <td>7.527682</td>
      <td>1.294951e-06</td>
      <td>0.002169</td>
      <td>4.840527</td>
      <td>3.066054</td>
      <td>0.411133</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>6</th>
      <td>SEPW1</td>
      <td>1.962414</td>
      <td>9.336084</td>
      <td>7.426366</td>
      <td>1.534500e-06</td>
      <td>0.002189</td>
      <td>4.806690</td>
      <td>3.063350</td>
      <td>0.932617</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>7</th>
      <td>NXN</td>
      <td>1.925878</td>
      <td>4.824170</td>
      <td>7.348915</td>
      <td>1.748695e-06</td>
      <td>0.002189</td>
      <td>4.780489</td>
      <td>3.063350</td>
      <td>0.251953</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>8</th>
      <td>NDNF</td>
      <td>2.230107</td>
      <td>6.337014</td>
      <td>7.158381</td>
      <td>2.419883e-06</td>
      <td>0.002189</td>
      <td>4.714766</td>
      <td>3.063350</td>
      <td>0.550781</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>9</th>
      <td>FBXO2</td>
      <td>2.278479</td>
      <td>4.559148</td>
      <td>7.125101</td>
      <td>2.562438e-06</td>
      <td>0.002189</td>
      <td>4.703098</td>
      <td>3.063350</td>
      <td>0.210938</td>
      <td>1.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.de_counts(de);
```


    
![png](pf_cacoa_files/output_64_0.png)
    



```python
pl.volcano(de, "Transitional AT2");
```


    
![png](pf_cacoa_files/output_65_0.png)
    


Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score; terms grouped by their words, one column per cell type (color: mean NES; size: share of the group's sets significant).


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
![png](pf_cacoa_files/output_67_0.png)
    


## Robustness

### Single samples

The fit diagnostics show, for each sample and cell type, how far the sample lies from the fit (left) and how much leaving it out
moves the estimate (right). Patterns to look for: a row with many dark tiles (one sample driving several results), a column (a
cell type fit poorly), or rows of one color leaning the same way (a covariate missing from the model).


```python
pl.fit_diagnostics(sh, meta, variable="Processing_site");
```


    
![png](pf_cacoa_files/output_69_0.png)
    


The TGen samples lie somewhat further from the fit than the Vanderbilt samples: the site adds spread within the arms, which the
balanced design absorbs. One TGen lung, THD0005, moves several shifts at once by about one standard error.


```python
pl.fit_diagnostics(comp, meta, variable="Processing_site");
```


    
![png](pf_cacoa_files/output_71_0.png)
    


For the composition the residuals are scattered without a site pattern. The sample distances left after the diagnosis is
removed, colored by covariates not included in the model:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["Diagnosis"])
for col in ["Processing_site", "Tobacco", "Age"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="Diagnosis", title="residual after the model", adjusted=["Diagnosis"])
```


    
![png](pf_cacoa_files/output_73_0.png)
    



    
![png](pf_cacoa_files/output_73_1.png)
    



    
![png](pf_cacoa_files/output_73_2.png)
    


### Other models

Here we refit the shifts under alternative adjustment sets:


```python
models = {"current": model.formula, "plus Processing_site": "~ Diagnosis + Processing_site", "plus Age": "~ Diagnosis + Age",
          "plus percent.mt": "~ Diagnosis + percent.mt", "plus site and Age": "~ Diagnosis + Processing_site + Age"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](pf_cacoa_files/output_75_0.png)
    


Adjusting for the site keeps the picture; adjusting for age leaves almost nothing significant. That is not evidence that the
IPF effect is an age effect: with this design, "IPF at equal age" is estimated from almost no information. The same check for the
composition:


```python
csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "plus site and Age"},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);
```


    
![png](pf_cacoa_files/output_77_0.png)
    


## Summary

- IPF lung differs from control lung in expression in most epithelial populations and the endothelium, not in the lymphocytes.
- The composition shows the expansion of basal, secretory and aberrant basaloid epithelium and the loss of AT1 cells.
- The processing site is the strongest covariate but balanced between the arms: the results with and without adjustment for it agree.
- The density map depends on the graph: on the preprint's alignment it misses the IPF-emergent populations, on a Harmony graph it
  finds them.
- Age is aliased with the diagnosis and cannot be adjusted for.
