# Pulmonary fibrosis: IPF against control lungs (Habermann et al. 2020)

Habermann et al. (2020, Science Advances) profiled lungs of pulmonary fibrosis patients and of organ donors by scRNA-seq. As in the
Cacoa preprint, the idiopathic pulmonary fibrosis (IPF) lungs and the controls are kept: 22 samples (12 IPF, 10 control) and about
89,000 cells in 31 populations of the paper's annotation. The lungs were processed at two sites. The R version of this notebook
(`pf_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a covariate that **cannot** be adjusted for: the age is almost aliased with the diagnosis, and the model report says what an
  adjustment would rest on;
- a covariate that is strong in the data but harmless: the processing site, balanced between the arms;
- the dependence of the **cluster-free maps on the cell graph**: on the alignment graph of the preprint the density map misses
  populations that some lungs lack, on a Harmony graph of the same cells it finds them;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.


```python
import anndata
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = 16, 999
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
adata
```




    AnnData object with n_obs × n_vars = 89326 × 24457
        obs: 'sample', 'cell_type', 'Diagnosis'
        uns: 'sample_meta', 'source'
        obsm: 'X_umap', 'X_umap_harmony'
        obsp: 'connectivities', 'connectivities_harmony'
        layers: None (.X)




```python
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


    
![png](pf_cacoa_files/output_5_0.png)
    


## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the two arms:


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

The covariate screen tests each covariate against the sample-to-sample expression distances of every cell type, alone and
adjusted for the others:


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
    


The variance partition: the part of the between-sample variation only the diagnosis, the site or the age explains, and the shared
part.


```python
parts = tl.variance_partition(adata, ["Diagnosis", "Processing_site", "Age"], sample_meta=meta)
pl.variance_partition(parts);
```


    
![png](pf_cacoa_files/output_13_0.png)
    


The sample maps: the samples in two dimensions (MDS of their distances), for all cell types together and for the composition.


```python
D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="Diagnosis", shape_by="Processing_site", title="all cell types");
```


    
![png](pf_cacoa_files/output_15_0.png)
    



```python
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="Diagnosis", shape_by="Processing_site", title="composition");
```


    
![png](pf_cacoa_files/output_16_0.png)
    


Colored by the age, the samples order along the same axis as the diagnosis: the aliasing again.


```python
pl.sample_map(D, meta, color_by="Age", shape_by="Diagnosis", title="all cell types");
```


    
![png](pf_cacoa_files/output_18_0.png)
    


Metadata separation: every usable column of the sample table against the expression distances combined over all cell types
(the screen's "all cell types" row, each column alone).


```python
sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
![png](pf_cacoa_files/output_20_0.png)
    


### Setting the model

The model contains the diagnosis only; every analysis below takes it in place of a formula.


```python
model = tl.set_model(adata, "~ Diagnosis", "Diagnosis", sample_meta=meta)
model
```




    Model: ~ Diagnosis
    Test: Diagnosis: IPF vs Control  (reference 'Control': matched a control-like name; to change: test = "Diagnosis: Control vs IPF")
           unadjusted; permutations: block (646,646 distinct); 22 of 22 samples can change their value; smallest p-value 0.001
           shift > 0: IPF samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 22 used.   Issues: none



Could the age be adjusted for? The age-adjusted model's report:


```python
tl.set_model(adata, "~ Diagnosis + Age", "Diagnosis", sample_meta=meta)
```




    Model: ~ Diagnosis + Age
    Test: Diagnosis: IPF vs Control  (reference 'Control': matched a control-like name; to change: test = "Diagnosis: Control vs IPF")
           adjusted for Age; permutations: freedman-lane (> 10 million distinct); 21 of 21 samples can change their value; smallest p-value 0.001
           shift > 0: IPF samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 21 used.   Issues: 1 warning
      warning: test 'Diagnosis': 11 of 12 'IPF' samples have 'Age' above the range of 'Control' (17-54): adjusted for 'Age', the Diagnosis effect there rests on a fitted trend of 'Age' beyond the values observed in 'Control' -> compare with the samples in the common range of 'Age'



Adjusted for age, the IPF effect would be estimated from a straight-line age trend continued beyond the controls' ages (11 of
the 12 IPF lungs are older than every control). The notebook keeps the diagnosis-only model; the age-adjusted fit appears in the
robustness section as a check.

## Composition

### Cluster-based


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);
```


    
![png](pf_cacoa_files/output_27_0.png)
    


Five epithelial populations change (filled points, adjusted p < 0.05): the basal, `SCGB3A2+` and aberrant basaloid
`KRT5-/KRT17+` cells expand in IPF, the AT1 and transitional AT2 cells contract. The alveolar epithelium is lost and airway-type
epithelium takes its place, as in the paper. The contrast tree and the predicted proportions are two other views of the same fit:


```python
pl.contrast_tree(comp);
```


    
![png](pf_cacoa_files/output_29_0.png)
    



```python
pl.predicted_composition(comp);
```


    
![png](pf_cacoa_files/output_30_0.png)
    


### Cluster-free

The density map in diffusion neighborhoods of the cell graph: the density change (log2 fold change), its z-score against the pooled
null and the adjusted z-score.


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
![png](pf_cacoa_files/output_32_0.png)
    


No region passes the threshold (no outlines), although the composition calls the basal, `SCGB3A2+`, `KRT5-/KRT17+`, AT1 and
transitional AT2 changes clearly. The map points the right way, but the per-cell effects are far smaller than the compositional
fold changes.

#### The map depends on the graph

On the preprint's alignment graph the map points the right way but calls little: the alignment links each lung's cells to
populations that lung lacks, so a neighborhood of an IPF-emergent population spreads into other cell types. The same test on the
Harmony graph of the same cells (`graph_key`, `basis`):


```python
dm_h = tl.density_map(adata, model, graph_key="connectivities_harmony", n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm_h, basis="X_umap_harmony");
```


    
![png](pf_cacoa_files/output_35_0.png)
    


On the Harmony graph the map calls the region of the basal, `KRT5-/KRT17+` and `SCGB3A2+` cells, in agreement with the
composition, and two small myeloid regions (part of the dendritic cells and a group of macrophages) that the composition, working
on whole cell types, does not see. A cluster-free map is only as good as the graph: a graph that integrates samples aggressively
can hide a population that only some samples have.

## Expression shifts

### Cluster-based

The size of each cell type's shift from the distance model, its significance from gsd; the margin counts the genes changed at a
gene-level FDR of 10 %.


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);
```


    
![png](pf_cacoa_files/output_38_0.png)
    


The genes behind the shifts of the cell types that change most (dots: changed at a gene-level FDR of 10 %, size |z|, color the
log2 fold change):

18 of the 30 tested cell types shift significantly (R: 19; the fibroblasts are at the threshold, adjusted p 0.052 here). The
largest shifts are in the epithelium and the endothelium; the stromal and myeloid populations shift less, the lymphocytes not at
all.


```python
pl.shift_genes(gs);
```


    
![png](pf_cacoa_files/output_41_0.png)
    


The dispersion change (`effect="var"`) and one cell type in detail:


```python
pl.expression_shifts(sh, effect="var");
```


    
![png](pf_cacoa_files/output_43_0.png)
    



```python
pl.shift_detail(sh, "Transitional AT2", meta);
```


    
![png](pf_cacoa_files/output_44_0.png)
    


### Cluster-free

`keep_genes=True` keeps the per-gene evidence of the map, for the gene programs below.


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
pl.shift_map(adata, sm);
```


    
![png](pf_cacoa_files/output_47_0.png)
    


Per cell type, both maps are summarized by a group-level permutation test of the type's mean statistic (the label gives the
share of the type's cells called):


```python
pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
```


    
![png](pf_cacoa_files/output_49_0.png)
    



    
![png](pf_cacoa_files/output_49_1.png)
    


The density map calls no cell type on this graph. The shift map calls 25 of the 31 cell types (R: 26), most of them in nearly
all of their cells; the T, NK and B cells, the mast cells, the plasmacytoid dendritic cells and the proliferating T cells are not
called.

#### Gene programs

Which genes change together, and where: the genes changed in the shift map, clustered into programs by the correlation of their
changes over the cells. Each program has a score per cell and member genes; programs found and described on the same data are
descriptive. The 1,000 genes changed in the most cells are clustered (`max_genes`): genes changed in only a few cells add noise
rather than structure. Python clusters the genes by the precision-weighted correlation of their changes and scores the programs by
the precision-weighted mean change, so its programs are not those of R's `estimateGenePrograms()`; the broad picture is the same.


```python
programs, _ = tl.gene_programs(adata, model, shift_map=sm, max_genes=1000, n_programs=15)
pl.program_scores(adata, programs);
```


    
![png](pf_cacoa_files/output_52_0.png)
    


The first programs are broad: P1 and P2 are up in IPF in most populations, P3 and P4 down outside the epithelium. The genes
of each program, changed in the largest share of the cells first:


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
      <th>0</th>
      <td>HIST1H1E</td>
      <td>P1</td>
      <td>0.931744</td>
      <td>4.100913</td>
    </tr>
    <tr>
      <th>1</th>
      <td>RBM3</td>
      <td>P1</td>
      <td>0.911672</td>
      <td>3.808501</td>
    </tr>
    <tr>
      <th>3</th>
      <td>MLEC</td>
      <td>P1</td>
      <td>0.843338</td>
      <td>3.544008</td>
    </tr>
    <tr>
      <th>8</th>
      <td>TYMP</td>
      <td>P1</td>
      <td>0.824351</td>
      <td>3.540800</td>
    </tr>
    <tr>
      <th>11</th>
      <td>CFL1</td>
      <td>P1</td>
      <td>0.779919</td>
      <td>3.380710</td>
    </tr>
    <tr>
      <th>...</th>
      <td>...</td>
      <td>...</td>
      <td>...</td>
      <td>...</td>
    </tr>
    <tr>
      <th>268</th>
      <td>QSOX1</td>
      <td>P9</td>
      <td>0.577760</td>
      <td>2.665833</td>
    </tr>
    <tr>
      <th>427</th>
      <td>RBL2</td>
      <td>P9</td>
      <td>0.537884</td>
      <td>2.427976</td>
    </tr>
    <tr>
      <th>453</th>
      <td>FLYWCH2</td>
      <td>P9</td>
      <td>0.532824</td>
      <td>2.627944</td>
    </tr>
    <tr>
      <th>472</th>
      <td>DECR1</td>
      <td>P9</td>
      <td>0.528446</td>
      <td>2.203423</td>
    </tr>
    <tr>
      <th>482</th>
      <td>PIGH</td>
      <td>P9</td>
      <td>0.526666</td>
      <td>2.290622</td>
    </tr>
  </tbody>
</table>
<p>120 rows × 4 columns</p>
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
      <td>227</td>
      <td>35453</td>
      <td>0.424139</td>
      <td>1.510359</td>
      <td>0.005</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>155</td>
      <td>35453</td>
      <td>0.303303</td>
      <td>1.263837</td>
      <td>0.005</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>131</td>
      <td>35453</td>
      <td>0.568950</td>
      <td>1.987008</td>
      <td>0.005</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>43</td>
      <td>35453</td>
      <td>0.379799</td>
      <td>1.529278</td>
      <td>0.005</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>186</td>
      <td>35453</td>
      <td>0.516825</td>
      <td>1.882743</td>
      <td>0.005</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>85</td>
      <td>35453</td>
      <td>0.424139</td>
      <td>1.522838</td>
      <td>0.005</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>82</td>
      <td>35453</td>
      <td>0.374750</td>
      <td>1.240662</td>
      <td>0.010</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>91</td>
      <td>35453</td>
      <td>0.484811</td>
      <td>1.612771</td>
      <td>0.005</td>
    </tr>
  </tbody>
</table>
</div>



All eight programs found on the discovery half replicate on the test half: a group-level p-value of 0.005 for each, and
calls in 10-50 % of the tested cells.

## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted; its counts follow the statistical power,
which is why the shift plot shows them only as a margin. Pseudobulk limma-voom on the same model:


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


    
![png](pf_cacoa_files/output_60_0.png)
    



```python
pl.volcano(de, "Transitional AT2");
```


    
![png](pf_cacoa_files/output_61_0.png)
    


Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type (red: up in IPF).


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
![png](pf_cacoa_files/output_63_0.png)
    


Up in IPF (red) are adhesion, migration, morphogenesis and tissue-remodeling terms, strongest in the AT2, transitional AT2,
ciliated and myofibroblast columns. Down in IPF (blue) are cytoplasmic translation and mitochondrial respiration (ATP synthesis,
NADH dehydrogenase) terms in the epithelium and the fibroblasts. R's notebook shows the same with fgsea.

## Robustness

How much each sample moves each shift when it is left out:


```python
pl.sample_influence(sh, meta);
```


    
![png](pf_cacoa_files/output_66_0.png)
    


The fit diagnostics: each sample's residual in each cell type and its influence on the estimate, for the shifts and the
composition.


```python
pl.fit_diagnostics(sh, meta);
```


    
![png](pf_cacoa_files/output_68_0.png)
    



```python
pl.fit_diagnostics(comp, meta);
```


    
![png](pf_cacoa_files/output_69_0.png)
    


The sample distances left after the diagnosis is removed, colored by covariates the model leaves out:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["Diagnosis"])
for col in ["Processing_site", "Tobacco", "Age"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="Diagnosis", title="residual after the model", adjusted=["Diagnosis"])
```


    
![png](pf_cacoa_files/output_71_0.png)
    



    
![png](pf_cacoa_files/output_71_1.png)
    



    
![png](pf_cacoa_files/output_71_2.png)
    


The processing site still structures the residual distances (adjusted R² 0.10): it is balanced between the arms, so it widens
the within-arm spread without biasing the comparison. Smoking and the age do not.

The shifts refitted under alternative adjustment sets:


```python
models = {"current": model.formula, "plus Processing_site": "~ Diagnosis + Processing_site", "plus Age": "~ Diagnosis + Age",
          "plus percent.mt": "~ Diagnosis + percent.mt", "plus site and Age": "~ Diagnosis + Processing_site + Age"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](pf_cacoa_files/output_74_0.png)
    


Adjusting for the site keeps the picture; adjusting for the age leaves almost nothing significant. That is not evidence that the
IPF effect is an age effect: with this design, "IPF at equal age" is estimated from almost no information.


```python
csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "plus site and Age"},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);
```


    
![png](pf_cacoa_files/output_76_0.png)
    


The AT1, basal and `SCGB3A2+` loadings are stable: significant with the site and with the mitochondrial fraction in the model,
and not with the age, for the same reason as above.

## Summary

- IPF lung differs from control lung in expression in most epithelial populations and the endothelium, not in the lymphocytes
  (18 of 30 cell types shift).
- The composition shows the expansion of the basal, secretory and aberrant basaloid epithelium and the loss of AT1 and
  transitional AT2 cells.
- The density map depends on the graph: on the preprint's alignment it misses the IPF-emergent populations, on a Harmony graph it
  finds them.
- The processing site is strong in the data but balanced; the age is aliased with the diagnosis and cannot be adjusted for.
- The gene programs are broad and replicate on held-out samples; enrichment points to adhesion and migration up, translation and
  respiration down in IPF.


```python
import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}
```




    {'cacoa': '0.0.1',
     'numpy': '2.5.5',
     'pandas': '3.1.1',
     'scipy': '1.18.1',
     'anndata': '0.13.4'}


