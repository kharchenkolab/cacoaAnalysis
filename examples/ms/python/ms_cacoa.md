# Multiple sclerosis: lesion against control cortex (Schirmer et al. 2019)

Schirmer et al. (2019, Nature) profiled nuclei (snRNA-seq) from cortical lesions of multiple sclerosis (MS) patients and from
control cortex. As in the Cacoa preprint: 21 samples (12 MS, 9 control) and 46,340 nuclei in 19 populations, with the study's
condition-specific labels merged. The R version of this notebook (`ms_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- **batches nested in the diagnosis**: the capture and sequencing batches are the strongest structure in the data and most of
  them hold one diagnosis only; the diagnosis is compared within batches and with a random intercept per batch;
- a covariate that refines the tested one (`stage`), tested as two contrasts against control;
- a cluster-free finding the cell types miss: a reactive tail of the astrocytes;
- gene programs, differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.


```python
import anndata
import numpy as np
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = 16, 999
```

## Initialization

`prepare_ms_inputs.R` builds the input from the preprint's Conos object: raw counts in `X`, the sample and cell type in `obs`, the
Conos UMAP and graph in `obsm["X_umap"]` and `obsp["connectivities"]`, a Harmony UMAP and graph of the same cells (not used here),
and the sample table in `uns["sample_meta"]`.


```python
adata = anndata.read_h5ad("ms_inputs.h5ad")
meta = adata.uns["sample_meta"]
meta["diagnosis"] = pd.Categorical(meta["diagnosis"], ["Control", "MS"])   # the reference level first, as R
adata.obs["diagnosis"] = pd.Categorical(adata.obs["sample"].map(meta["diagnosis"]).astype(str), ["Control", "MS"])
adata
```




    AnnData object with n_obs × n_vars = 46340 × 31590
        obs: 'sample', 'cell_type', 'diagnosis'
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
      <th>diagnosis</th>
      <th>stage</th>
      <th>age</th>
      <th>sex</th>
      <th>region</th>
      <th>Capbatch</th>
      <th>Seqbatch</th>
      <th>RIN</th>
      <th>PMI</th>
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
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>1_A4</th>
      <td>MS</td>
      <td>Acute/Chronic active</td>
      <td>35</td>
      <td>female</td>
      <td>motor-premotor</td>
      <td>CAP1</td>
      <td>SEQ1</td>
      <td>7.0</td>
      <td>9</td>
      <td>2905</td>
      <td>1707.0</td>
    </tr>
    <tr>
      <th>1_A9</th>
      <td>MS</td>
      <td>Chronic inactive</td>
      <td>55</td>
      <td>male</td>
      <td>temporal</td>
      <td>CAP3</td>
      <td>SEQ2</td>
      <td>7.1</td>
      <td>16</td>
      <td>3362</td>
      <td>1889.0</td>
    </tr>
    <tr>
      <th>2_B4</th>
      <td>Control</td>
      <td>Control</td>
      <td>82</td>
      <td>male</td>
      <td>motor-premotor</td>
      <td>CAP1</td>
      <td>SEQ1</td>
      <td>8.5</td>
      <td>21</td>
      <td>2644</td>
      <td>1710.5</td>
    </tr>
    <tr>
      <th>2_B9</th>
      <td>MS</td>
      <td>Chronic inactive</td>
      <td>53</td>
      <td>male</td>
      <td>parietal</td>
      <td>CAP3</td>
      <td>SEQ2</td>
      <td>7.0</td>
      <td>13</td>
      <td>1647</td>
      <td>3199.0</td>
    </tr>
    <tr>
      <th>25G_P3C1</th>
      <td>Control</td>
      <td>Control</td>
      <td>35</td>
      <td>male</td>
      <td>parietal</td>
      <td>CAP5</td>
      <td>SEQ3</td>
      <td>6.8</td>
      <td>22</td>
      <td>2487</td>
      <td>4510.0</td>
    </tr>
    <tr>
      <th>3_C4</th>
      <td>MS</td>
      <td>Acute/Chronic active</td>
      <td>50</td>
      <td>female</td>
      <td>motor-premotor</td>
      <td>CAP1</td>
      <td>SEQ1</td>
      <td>8.9</td>
      <td>22</td>
      <td>2175</td>
      <td>1835.0</td>
    </tr>
    <tr>
      <th>371G_A3D3</th>
      <td>MS</td>
      <td>Acute/Chronic active</td>
      <td>40</td>
      <td>male</td>
      <td>prefrontal</td>
      <td>CAP5</td>
      <td>SEQ3</td>
      <td>7.9</td>
      <td>27</td>
      <td>3178</td>
      <td>2600.0</td>
    </tr>
    <tr>
      <th>4_A5</th>
      <td>Control</td>
      <td>Control</td>
      <td>61</td>
      <td>female</td>
      <td>prefrontal</td>
      <td>CAP1</td>
      <td>SEQ1</td>
      <td>7.3</td>
      <td>15</td>
      <td>1174</td>
      <td>2211.5</td>
    </tr>
    <tr>
      <th>4_D9</th>
      <td>MS</td>
      <td>Chronic inactive</td>
      <td>48</td>
      <td>female</td>
      <td>parietal</td>
      <td>CAP3</td>
      <td>SEQ2</td>
      <td>9.1</td>
      <td>21</td>
      <td>554</td>
      <td>1650.0</td>
    </tr>
    <tr>
      <th>5_B5</th>
      <td>MS</td>
      <td>Acute/Chronic active</td>
      <td>51</td>
      <td>female</td>
      <td>temporal</td>
      <td>CAP1</td>
      <td>SEQ1</td>
      <td>9.0</td>
      <td>10</td>
      <td>2200</td>
      <td>1962.5</td>
    </tr>
    <tr>
      <th>5546_BA9</th>
      <td>Control</td>
      <td>Control</td>
      <td>34</td>
      <td>female</td>
      <td>prefrontal</td>
      <td>CAP7</td>
      <td>SEQ5</td>
      <td>8.3</td>
      <td>27</td>
      <td>1795</td>
      <td>4639.0</td>
    </tr>
    <tr>
      <th>5609_BA9</th>
      <td>Control</td>
      <td>Control</td>
      <td>54</td>
      <td>female</td>
      <td>prefrontal</td>
      <td>CAP7</td>
      <td>SEQ5</td>
      <td>8.5</td>
      <td>6</td>
      <td>363</td>
      <td>3196.0</td>
    </tr>
    <tr>
      <th>5787_BA9</th>
      <td>Control</td>
      <td>Control</td>
      <td>39</td>
      <td>male</td>
      <td>prefrontal</td>
      <td>CAP7</td>
      <td>SEQ5</td>
      <td>7.9</td>
      <td>16</td>
      <td>1247</td>
      <td>5097.0</td>
    </tr>
    <tr>
      <th>5981_BA9</th>
      <td>Control</td>
      <td>Control</td>
      <td>44</td>
      <td>female</td>
      <td>prefrontal</td>
      <td>CAP7</td>
      <td>SEQ5</td>
      <td>7.8</td>
      <td>19</td>
      <td>1355</td>
      <td>4358.0</td>
    </tr>
    <tr>
      <th>6_C5</th>
      <td>Control</td>
      <td>Control</td>
      <td>64</td>
      <td>male</td>
      <td>motor-premotor</td>
      <td>CAP1</td>
      <td>SEQ1</td>
      <td>7.5</td>
      <td>18</td>
      <td>2892</td>
      <td>2174.0</td>
    </tr>
    <tr>
      <th>7_D5</th>
      <td>MS</td>
      <td>Acute/Chronic active</td>
      <td>42</td>
      <td>female</td>
      <td>temporal</td>
      <td>CAP2</td>
      <td>SEQ1</td>
      <td>8.7</td>
      <td>11</td>
      <td>3171</td>
      <td>2219.0</td>
    </tr>
    <tr>
      <th>7_G10</th>
      <td>MS</td>
      <td>Acute/Chronic active</td>
      <td>34</td>
      <td>female</td>
      <td>parietal</td>
      <td>CAP4</td>
      <td>SEQ2</td>
      <td>8.9</td>
      <td>12</td>
      <td>3133</td>
      <td>2092.0</td>
    </tr>
    <tr>
      <th>8_E5</th>
      <td>Control</td>
      <td>Control</td>
      <td>68</td>
      <td>male</td>
      <td>prefrontal</td>
      <td>CAP2</td>
      <td>SEQ1</td>
      <td>8.5</td>
      <td>30</td>
      <td>2728</td>
      <td>3809.0</td>
    </tr>
    <tr>
      <th>8_H10</th>
      <td>MS</td>
      <td>Acute/Chronic active</td>
      <td>40</td>
      <td>male</td>
      <td>prefrontal</td>
      <td>CAP4</td>
      <td>SEQ2</td>
      <td>7.6</td>
      <td>27</td>
      <td>2660</td>
      <td>1889.0</td>
    </tr>
    <tr>
      <th>MS200_A303</th>
      <td>MS</td>
      <td>Chronic inactive</td>
      <td>44</td>
      <td>female</td>
      <td>prefrontal</td>
      <td>CAP6</td>
      <td>SEQ4</td>
      <td>9.0</td>
      <td>20</td>
      <td>3524</td>
      <td>2696.0</td>
    </tr>
    <tr>
      <th>MS377_A2D2</th>
      <td>MS</td>
      <td>Acute/Chronic active</td>
      <td>50</td>
      <td>female</td>
      <td>prefrontal</td>
      <td>CAP6</td>
      <td>SEQ4</td>
      <td>8.9</td>
      <td>22</td>
      <td>1146</td>
      <td>2050.5</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.embeddings(adata, ["cell_type", "diagnosis"], titles=["cell type", "diagnosis"]);
```


    
![png](ms_cacoa_files/output_5_0.png)
    


## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the two arms:


```python
pl.design_associations(meta, test="diagnosis");
```


    
![png](ms_cacoa_files/output_7_0.png)
    



```python
pl.design_balance(meta, "diagnosis");
```


    
![png](ms_cacoa_files/output_8_0.png)
    


The batches are the problem: capture batch CAP7 (sequencing batch SEQ5) holds controls only, CAP3, CAP4 and CAP6 (SEQ2, SEQ4)
MS samples only. `stage` is the diagnosis refined and cannot be adjusted for.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample expression distances of every cell type, alone and
adjusted for the others:


```python
covariates = ["diagnosis", "Capbatch", "Seqbatch", "region", "age", "sex", "RIN", "PMI", "n.cells", "median.umi"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);
```


    
![png](ms_cacoa_files/output_10_0.png)
    



```python
pl.covariate_summary(screen, mode="marginal");
```


    
![png](ms_cacoa_files/output_11_0.png)
    


The batches dominate: the capture and the sequencing batch are associated with expression in most cell types and explain
about 15 % of the between-sample variation in the median cell type; the region and the diagnosis follow far behind, and age, sex,
RIN and PMI explain nothing. With 21 samples the partial mode falls back to the marginal test everywhere.

The variance partition: the part of the between-sample variation only the diagnosis, the capture batch or the age explains,
and the shared part.


```python
parts = tl.variance_partition(adata, ["diagnosis", "Capbatch", "age"], sample_meta=meta)
pl.variance_partition(parts);
```


    
![png](ms_cacoa_files/output_14_0.png)
    


The sample maps: the samples in two dimensions (MDS of their distances), for one cell type, all cell types together and the
composition.


```python
D23 = tl.sample_distances(adata)["EN-L2-3"]
pl.sample_map(D23, meta, color_by="Capbatch", shape_by="diagnosis", title="EN-L2-3", dist="cor");   # sample_distances() sets no D.attrs["dist"]
```


    
![png](ms_cacoa_files/output_16_0.png)
    



```python
D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="diagnosis", shape_by="Seqbatch", title="all cell types");
```


    
![png](ms_cacoa_files/output_17_0.png)
    



```python
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="diagnosis", shape_by="Seqbatch", title="composition");
```


    
![png](ms_cacoa_files/output_18_0.png)
    


Metadata separation: every usable column of the sample table against the expression distances combined over all cell types
(the screen's "all cell types" row, each column alone).


```python
sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
![png](ms_cacoa_files/output_20_0.png)
    


### Setting the model

The model contains the diagnosis only; every analysis below takes it in place of a formula. The batches are compared with it in a
section of their own, the other covariates in the robustness section.


```python
model = tl.set_model(adata, "~ diagnosis", "diagnosis", sample_meta=meta)
model
```




    Model: ~ diagnosis
    Test: diagnosis: MS vs Control  (reference 'Control': matched a control-like name; to change: test = "diagnosis: Control vs MS")
           unadjusted; permutations: block (293,930 distinct); 21 of 21 samples can change their value; smallest p-value 0.001
           shift > 0: MS samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 21 used.   Issues: none



## Composition

### Cluster-based


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);
```


    
![png](ms_cacoa_files/output_24_0.png)
    


The excitatory neurons of layers 2-6 and the PV, SV2C and VIP interneurons are depleted in MS, the microglia, phagocytes,
stromal and T cells enriched; the reference set is the glial and vascular populations.

The contrast tree and the predicted proportions are two other views of the same fit:


```python
pl.contrast_tree(comp);
```


    
![png](ms_cacoa_files/output_27_0.png)
    



```python
pl.predicted_composition(comp);
```


    
![png](ms_cacoa_files/output_28_0.png)
    


The samples' own proportions of the cell types that change most:


```python
pl.composition_samples(comp, n_top=12);
```


    
![png](ms_cacoa_files/output_30_0.png)
    


### Cluster-free

The density map in diffusion neighborhoods of the cell graph: the density change (log2 fold change), its z-score against the pooled
null and the adjusted z-score.


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
![png](ms_cacoa_files/output_32_0.png)
    


#### The reactive astrocytes

The preprint singled out a tail of the astrocytes, denser in MS and invisible at the level of the cell type, that expresses the
reactive-astrocyte markers GFAP, CD44 and TNC. The density change on the astrocyte region of the embedding, next to the markers
(log-normalized expression):


```python
ast = adata.obs["cell_type"] == "Astrocytes"
lo, hi = np.quantile(adata.obsm["X_umap"][ast.to_numpy()], [0.002, 0.998], axis=0)
lib = np.asarray(adata.X.sum(axis=1)).ravel()
panels = {"density change (log2 FC)": dm.cells["effect"].reindex(adata.obs_names).to_numpy()}
for g in ["GFAP", "CD44", "TNC"]:
    panels[g] = np.log1p(np.asarray(adata[:, g].X.todense()).ravel() / lib * 1e4)
import matplotlib.pyplot as plt
fig, axes = plt.subplots(2, 2, figsize=(10, 8), dpi=pl.DPI)
for ax, (title, v) in zip(axes.ravel(), panels.items()):
    pl.embedding(adata, v, title=title, symmetric=title.startswith("density"), size=2, ax=ax, show=False)
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1])
```


    
![png](ms_cacoa_files/output_34_0.png)
    


The called tail is where GFAP, CD44 and TNC are expressed most: a reactive state that the astrocytes as a whole do not show
(their per-type test below is not significant).

## Expression shifts

### Cluster-based

The size of each cell type's shift from the distance model, its significance from gsd; the margin counts the genes changed at a
gene-level FDR of 10 %.


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);
```


    
![png](ms_cacoa_files/output_37_0.png)
    


The shifts are small (at most 0.20, EN-PYR) and their significance is borderline: EN-L2-3, OL, the microglia, IN-VIP and
EN-MIX sit at an adjusted p of about 0.04 here and 0.051 in R, with EN-L4, EN-L5-6, the astrocytes and OPC just above 0.05 in
both. The two languages draw different relabelings, and a result this close to the threshold falls on either side. The section on
the batches shows why the test misses by so little.

The genes behind the shifts of the cell types that change most (dots: changed at a gene-level FDR of 10 %, size |z|, color the
log2 fold change):


```python
pl.shift_genes(gs, cell_types=["EN-L2-3", "EN-L4", "IN-VIP", "OL", "Astrocytes", "Microglia"]);
```


    
![png](ms_cacoa_files/output_40_0.png)
    


The dispersion change (`effect="var"`) and one cell type in detail:


```python
pl.expression_shifts(sh, effect="var");
```


    
![png](ms_cacoa_files/output_42_0.png)
    



```python
pl.shift_detail(sh, "EN-L2-3", meta);
```


    
![png](ms_cacoa_files/output_43_0.png)
    


### Cluster-free

`keep_genes=True` keeps the per-gene evidence of the map, for the gene programs below.


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
pl.shift_map(adata, sm);
```


    
![png](ms_cacoa_files/output_45_0.png)
    


Per cell type, the group test of each map: the density map, then the shift map.


```python
pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
```


    
![png](ms_cacoa_files/output_47_0.png)
    



    
![png](ms_cacoa_files/output_47_1.png)
    


#### Gene programs

Which genes change together, and where: the genes changed in the shift map, clustered into programs by the correlation of their
changes over the cells. Each program has a score per cell and member genes; programs found and described on the same data are
descriptive.


```python
programs, _ = tl.gene_programs(adata, model, shift_map=sm, n_programs=15, max_genes=1000)
pl.program_scores(adata, programs);
```


    
![png](ms_cacoa_files/output_49_0.png)
    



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
      <th>33</th>
      <td>ALDOA</td>
      <td>P1</td>
      <td>0.902633</td>
      <td>3.352841</td>
    </tr>
    <tr>
      <th>126</th>
      <td>MAP1A</td>
      <td>P1</td>
      <td>0.800863</td>
      <td>2.987196</td>
    </tr>
    <tr>
      <th>194</th>
      <td>ARL6IP5</td>
      <td>P1</td>
      <td>0.719724</td>
      <td>2.667803</td>
    </tr>
    <tr>
      <th>203</th>
      <td>ATPIF1</td>
      <td>P1</td>
      <td>0.712041</td>
      <td>2.767174</td>
    </tr>
    <tr>
      <th>232</th>
      <td>COX7A2</td>
      <td>P1</td>
      <td>0.684786</td>
      <td>2.563670</td>
    </tr>
    <tr>
      <th>...</th>
      <td>...</td>
      <td>...</td>
      <td>...</td>
      <td>...</td>
    </tr>
    <tr>
      <th>25</th>
      <td>RPS11</td>
      <td>P9</td>
      <td>0.910035</td>
      <td>3.601186</td>
    </tr>
    <tr>
      <th>28</th>
      <td>RPL4</td>
      <td>P9</td>
      <td>0.906733</td>
      <td>3.557596</td>
    </tr>
    <tr>
      <th>45</th>
      <td>RPS13</td>
      <td>P9</td>
      <td>0.883556</td>
      <td>3.388761</td>
    </tr>
    <tr>
      <th>46</th>
      <td>SOD1</td>
      <td>P9</td>
      <td>0.882175</td>
      <td>3.554820</td>
    </tr>
    <tr>
      <th>49</th>
      <td>GNAS</td>
      <td>P9</td>
      <td>0.880427</td>
      <td>3.396495</td>
    </tr>
  </tbody>
</table>
<p>117 rows × 4 columns</p>
</div>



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
      <td>451</td>
      <td>20472</td>
      <td>0.0</td>
      <td>0.133665</td>
      <td>0.050</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>93</td>
      <td>20472</td>
      <td>0.0</td>
      <td>0.091125</td>
      <td>0.165</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>302</td>
      <td>20472</td>
      <td>0.0</td>
      <td>0.038372</td>
      <td>0.190</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>170</td>
      <td>20472</td>
      <td>0.0</td>
      <td>-0.418813</td>
      <td>0.045</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>163</td>
      <td>20472</td>
      <td>0.0</td>
      <td>-0.028335</td>
      <td>0.210</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>435</td>
      <td>20472</td>
      <td>0.0</td>
      <td>0.094924</td>
      <td>0.020</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>238</td>
      <td>20472</td>
      <td>0.0</td>
      <td>0.065531</td>
      <td>0.025</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>148</td>
      <td>20472</td>
      <td>0.0</td>
      <td>0.130899</td>
      <td>0.145</td>
    </tr>
  </tbody>
</table>
</div>



## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted; its counts follow the statistical power,
which is why the shift plot shows them only as a margin. Pseudobulk limma-voom on the same model:


```python
de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["EN-L2-3"].head(10)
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
      <td>COL11A1</td>
      <td>-1.400422</td>
      <td>5.545980</td>
      <td>-6.633835</td>
      <td>9.086041e-07</td>
      <td>0.008456</td>
      <td>-4.910466</td>
      <td>-2.633295</td>
      <td>0.303804</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>STXBP5-AS1</td>
      <td>-1.168883</td>
      <td>7.194955</td>
      <td>-6.488276</td>
      <td>1.275814e-06</td>
      <td>0.008456</td>
      <td>-4.843485</td>
      <td>-2.633295</td>
      <td>0.623331</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>APOD</td>
      <td>1.694296</td>
      <td>3.387663</td>
      <td>6.280299</td>
      <td>2.081252e-06</td>
      <td>0.008824</td>
      <td>4.745370</td>
      <td>2.618799</td>
      <td>0.106002</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>3</th>
      <td>PTPN14</td>
      <td>-0.837594</td>
      <td>5.076656</td>
      <td>-6.039070</td>
      <td>3.694377e-06</td>
      <td>0.008824</td>
      <td>-4.627875</td>
      <td>-2.618799</td>
      <td>0.274049</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>4</th>
      <td>MOB3B</td>
      <td>-0.861575</td>
      <td>6.126668</td>
      <td>-6.017886</td>
      <td>3.886500e-06</td>
      <td>0.008824</td>
      <td>-4.617361</td>
      <td>-2.618799</td>
      <td>0.437363</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>5</th>
      <td>MIR3976HG</td>
      <td>-1.823760</td>
      <td>4.139327</td>
      <td>-6.006499</td>
      <td>3.993958e-06</td>
      <td>0.008824</td>
      <td>-4.611697</td>
      <td>-2.618799</td>
      <td>0.164159</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>6</th>
      <td>HDAC9</td>
      <td>-0.726744</td>
      <td>8.983002</td>
      <td>-5.897030</td>
      <td>5.194802e-06</td>
      <td>0.009837</td>
      <td>-4.556763</td>
      <td>-2.581490</td>
      <td>0.897718</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>7</th>
      <td>AC026167.1</td>
      <td>-1.164791</td>
      <td>3.201385</td>
      <td>-5.709996</td>
      <td>8.163013e-06</td>
      <td>0.013526</td>
      <td>-4.460863</td>
      <td>-2.469608</td>
      <td>0.083855</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>8</th>
      <td>PTCHD4</td>
      <td>-1.358911</td>
      <td>4.878574</td>
      <td>-5.552855</td>
      <td>1.196403e-05</td>
      <td>0.017566</td>
      <td>-4.378242</td>
      <td>-2.374647</td>
      <td>0.219273</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>9</th>
      <td>LINC01202</td>
      <td>-1.584997</td>
      <td>4.624548</td>
      <td>-5.511006</td>
      <td>1.325117e-05</td>
      <td>0.017566</td>
      <td>-4.355916</td>
      <td>-2.374647</td>
      <td>0.193068</td>
      <td>1.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.de_counts(de);
```


    
![png](ms_cacoa_files/output_55_0.png)
    


EN-L2-3 has the most DE genes, then IN-VIP and OL; EN-L4, with 194 genes changed by the gene-level test, has none: the counts
follow the power of each test, not the size of the change.


```python
pl.volcano(de, "EN-L2-3");
```


    
![png](ms_cacoa_files/output_57_0.png)
    


Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type (red: up in MS).


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
![png](ms_cacoa_files/output_59_0.png)
    


The top gene sets of EN-L2-3:


```python
enr.results["EN-L2-3"].head(15)[["term", "size", "NES", "padj"]]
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
      <td>GOBP_CELLULAR_HOMEOSTASIS</td>
      <td>480</td>
      <td>1.520360</td>
      <td>0.157452</td>
    </tr>
    <tr>
      <th>1</th>
      <td>GOBP_MODIFICATION_DEPENDENT_MACROMOLECULE_CATA...</td>
      <td>494</td>
      <td>1.548308</td>
      <td>0.138959</td>
    </tr>
    <tr>
      <th>2</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_PROGRAMMED_CELL_DEATH</td>
      <td>497</td>
      <td>1.596319</td>
      <td>0.116941</td>
    </tr>
    <tr>
      <th>3</th>
      <td>GOBP_PROCESS_UTILIZING_AUTOPHAGIC_MECHANISM</td>
      <td>465</td>
      <td>1.411509</td>
      <td>0.251698</td>
    </tr>
    <tr>
      <th>4</th>
      <td>GOBP_DEFENSE_RESPONSE_TO_OTHER_ORGANISM</td>
      <td>496</td>
      <td>1.436433</td>
      <td>0.232935</td>
    </tr>
    <tr>
      <th>5</th>
      <td>GOBP_NUCLEOBASE_CONTAINING_SMALL_MOLECULE_META...</td>
      <td>434</td>
      <td>1.542366</td>
      <td>0.141879</td>
    </tr>
    <tr>
      <th>6</th>
      <td>GOBP_PROTEASOMAL_PROTEIN_CATABOLIC_PROCESS</td>
      <td>419</td>
      <td>1.766248</td>
      <td>0.040049</td>
    </tr>
    <tr>
      <th>7</th>
      <td>GOBP_POST_TRANSCRIPTIONAL_REGULATION_OF_GENE_E...</td>
      <td>387</td>
      <td>1.549394</td>
      <td>0.138504</td>
    </tr>
    <tr>
      <th>8</th>
      <td>GOBP_MITOCHONDRION_ORGANIZATION</td>
      <td>359</td>
      <td>1.995907</td>
      <td>0.008210</td>
    </tr>
    <tr>
      <th>9</th>
      <td>GOBP_APOPTOTIC_SIGNALING_PATHWAY</td>
      <td>357</td>
      <td>1.748026</td>
      <td>0.043896</td>
    </tr>
    <tr>
      <th>10</th>
      <td>GOBP_REGULATION_OF_PROTEOLYSIS</td>
      <td>357</td>
      <td>1.504846</td>
      <td>0.170660</td>
    </tr>
    <tr>
      <th>11</th>
      <td>GOBP_PURINE_CONTAINING_COMPOUND_METABOLIC_PROCESS</td>
      <td>354</td>
      <td>1.618098</td>
      <td>0.108315</td>
    </tr>
    <tr>
      <th>12</th>
      <td>GOBP_RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS</td>
      <td>374</td>
      <td>2.700544</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>13</th>
      <td>GOBP_PROTEIN_MATURATION</td>
      <td>341</td>
      <td>2.093962</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>14</th>
      <td>GOBP_REGULATION_OF_CELLULAR_RESPONSE_TO_STRESS</td>
      <td>376</td>
      <td>1.561668</td>
      <td>0.132490</td>
    </tr>
  </tbody>
</table>
</div>



Up in MS, in nearly every neuronal and glial type: translation and ribosome biogenesis, the electron transport chain and
chaperone-mediated protein folding, the neuronal stress response of the study.

## The batches

Two of the five sequencing batches hold MS samples only (SEQ2, SEQ4) and one controls only (SEQ5):


```python
pd.crosstab(meta["diagnosis"], meta["Seqbatch"])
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
      <th>Seqbatch</th>
      <th>SEQ1</th>
      <th>SEQ2</th>
      <th>SEQ3</th>
      <th>SEQ4</th>
      <th>SEQ5</th>
    </tr>
    <tr>
      <th>diagnosis</th>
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
      <td>4</td>
      <td>0</td>
      <td>1</td>
      <td>0</td>
      <td>4</td>
    </tr>
    <tr>
      <th>MS</th>
      <td>4</td>
      <td>5</td>
      <td>1</td>
      <td>2</td>
      <td>0</td>
    </tr>
  </tbody>
</table>
</div>



With the grouping term `(1 | Seqbatch)` the diagnosis is relabeled only within batches; with `random_baseline=True` the
composition model fits a random intercept per batch instead.


```python
model_b = tl.set_model(adata, "~ diagnosis + (1 | Seqbatch)", "diagnosis", sample_meta=meta)
model_b
```




    Model: ~ diagnosis + (1 | Seqbatch)
           grouping term (1 | Seqbatch): not fitted; the tested variable is exchanged within its levels
    Test: diagnosis: MS vs Control  (reference 'Control': matched a control-like name; to change: test = "diagnosis: Control vs MS")
           unadjusted; permutations: block within 5 strata (140 distinct); 10 of 21 samples can change their value; smallest p-value 0.0071
           shift > 0: MS samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 21 used.   Issues: 1 warning, 1 note
      warning: only 140 distinct permutations; the smallest attainable p-value is 0.00714 -> fewer strata (grouping terms), or more samples
      note: 'Seqbatch': 3 of 5 levels hold one value of 'diagnosis'; their samples keep it in every relabeling (10 of 21 samples can change their value)




```python
gs_b = tl.expression_shifts(adata, model_b, n_permutations=N_PERM)
sh_b = tl.expression_shifts(adata, model_b, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
print("within sequencing batches"); pl.expression_shifts(sh_b, gsd=gs_b);
```

    within sequencing batches



    
![png](ms_cacoa_files/output_67_1.png)
    


Within batches the same magnitudes become significant in ten cell types: relabeling across batches moves the batch
differences into the null distribution and widens it.


```python
comp_b = tl.composition(adata, model_b, n_randomizations=N_PERM)
comp_r = tl.composition(adata, model_b, n_randomizations=N_PERM, random_baseline=True)
for c, title in [(comp, "all samples"), (comp_b, "within batches"), (comp_r, "random intercept per batch")]:
    print(title); pl.composition(c, center="none");
```

    all samples



    
![png](ms_cacoa_files/output_69_1.png)
    


    within batches



    
![png](ms_cacoa_files/output_69_3.png)
    


    random intercept per batch



    
![png](ms_cacoa_files/output_69_5.png)
    


The share of each cell type's log-ratio variance that lies between the batches, from the random-intercept fit:


```python
comp_r.random["icc"].round(2)
```




    Astrocytes       0.32
    B cells          0.00
    EN-L2-3          0.00
    EN-L4            0.00
    EN-L5-6          0.00
    EN-MIX           0.41
    EN-PYR           0.87
    Endo cells       0.91
    Glia-MIX         0.13
    IN-PV            0.18
    IN-SST           0.00
    IN-SV2C          0.18
    IN-VIP           0.00
    Microglia        0.50
    OL               0.50
    OPC              0.59
    Phagocytes       0.09
    Stromal cells    0.06
    T cells          0.24
    dtype: float64



For the composition it goes the other way: none of the 11 changes remains within batches, and five (EN-L2-3, EN-L4, IN-PV,
IN-SV2C, microglia) with a random intercept per batch. The batch structure inflates one result and hides another, depending on
whether the batch differences end up in the estimate or in the null distribution.

### Without sample 4_D9

One MS sample, `4_D9`, has no upper-layer excitatory neurons (EN-L2-3, EN-L4) and the largest IN-SST share of all samples. The
composition without it:


```python
keep = adata.obs["sample"] != "4_D9"
sub, meta_sub = adata[keep.to_numpy()].copy(), meta.drop(index="4_D9")
comp_x = tl.composition(sub, "~ diagnosis", "diagnosis", sample_meta=meta_sub, n_randomizations=N_PERM)
pl.composition(comp_x);
```


    
![png](ms_cacoa_files/output_74_0.png)
    


### Lesion stage

Each lesion stage against control:


```python
for lvl in ["Acute/Chronic active", "Chronic inactive"]:
    m = tl.set_model(adata, "~ stage", f"stage: {lvl} vs Control", sample_meta=meta)
    g = tl.expression_shifts(adata, m, n_permutations=N_PERM)
    s = tl.expression_shifts(adata, m, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
    print(lvl, "vs Control"); pl.expression_shifts(s, gsd=g)
```

    Acute/Chronic active vs Control



    
![png](ms_cacoa_files/output_76_1.png)
    


    Chronic inactive vs Control



    
![png](ms_cacoa_files/output_76_3.png)
    



```python
pd.crosstab(meta["stage"], meta["Seqbatch"])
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
      <th>Seqbatch</th>
      <th>SEQ1</th>
      <th>SEQ2</th>
      <th>SEQ3</th>
      <th>SEQ4</th>
      <th>SEQ5</th>
    </tr>
    <tr>
      <th>stage</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Acute/Chronic active</th>
      <td>4</td>
      <td>2</td>
      <td>1</td>
      <td>1</td>
      <td>0</td>
    </tr>
    <tr>
      <th>Chronic inactive</th>
      <td>0</td>
      <td>3</td>
      <td>0</td>
      <td>1</td>
      <td>0</td>
    </tr>
    <tr>
      <th>Control</th>
      <td>4</td>
      <td>0</td>
      <td>1</td>
      <td>0</td>
      <td>4</td>
    </tr>
  </tbody>
</table>
</div>



The chronic inactive lesions shift more than the active ones, but with four samples nothing is significant, and all four come
from the MS-only batches SEQ2 and SEQ4: their comparison with the controls is a comparison between batches.

## Robustness

How much each sample moves each shift when it is left out:


```python
pl.sample_influence(sh, meta);
```


    
![png](ms_cacoa_files/output_80_0.png)
    


The sample distances left after the diagnosis is removed, colored by covariates the model leaves out:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["diagnosis"])
for col in ["Seqbatch", "region", "RIN"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="diagnosis", title="residual after the model", adjusted=["diagnosis"])
```


    
![png](ms_cacoa_files/output_82_0.png)
    



    
![png](ms_cacoa_files/output_82_1.png)
    



    
![png](ms_cacoa_files/output_82_2.png)
    


The fit diagnostics: each sample's residual in each cell type and its influence on the estimate, for the shifts and the
composition.


```python
pl.fit_diagnostics(sh, meta);
```


    
![png](ms_cacoa_files/output_84_0.png)
    



```python
pl.fit_diagnostics(comp, meta);
```


    
![png](ms_cacoa_files/output_85_0.png)
    


The shifts refitted under alternative adjustment sets:


```python
models = {"current": model.formula, "plus Seqbatch": "~ diagnosis + Seqbatch", "plus Capbatch": "~ diagnosis + Capbatch",
          "plus region": "~ diagnosis + region", "plus age": "~ diagnosis + age"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](ms_cacoa_files/output_87_0.png)
    


Adjusting for either batch makes the shifts larger, not smaller, because the adjusted contrast is estimated within the mixed
batches; the microglial shift turns slightly negative.


```python
csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "plus Capbatch"},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);
```


    
![png](ms_cacoa_files/output_89_0.png)
    


## Summary

- MS cortex loses upper-layer excitatory neurons and PV, SV2C and VIP interneurons and gains microglia and other immune cells;
  the density map adds a reactive astrocyte tail that the cell types miss.
- The expression shifts are small and diffuse, borderline over all samples and significant in ten types within sequencing batches;
  the neurons and the glia up-regulate translation, oxidative phosphorylation and the heat-shock response.
- The batches are nested in the diagnosis: comparing within them sharpens the expression result and removes the composition
  result, and a random intercept per batch keeps five composition changes. The chronic inactive lesions are confounded with the
  batches.
- Differences from the R notebook: R's collapsed ontology heatmaps are an enrichment dot plot here, and the gene programs use a
  different clustering (precision-weighted correlation), so they are not expected to match R's one to one.


```python
import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}
```




    {'cacoa': '0.0.1',
     'numpy': '2.5.5',
     'pandas': '3.1.1',
     'scipy': '1.18.1',
     'anndata': '0.13.4'}


