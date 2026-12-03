# Multiple sclerosis: lesion against control cortex (Schirmer et al. 2019)

Schirmer et al. (2019, Nature) profiled nuclei (snRNA-seq) from cortical lesions of multiple sclerosis (MS) patients and from
control cortex. As in the Cacoa preprint: 21 samples (12 MS, 9 control) and 46,340 nuclei in 19 populations, with the study's
condition-specific labels merged. The R version of this notebook (`ms_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- **batches nested in the diagnosis**: the capture and sequencing batches are the strongest structure in the data and most of
  them hold one diagnosis only; we compare the test without batch control with two ways of controlling for the sequencing batch
  (permutation within batches, and a random intercept per batch);
- a covariate that refines the tested one (`stage`), tested as two contrasts against control;
- a cluster-free finding the cell types miss: a reactive tail of the astrocytes;
- gene programs, differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.


```python
%config InlineBackend.figure_format = "retina"   # twice the pixels, shown at the figure's size: sharp on dense screens
import anndata
import numpy as np
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = 16, 999
```

## Initialization

`prepare_ms_inputs.R` builds the input from the preprint's Conos object: raw counts in `X`, the sample and cell type in `obs`, the
Conos UMAP and graph in `obsm["X_umap"]` and `obsp["connectivities"]`, and the sample table in `uns["sample_meta"]`.


```python
adata = anndata.read_h5ad("ms_inputs.h5ad")
meta = adata.uns["sample_meta"]
meta["diagnosis"] = pd.Categorical(meta["diagnosis"], ["Control", "MS"])   # the reference level first, as R
adata.obs["diagnosis"] = pd.Categorical(adata.obs["sample"].map(meta["diagnosis"]).astype(str), ["Control", "MS"])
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


    
<img src="ms_cacoa_files/output_4_0.png" width="979" />
    


## The model

### The design

We first check, on the sample table alone, how the covariates relate to the diagnosis and to each other:


```python
pl.design_associations(meta, test="diagnosis");
```


    
<img src="ms_cacoa_files/output_6_0.png" width="782" />
    



```python
pl.design_balance(meta, "diagnosis");
```


    
<img src="ms_cacoa_files/output_7_0.png" width="973" />
    


The batches are the problem: capture batch CAP7 (sequencing batch SEQ5) holds controls only, CAP3, CAP4 and CAP6 (SEQ2, SEQ4)
MS samples only. `stage` is the diagnosis refined and cannot be adjusted for.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample expression distances of every cell type:


```python
covariates = ["diagnosis", "Capbatch", "Seqbatch", "region", "age", "sex", "RIN", "PMI", "n.cells", "median.umi"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);
```


    
<img src="ms_cacoa_files/output_9_0.png" width="923" />
    



```python
pl.covariate_summary(screen, mode="marginal");
```


    
<img src="ms_cacoa_files/output_10_0.png" width="758" />
    


The batches dominate: the capture and the sequencing batch are associated with expression in most cell types and explain
about 15 % of the between-sample variation in the median cell type; the region and the diagnosis follow far behind, and age, sex,
RIN and PMI explain nothing. With 21 samples the adjusted (partial) test has too few degrees of freedom.

The variance partition: the share of each cell type's between-sample variation explained only by the diagnosis, only by the
capture batch, only by age, and jointly:


```python
parts = tl.variance_partition(adata, ["diagnosis", "Capbatch", "age"], sample_meta=meta)
pl.variance_partition(parts);
```


    
<img src="ms_cacoa_files/output_12_0.png" width="817" />
    


The sample maps place the samples by their expression distances (one cell type, then all together) and by their composition:


```python
D23 = tl.sample_space(adata, "expression", sample_meta=meta, cell_types="EN-L2-3")
D = tl.sample_space(adata, "expression", sample_meta=meta)
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map([D23, D, Dc], meta, color_by=["Capbatch", "diagnosis", "diagnosis"], shape_by=["diagnosis", "Seqbatch", "Seqbatch"],
              title=["EN-L2-3", "all cell types", "composition"]);
```


    
<img src="ms_cacoa_files/output_14_0.png" width="980" />
    


Metadata separation, each column of the sample table on the distances combined over all cell types:


```python
sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
<img src="ms_cacoa_files/output_16_0.png" width="694" />
    


### Setting the model

Here we test the effect of the *diagnosis*, with `Control` as the reference. The batch models are compared with this one below.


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

We estimate the change in each cell type's abundance relative to the others:


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);
```


    
<img src="ms_cacoa_files/output_20_0.png" width="866" />
    


The excitatory neurons of layers 2-6 and the PV, SV2C and VIP interneurons are depleted in MS, the microglia, phagocytes,
stromal and T cells enriched; the reference set is the glial and vascular populations.

The contrast tree and the predicted proportions are two other views of the same fit:


```python
pl.contrast_tree(comp);
```


    
<img src="ms_cacoa_files/output_23_0.png" width="911" />
    



```python
pl.predicted_composition(comp);
```


    
<img src="ms_cacoa_files/output_24_0.png" width="978" />
    


The samples behind these estimates (women and men as different symbols):


```python
pl.composition_samples(comp, n_top=12, shape_by="sex", sample_meta=meta);
```


    
<img src="ms_cacoa_files/output_26_0.png" width="1010" />
    


### Cluster-free

The density map asks the composition question in diffusion neighborhoods of the cell graph (outlined: significant regions):


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
<img src="ms_cacoa_files/output_28_0.png" width="977" />
    


#### The reactive astrocytes

The preprint singled out a tail of the astrocytes, denser in MS and invisible at the level of the cell type. We zoom in on the
astrocytes and compare the density change with the reactive-astrocyte markers GFAP, CD44 and TNC:


```python
ast = adata.obs["cell_type"] == "Astrocytes"
lo, hi = np.quantile(adata.obsm["X_umap"][ast.to_numpy()], [0.002, 0.998], axis=0)
lib = np.asarray(adata.X.sum(axis=1)).ravel()
panels = {"density change (log2 FC)": dm.cells["effect"].reindex(adata.obs_names).to_numpy()}
for g in ["GFAP", "CD44", "TNC"]:
    panels[g] = np.log1p(np.asarray(adata[:, g].X.todense()).ravel() / lib * 1e4)
fig, axes = pl.figure(7.5, 6.6, ncols=2, nrows=2)
for ax, (title, v) in zip(axes.ravel(), panels.items()):
    pl.embedding(adata, v, title=title, symmetric=title.startswith("density"), size=2, ax=ax, show=False)
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1])
```

    Ignoring fixed x limits to fulfill fixed data aspect with adjustable data limits.


    Ignoring fixed x limits to fulfill fixed data aspect with adjustable data limits.


    Ignoring fixed x limits to fulfill fixed data aspect with adjustable data limits.


    Ignoring fixed x limits to fulfill fixed data aspect with adjustable data limits.



    
<img src="ms_cacoa_files/output_30_4.png" width="661" />
    


The significant tail is where GFAP, CD44 and TNC are expressed most: a reactive state that the astrocytes as a whole do not show
(their per-type test below is not significant).

## Expression shifts

### Cluster-based

We estimate how far each cell type's expression moves between the conditions (the distance model), with its significance from
gsd; the margin counts the genes changed at a gene-level FDR of 10 %:


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);
```


    
<img src="ms_cacoa_files/output_33_0.png" width="868" />
    


The shifts are small (at most 0.20, EN-PYR) and their significance is borderline: EN-L2-3, OL, the microglia, IN-VIP and
EN-MIX sit at an adjusted p of about 0.04 here and 0.051 in R, with EN-L4, EN-L5-6, the astrocytes and OPC just above 0.05 in
both. A result this close to the 0.05 threshold can fall on either side of it. The section on
the batches shows why the test misses by so little.

The genes behind the shifts of six cell types (size: |z|, color: log2 fold change):


```python
pl.shift_genes(gs, cell_types=["EN-L2-3", "EN-L4", "IN-VIP", "OL", "Astrocytes", "Microglia"]);
```


    
<img src="ms_cacoa_files/output_36_0.png" width="568" />
    


The dispersion change asks whether the samples of one condition vary more among themselves; one cell type in detail:


```python
pl.expression_shifts(sh, effect="var");
```


    
<img src="ms_cacoa_files/output_38_0.png" width="820" />
    



```python
pl.shift_detail(sh, "EN-L2-3", meta);
```


    
<img src="ms_cacoa_files/output_39_0.png" width="980" />
    


### Cluster-free

The expression-shift map tests every neighborhood with the same statistic; `keep_genes=True` keeps the per-gene evidence for the
gene programs below.


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
pl.shift_map(adata, sm);
```


    
<img src="ms_cacoa_files/output_41_0.png" width="979" />
    


Per cell type, the group test of each map: the density map, then the shift map.


```python
pl.map_summary_plot(adata, [dm, sm], title=["density map", "expression-shift map"]);
```


    
<img src="ms_cacoa_files/output_43_0.png" width="980" />
    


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


    
<img src="ms_cacoa_files/output_45_0.png" width="930" />
    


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
      <td>74</td>
      <td>0.8105</td>
      <td>CLDN11, GNAO1, SEC14L5, LINC01411, PPP2R2B, GA...</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>103</td>
      <td>0.3654</td>
      <td>LINC00407, CST3, ZNF83, CTD-2277K2.1, NUCB2, M...</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>83</td>
      <td>0.3625</td>
      <td>PTMAP5, BTG1, FTH1, IGSF10, ANKUB1, NCL</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>110</td>
      <td>0.3453</td>
      <td>LINC01106, CCNI, KARS, NDN, NDUFB2, ZNHIT1</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>141</td>
      <td>0.2512</td>
      <td>PTMAP2, TMEM258, COPE, SEPT7P6, PSMB4, NDUFAF3</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>116</td>
      <td>0.2426</td>
      <td>APLP1, EDF1, WDR61, ATP6V1E1, GABARAPL2, FAM127A</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>118</td>
      <td>0.2299</td>
      <td>PSMB6, NACA2, TCEAL8, TRMT10C, RP11-12M9.3, XBP1</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>90</td>
      <td>0.1514</td>
      <td>RPL5P34, AC016739.2, RP11-475C16.1, RPLP1, PLE...</td>
    </tr>
    <tr>
      <th>P9</th>
      <td>68</td>
      <td>0.1387</td>
      <td>ITFG3, GLRX, RP11-262D11.2, SVIP, UFSP2, TPT1</td>
    </tr>
    <tr>
      <th>P10</th>
      <td>97</td>
      <td>0.0790</td>
      <td>TCEAL5, COX6A1P2, UBL5, COX6B1, TRMT112, ATP5G2</td>
    </tr>
  </tbody>
</table>
</div>



P1 is the one program lower in MS: in the oligodendrocytes, with the myelin gene `CLDN11`. The others are higher in MS, again
mostly in the oligodendrocytes, each with another population: P2 in the OPCs, P3 in the astrocytes and the microglia, P7 and P8 in
the microglia, P9 at one end of the astrocytes. P2-P4 are nearly tied in localization and come in another order in R.

Programs found and described on the same data are descriptive. The split-sample test finds programs on one half of the
samples and tests them on the other half:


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
      <td>101</td>
      <td>24191</td>
      <td>0.000000</td>
      <td>1.034697</td>
      <td>0.019</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>112</td>
      <td>24191</td>
      <td>0.308007</td>
      <td>1.687756</td>
      <td>0.015</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>86</td>
      <td>24191</td>
      <td>0.506883</td>
      <td>1.800920</td>
      <td>0.011</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>110</td>
      <td>24191</td>
      <td>0.724484</td>
      <td>2.291008</td>
      <td>0.008</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>180</td>
      <td>24191</td>
      <td>0.855525</td>
      <td>2.194938</td>
      <td>0.011</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>146</td>
      <td>24191</td>
      <td>0.727047</td>
      <td>2.183996</td>
      <td>0.013</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>127</td>
      <td>24191</td>
      <td>0.387127</td>
      <td>1.445532</td>
      <td>0.014</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>138</td>
      <td>24191</td>
      <td>0.704436</td>
      <td>2.027153</td>
      <td>0.008</td>
    </tr>
  </tbody>
</table>
</div>



Seven of the eight programs found on one half of the samples are called again on the other half (in 31-86 % of the tested cells,
group-level p-values 0.008-0.015); one (P1) is not called in any cell, although its group test gives p = 0.019. R draws the same
halves; its discovery programs differ slightly, so another program is the one not called there.

## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted functionally. We run pseudobulk
limma-voom on the same model (positive: higher in MS):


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


    
<img src="ms_cacoa_files/output_54_0.png" width="798" />
    


EN-L2-3 has the most DE genes, then IN-VIP and OL; EN-L4, with 194 genes changed by the gene-level test, has none: the counts
follow the power of each test, not the size of the change.


```python
pl.volcano(de, "EN-L2-3");
```


    
<img src="ms_cacoa_files/output_56_0.png" width="597" />
    


Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type (red: up in MS).


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
<img src="ms_cacoa_files/output_58_0.png" width="1250" />
    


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
      <td>0.000176</td>
    </tr>
    <tr>
      <th>13</th>
      <td>GOBP_PROTEIN_MATURATION</td>
      <td>341</td>
      <td>2.093962</td>
      <td>0.000018</td>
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

## Controlling for the sequencing batch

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



A comparison without batch control therefore mixes batch differences into the MS effect. We control for the sequencing batch
in two ways. With the grouping term `(1 | Seqbatch)` the diagnosis labels are permuted only within batches; with
`random_baseline=True` the composition model instead fits a random intercept per batch, which keeps the information of every
sample. We refit the main analyses:


```python
model_b = tl.set_model(adata, "~ diagnosis + (1 | Seqbatch)", "diagnosis", sample_meta=meta)
gs_b = tl.expression_shifts(adata, model_b, n_permutations=N_PERM)
sh_b = tl.expression_shifts(adata, model_b, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
comp_b = tl.composition(adata, model_b, n_randomizations=N_PERM)
comp_r = tl.composition(adata, model_b, n_randomizations=N_PERM, random_baseline=True)
dm_b = tl.density_map(adata, model_b, n_permutations=N_PERM, n_cores=N_CORES)
sm_b = tl.shift_map(adata, model_b, n_permutations=N_PERM, n_cores=N_CORES)
```

The expression shifts without (top) and with (bottom) control for the sequencing batch:


```python
pl.expression_shifts(sh, gsd=gs, title="~ diagnosis");
pl.expression_shifts(sh_b, gsd=gs_b, title="~ diagnosis + (1 | Seqbatch)");
```


    
<img src="ms_cacoa_files/output_67_0.png" width="868" />
    



    
<img src="ms_cacoa_files/output_67_1.png" width="868" />
    


With batch control the same magnitudes become significant in ten cell types: permuting the labels across batches moves the
batch differences into the null distribution and widens it. The composition without batch control, with permutation within
batches, and with a random intercept per batch:


```python
pl.composition([comp, comp_b, comp_r], center="none", title=["~ diagnosis", "~ diagnosis + (1 | Seqbatch)", "random intercept per Seqbatch"]);
```


    
<img src="ms_cacoa_files/output_69_0.png" width="1037" />
    


For the composition it goes the other way: none of the 11 changes remains with permutation within batches, and five
(EN-L2-3, EN-L4, IN-PV, IN-SV2C, microglia) with a random intercept per batch. The share of each cell type's log-ratio variance that lies between the
batches, from the random-intercept fit:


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



The batch structure inflates one result and hides another, depending on whether the batch differences end up in the
estimate (the composition) or in the null distribution (the expression shifts). The cluster-free maps (adjusted z-scores)
without (left) and with (right) control for the sequencing batch:


```python
pl.density_map(adata, [dm, dm_b], panels="z_adj", titles=["density: ~ diagnosis", "density: ~ diagnosis + (1 | Seqbatch)"])
pl.shift_map(adata, [sm, sm_b], panels="z_adj", titles=["expression shift: ~ diagnosis", "expression shift: ~ diagnosis + (1 | Seqbatch)"]);
```


    
<img src="ms_cacoa_files/output_73_0.png" width="979" />
    



    
<img src="ms_cacoa_files/output_73_1.png" width="979" />
    


With batch control the density map keeps the loss of the upper-layer neurons and the gains of the microglia and the astrocyte
tail, with fewer significant cells; the expression-shift map becomes stronger in nearly every population. The maps repeat the per-type
result: the batches hide expression differences and inflate composition differences.

### Without sample 4_D9

One MS sample, `4_D9`, has no upper-layer excitatory neurons and the largest IN-SST share. The composition with and without it:


```python
keep = adata.obs["sample"] != "4_D9"
sub, meta_sub = adata[keep.to_numpy()].copy(), meta.drop(index="4_D9")
comp_x = tl.composition(sub, "~ diagnosis", "diagnosis", sample_meta=meta_sub, n_randomizations=N_PERM)
pl.composition([comp, comp_x], title=["all samples", "without 4_D9"]);
```


    
<img src="ms_cacoa_files/output_76_0.png" width="975" />
    


### Lesion stage

We test each lesion stage against control:


```python
for lvl in ["Acute/Chronic active", "Chronic inactive"]:
    m = tl.set_model(adata, "~ stage", f"stage: {lvl} vs Control", sample_meta=meta)
    g = tl.expression_shifts(adata, m, n_permutations=N_PERM)
    s = tl.expression_shifts(adata, m, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
    pl.expression_shifts(s, gsd=g, title=f"{lvl} vs Control")
```


    
<img src="ms_cacoa_files/output_78_0.png" width="869" />
    



    
<img src="ms_cacoa_files/output_78_1.png" width="873" />
    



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


    
<img src="ms_cacoa_files/output_82_0.png" width="983" />
    


The sample distances that remain after the diagnosis is accounted for, colored by covariates not in the model:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["diagnosis"])
pl.sample_map([D_res] * 3, meta, color_by=["Seqbatch", "region", "RIN"], shape_by="diagnosis", title="residual after the model", adjusted=["diagnosis"]);
```


    
<img src="ms_cacoa_files/output_84_0.png" width="977" />
    


The fit diagnostics show, for each sample and cell type, how far the sample lies from its fitted position (left) and how much
it moves the estimate (right). Things to look for: a row that stands out in every cell type (a sample unlike the rest of its
group), rows that move together (samples that share something the model does not include, such as a batch), and one condition
systematically further from its fit (a more heterogeneous condition).


```python
pl.fit_diagnostics(sh, meta);
```


    
<img src="ms_cacoa_files/output_86_0.png" width="974" />
    


The SEQ5 controls lie off their fitted position in the same direction in the neurons, a batch signature, and `5546_BA9`
moves the shifts most.


```python
pl.fit_diagnostics(comp, meta);
```


    
<img src="ms_cacoa_files/output_88_0.png" width="974" />
    


In the composition, `4_D9` (no upper-layer neurons) has the largest residuals and moves those loadings most.

We refit the shifts under alternative adjustment sets: each batch, the region and age:


```python
models = {"current": model.formula, "plus Seqbatch": "~ diagnosis + Seqbatch", "plus Capbatch": "~ diagnosis + Capbatch",
          "plus region": "~ diagnosis + region", "plus age": "~ diagnosis + age"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
<img src="ms_cacoa_files/output_91_0.png" width="992" />
    


Adjusting for either batch makes the shifts larger, not smaller, because the adjusted contrast is estimated within the mixed
batches; the microglial shift turns slightly negative.


```python
csens = tl.check_composition_sensitivity(adata, model, formulas={k: v for k, v in models.items() if k != "plus Capbatch"},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);
```


    
<img src="ms_cacoa_files/output_93_0.png" width="993" />
    


## Summary

- MS cortex loses upper-layer excitatory neurons and PV, SV2C and VIP interneurons and gains microglia and other immune cells;
  the density map adds a reactive astrocyte tail that the cell types miss.
- The expression shifts are small and diffuse, borderline without batch control and significant in ten types with the sequencing
  batch controlled for;
  the neurons and the glia up-regulate translation, oxidative phosphorylation and the heat-shock response.
- The batches are nested in the diagnosis: permuting within them sharpens the expression result and removes the composition
  result, and a random intercept per batch keeps five composition changes. The chronic inactive lesions are confounded with the
  batches.
- The gene programs use a different clustering than R's (precision-weighted correlation), so they are not expected to match R's
  one to one.
