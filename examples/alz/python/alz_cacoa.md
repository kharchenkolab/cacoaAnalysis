# Alzheimer's disease: entorhinal cortex of patients and controls (Grubman et al. 2019)

Grubman et al. (2019, Nature Neuroscience) profiled nuclei from the entorhinal cortex of 6 Alzheimer's disease (AD) patients and
6 controls (snRNA-seq, 10x): about 10,000 shallow nuclei (500-1,200 UMIs), dominated by oligodendrocytes. The nuclei of two
patients of the same condition were pooled in each 10x run, so the six **batches are nested in the condition**. The R version of
this notebook (`alz_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a **batch nested in the condition**: it cannot enter the model as a covariate; we compare the test without batch control with
  one that controls for the batch by permuting the condition between whole batches (`(1 | batch)`);
- technical covariates that differ between the arms, and what adjusting for them does;
- gene programs of the expression-shift map, as in the Cacoa preprint;
- differential expression (limma-voom) and gene-set enrichment, next to the expression shifts.


```python
%config InlineBackend.figure_format = "retina"   # twice the pixels, shown at the figure's size: sharp on dense screens
import anndata
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = 4, 999
```

## Initialization

`prepare_alz_inputs.R` builds the input from the preprint's Conos object: raw counts in `X`, the sample and cell type in `obs`,
the Conos embedding and graph in `obsm["X_umap"]` and `obsp["connectivities"]`, and the sample table in `uns["sample_meta"]`
(per patient the condition, the sex, the 10x batch and four technical summaries of its nuclei).


```python
adata = anndata.read_h5ad("alz_inputs.h5ad")
meta = adata.uns["sample_meta"]
meta["condition"] = pd.Categorical(meta["condition"], ["Control", "AD"])   # Control first: the reference and the colors
adata.obs["condition"] = pd.Categorical(adata.obs["sample"].map(meta["condition"]).astype(str), ["Control", "AD"])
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
      <th>sex</th>
      <th>batch</th>
      <th>n.cells</th>
      <th>median.umi</th>
      <th>median.genes</th>
      <th>median.pct.mt</th>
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
      <th>AD1</th>
      <td>AD</td>
      <td>Male</td>
      <td>AD1_AD2</td>
      <td>1554</td>
      <td>542.0</td>
      <td>434.0</td>
      <td>0.910954</td>
    </tr>
    <tr>
      <th>AD2</th>
      <td>AD</td>
      <td>Male</td>
      <td>AD1_AD2</td>
      <td>1426</td>
      <td>688.5</td>
      <td>528.0</td>
      <td>0.919329</td>
    </tr>
    <tr>
      <th>AD3</th>
      <td>AD</td>
      <td>Female</td>
      <td>AD3_AD4</td>
      <td>1243</td>
      <td>1038.0</td>
      <td>716.0</td>
      <td>0.118765</td>
    </tr>
    <tr>
      <th>AD4</th>
      <td>AD</td>
      <td>Female</td>
      <td>AD3_AD4</td>
      <td>1342</td>
      <td>1036.0</td>
      <td>716.0</td>
      <td>0.120519</td>
    </tr>
    <tr>
      <th>AD5</th>
      <td>AD</td>
      <td>Male</td>
      <td>AD5_AD6</td>
      <td>484</td>
      <td>732.5</td>
      <td>537.5</td>
      <td>0.837879</td>
    </tr>
    <tr>
      <th>AD6</th>
      <td>AD</td>
      <td>Male</td>
      <td>AD5_AD6</td>
      <td>439</td>
      <td>675.0</td>
      <td>492.0</td>
      <td>0.923483</td>
    </tr>
    <tr>
      <th>Ct1</th>
      <td>Control</td>
      <td>Female</td>
      <td>Ct1_Ct2</td>
      <td>750</td>
      <td>623.5</td>
      <td>453.0</td>
      <td>0.296297</td>
    </tr>
    <tr>
      <th>Ct2</th>
      <td>Control</td>
      <td>Female</td>
      <td>Ct1_Ct2</td>
      <td>305</td>
      <td>598.0</td>
      <td>449.0</td>
      <td>0.439883</td>
    </tr>
    <tr>
      <th>Ct3</th>
      <td>Control</td>
      <td>Male</td>
      <td>Ct3_Ct4</td>
      <td>1964</td>
      <td>1234.5</td>
      <td>824.0</td>
      <td>0.056243</td>
    </tr>
    <tr>
      <th>Ct4</th>
      <td>Control</td>
      <td>Male</td>
      <td>Ct3_Ct4</td>
      <td>1006</td>
      <td>1151.5</td>
      <td>757.5</td>
      <td>0.147023</td>
    </tr>
    <tr>
      <th>Ct5</th>
      <td>Control</td>
      <td>Male</td>
      <td>Ct5_Ct6</td>
      <td>1191</td>
      <td>1063.0</td>
      <td>753.0</td>
      <td>0.099404</td>
    </tr>
    <tr>
      <th>Ct6</th>
      <td>Control</td>
      <td>Male</td>
      <td>Ct5_Ct6</td>
      <td>1066</td>
      <td>851.0</td>
      <td>605.0</td>
      <td>0.312990</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);
```


    
<img src="alz_cacoa_files/output_4_0.png" width="979" />
    


The oligodendrocytes separate by condition on the embedding, and the AD nuclei of the OPCs sit on one side of their cluster.

## The model

### The design

We first check how the covariates relate to the condition and to each other (`batch` is named explicitly):


```python
design_covs = ["batch", "sex", "n.cells", "median.umi", "median.genes", "median.pct.mt"]
pl.design_associations(meta, covariates=["condition"] + design_covs, test="condition");
```


    
<img src="alz_cacoa_files/output_7_0.png" width="595" />
    



```python
pl.design_balance(meta, "condition", covariates=design_covs);
```


    
<img src="alz_cacoa_files/output_8_0.png" width="976" />
    


Each batch holds one condition, so a batch effect cannot be separated from the disease effect, and the technical summaries
are nearly batch-level quantities, tied to the condition as well.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample expression distances of every cell type, alone (rings)
and adjusted for the other covariates (dots):


```python
covariates = ["condition", "sex", "n.cells", "median.umi", "median.genes", "median.pct.mt"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, seed=1)
pl.covariate_screen(screen);
```


    
<img src="alz_cacoa_files/output_10_0.png" width="751" />
    



```python
pl.covariate_summary(screen, mode="marginal");
```


    
<img src="alz_cacoa_files/output_11_0.png" width="756" />
    


Alone, the condition is associated with the four glial types, the mitochondrial fraction with all five tested types.
Adjusted for each other, no covariate is significant in the OPCs, astrocytes or oligodendrocytes: with twelve samples the
condition and the batch-level technical summaries cannot be told apart.

The variance partition: the share of the between-sample variation explained only by the condition, only by the mitochondrial
fraction, only by sex, and jointly:


```python
parts = tl.variance_partition(adata, ["condition", "median.pct.mt", "sex"], sample_meta=meta)
pl.variance_partition(parts);
```


    
<img src="alz_cacoa_files/output_13_0.png" width="815" />
    


The sample maps place the samples by their expression distances over all cell types and by their composition:


```python
D = tl.sample_space(adata, "expression", sample_meta=meta)
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map([D, D, Dc], meta, color_by=["condition", "median.pct.mt", "condition"], shape_by=["batch", "sex", "batch"],
              title=["all cell types", "all cell types", "composition"]);
```


    
<img src="alz_cacoa_files/output_15_0.png" width="982" />
    


The two samples of a batch are neighbors, and the batch explains more of the distances than the condition: in this design,
sample and batch effects cannot be told apart.

Metadata separation: every usable column of the sample table against the expression distances combined over all cell types.


```python
sep = tl.screen_covariates(adata, sample_meta=meta, seed=1)
pl.metadata_separation(sep);
```


    
<img src="alz_cacoa_files/output_17_0.png" width="471" />
    


### Setting the model

Here we test the effect of the *condition*, with `Control` as the reference. With 6 + 6 samples, all 924 permutations of the condition labels
are enumerated.


```python
model = tl.set_model(adata, "~ condition", "condition", sample_meta=meta)
model
```




    Model: ~ condition
    Test: condition: AD vs Control  (reference 'Control': first level of the category order; to change: test = "condition: Control vs AD")
           unadjusted; permutations: block (924 distinct); 12 of 12 samples can change their value; smallest p-value 0.0022
           shift > 0: AD samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 12 used.   Issues: 1 warning
      warning: only 924 distinct permutations; the smallest attainable p-value is 0.00216 -> fewer strata (grouping terms), or more samples



## Composition

### Cluster-based

We estimate the change in each cell type's abundance relative to the others:


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);
```


    
<img src="alz_cacoa_files/output_21_0.png" width="867" />
    


AD samples have more oligodendrocytes and fewer OPCs (adjusted p 0.026 for both); the astrocyte loading is negative but not
significant.


```python
pl.contrast_tree(comp);
```


    
<img src="alz_cacoa_files/output_23_0.png" width="630" />
    



```python
pl.predicted_composition(comp);
```


    
<img src="alz_cacoa_files/output_24_0.png" width="830" />
    


The samples behind these estimates, women and men as different symbols:


```python
pl.composition_samples(comp, n_top=6, shape_by="sex", sample_meta=meta);
```


    
<img src="alz_cacoa_files/output_26_0.png" width="989" />
    


### Cluster-free

The density map in diffusion neighborhoods of the cell graph:


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
<img src="alz_cacoa_files/output_28_0.png" width="979" />
    


## Expression shifts

### Cluster-based

We estimate how far each cell type's expression moves between the conditions (the distance model), with its significance from
gsd; the margin counts the genes changed at a gene-level FDR of 10 %:


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);
```


    
<img src="alz_cacoa_files/output_30_0.png" width="849" />
    


Five of the six cell types shift significantly, the astrocytes, oligodendrocytes and OPCs most; the neuron shift lies within the permutation range. The genes behind the largest shifts:


```python
pl.shift_genes(gs);
```


    
<img src="alz_cacoa_files/output_32_0.png" width="524" />
    


The dispersion change asks whether the samples of one condition vary more among themselves; the oligodendrocytes in detail:


```python
pl.expression_shifts(sh, effect="var");
```


    
<img src="alz_cacoa_files/output_34_0.png" width="803" />
    



```python
pl.shift_detail(sh, "oligo", meta);
```


    
<img src="alz_cacoa_files/output_35_0.png" width="980" />
    


Only the oligodendrocytes are significantly more heterogeneous in AD. The AD samples form two groups, `AD3`/`AD4` (one batch,
technically like the controls) and the other four: the dispersion effect is the batch structure.

### Cluster-free

The expression-shift map tests every neighborhood with the same statistic; `keep_genes=True` keeps the per-gene evidence for the
gene programs below.


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES, keep_genes=True)
pl.shift_map(adata, sm);
```


    
<img src="alz_cacoa_files/output_38_0.png" width="979" />
    


Per cell type, the group test of each map:


```python
pl.map_summary_plot(adata, [dm, sm], title=["density map", "expression-shift map"]);
```


    
<img src="alz_cacoa_files/output_40_0.png" width="978" />
    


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


    
<img src="alz_cacoa_files/output_42_0.png" width="979" />
    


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
      <td>59</td>
      <td>0.8557</td>
      <td>FAT3, PTN, PCDH7, CTNND2, MFF, CIRBP</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>69</td>
      <td>0.8194</td>
      <td>LIFR, SMOC1, ZMYND8, ZFPM2, HES5, AGO4</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>114</td>
      <td>0.7577</td>
      <td>NKAIN3, BCL2, ESRRG, NRXN1, APC, GPM6A</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>152</td>
      <td>0.5736</td>
      <td>IL1RAPL1, CREB5, ANK3, TMEFF2, CTNNA3, PDE1C</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>149</td>
      <td>0.5075</td>
      <td>MIR219A2, SLC24A2, PDE1A, PPP1R14A, AK5, ST18</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>99</td>
      <td>0.4588</td>
      <td>RP11-116O11.1, LUZP2, OPCML, AGAP1, XYLT1, C1o...</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>91</td>
      <td>0.3062</td>
      <td>HSPA1A, KAZN, CSMD1, KCNMB4, MICU3, CTD-2341M24.1</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>88</td>
      <td>0.3001</td>
      <td>LRRC3B, CHD9, SLC4A4, SLC1A2, TNIK, SPARCL1</td>
    </tr>
    <tr>
      <th>P9</th>
      <td>58</td>
      <td>0.2680</td>
      <td>RP13-143G15.4, MT-ATP6, MT-CO3, MT-CO2, MT-ND1...</td>
    </tr>
    <tr>
      <th>P10</th>
      <td>121</td>
      <td>0.1498</td>
      <td>CCK, ZNF281, EIF4A2, EEPD1, GRIK2, FGF14</td>
    </tr>
  </tbody>
</table>
</div>



Most programs follow one or two cell types, often in opposite directions. P2 is higher in the AD OPCs and lower in the AD
astrocytes (`LIFR`, `SMOC1`); P1 is higher in the neurons and the microglia and lower in the astrocytes (`FAT3`, `PTN`). The two are
nearly tied in localization and come in the opposite order in R. P3 and P7 are higher in the oligodendrocytes (P7 with the
heat-shock gene `HSPA1A`), P4 and P5 lower there, P5 with genes of mature oligodendrocytes (`ST18`, `SLC24A2`, `MIR219A2`). P8 is
lower in the astrocytes, with their glutamate transporter and bicarbonate cotransporter genes (`SLC1A2`, `SLC4A4`) and `SPARCL1`.
P9 holds the mitochondrial transcripts (`MT-CO2`, `MT-CYB`), higher in the neurons and the microglia; in nuclei these often
reflect the preparation rather than the biology.

Programs found and described on the same data are descriptive. The split-sample test finds programs on one half of the
samples and tests them on the other half; with three against three samples, the group-level test cannot go below 0.1:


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
      <td>187</td>
      <td>4415</td>
      <td>0.000000</td>
      <td>1.467054</td>
      <td>0.096</td>
    </tr>
    <tr>
      <th>P2</th>
      <td>290</td>
      <td>4415</td>
      <td>0.000000</td>
      <td>1.326545</td>
      <td>0.096</td>
    </tr>
    <tr>
      <th>P3</th>
      <td>51</td>
      <td>4415</td>
      <td>0.000000</td>
      <td>1.093818</td>
      <td>0.190</td>
    </tr>
    <tr>
      <th>P4</th>
      <td>109</td>
      <td>4415</td>
      <td>0.098075</td>
      <td>1.736226</td>
      <td>0.096</td>
    </tr>
    <tr>
      <th>P5</th>
      <td>55</td>
      <td>4415</td>
      <td>0.000000</td>
      <td>0.443092</td>
      <td>0.190</td>
    </tr>
    <tr>
      <th>P6</th>
      <td>72</td>
      <td>4415</td>
      <td>0.000000</td>
      <td>1.078575</td>
      <td>0.190</td>
    </tr>
    <tr>
      <th>P7</th>
      <td>186</td>
      <td>4415</td>
      <td>0.000000</td>
      <td>1.841082</td>
      <td>0.096</td>
    </tr>
    <tr>
      <th>P8</th>
      <td>50</td>
      <td>4415</td>
      <td>0.000680</td>
      <td>1.732926</td>
      <td>0.096</td>
    </tr>
  </tbody>
</table>
</div>



With three against three samples in the test half, the group-level p-value cannot go much below 0.1 (0.096 here), and cell by cell
the programs are hardly called (in at most 10 % of the nuclei). Another split of these twelve samples calls most programs in
nearly all nuclei: with so few samples per half, the test says little either way.

## Differential expression and its function

Differential expression asks which genes change, so that the change can be interpreted functionally. We run pseudobulk
limma-voom on the same model, keeping genes detected in at least 1 % of a cell type's nuclei (the nuclei are shallow):


```python
de = tl.de_per_cell_type(adata, model, method="limma-voom", min_cell_count=5, min_cell_frac=0.01)
de.results["astro"].head(10)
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
      <td>RP11-403A3.3</td>
      <td>4.834744</td>
      <td>4.395743</td>
      <td>9.268501</td>
      <td>1.810152e-09</td>
      <td>0.000018</td>
      <td>6.013987</td>
      <td>4.284389</td>
      <td>0.027451</td>
      <td>0.750000</td>
    </tr>
    <tr>
      <th>1</th>
      <td>NRXN1</td>
      <td>-2.257948</td>
      <td>11.241149</td>
      <td>-8.452026</td>
      <td>1.027157e-08</td>
      <td>0.000052</td>
      <td>-5.726183</td>
      <td>-4.046498</td>
      <td>0.887745</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>2</th>
      <td>NKAIN3</td>
      <td>-2.161236</td>
      <td>10.139532</td>
      <td>-8.249439</td>
      <td>1.601868e-08</td>
      <td>0.000054</td>
      <td>-5.650280</td>
      <td>-4.037376</td>
      <td>0.784314</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>3</th>
      <td>GFAP</td>
      <td>1.969105</td>
      <td>10.344374</td>
      <td>8.007867</td>
      <td>2.740665e-08</td>
      <td>0.000069</td>
      <td>5.557245</td>
      <td>3.978473</td>
      <td>0.515686</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>4</th>
      <td>ARHGAP24</td>
      <td>-2.674634</td>
      <td>7.755806</td>
      <td>-7.791957</td>
      <td>4.458218e-08</td>
      <td>0.000076</td>
      <td>-5.471667</td>
      <td>-3.958063</td>
      <td>0.384804</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>5</th>
      <td>SLC6A1-AS1</td>
      <td>-4.160069</td>
      <td>6.495990</td>
      <td>-7.789954</td>
      <td>4.478511e-08</td>
      <td>0.000076</td>
      <td>-5.470862</td>
      <td>-3.958063</td>
      <td>0.374020</td>
      <td>0.833333</td>
    </tr>
    <tr>
      <th>6</th>
      <td>RNF219-AS1</td>
      <td>-2.090388</td>
      <td>9.990226</td>
      <td>-7.216567</td>
      <td>1.679959e-07</td>
      <td>0.000208</td>
      <td>-5.231658</td>
      <td>-3.709056</td>
      <td>0.796078</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>7</th>
      <td>C1orf61</td>
      <td>-1.798495</td>
      <td>9.395244</td>
      <td>-7.164454</td>
      <td>1.898459e-07</td>
      <td>0.000208</td>
      <td>-5.209015</td>
      <td>-3.709056</td>
      <td>0.681373</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>8</th>
      <td>ARHGEF3</td>
      <td>2.074158</td>
      <td>6.528365</td>
      <td>7.148574</td>
      <td>1.970664e-07</td>
      <td>0.000208</td>
      <td>5.202084</td>
      <td>3.709056</td>
      <td>0.089216</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>9</th>
      <td>RP11-275H4.1</td>
      <td>-4.088468</td>
      <td>4.773372</td>
      <td>-7.118014</td>
      <td>2.117625e-07</td>
      <td>0.000208</td>
      <td>-5.188704</td>
      <td>-3.709056</td>
      <td>0.142157</td>
      <td>0.500000</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.de_counts(de);
```


    
<img src="alz_cacoa_files/output_51_0.png" width="537" />
    



```python
pl.volcano(de, "astro");
```


    
<img src="alz_cacoa_files/output_52_0.png" width="597" />
    


Up in AD astrocytes: the reactive-astrocyte markers `GFAP`, `NEAT1` and `ITGB4`.

Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score (red: up in AD).


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
<img src="alz_cacoa_files/output_55_0.png" width="1073" />
    



```python
enr.results["astro"].head(15)[["term", "size", "NES", "padj"]]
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
      <td>GOBP_SYNAPTIC_SIGNALING</td>
      <td>457</td>
      <td>-1.417504</td>
      <td>0.605967</td>
    </tr>
    <tr>
      <th>1</th>
      <td>GOBP_PATTERN_SPECIFICATION_PROCESS</td>
      <td>198</td>
      <td>-1.666794</td>
      <td>0.383509</td>
    </tr>
    <tr>
      <th>2</th>
      <td>GOBP_NEURON_PROJECTION_GUIDANCE</td>
      <td>134</td>
      <td>-1.636805</td>
      <td>0.343574</td>
    </tr>
    <tr>
      <th>3</th>
      <td>GOBP_SYNAPSE_ASSEMBLY</td>
      <td>130</td>
      <td>-1.708424</td>
      <td>0.394294</td>
    </tr>
    <tr>
      <th>4</th>
      <td>GOBP_CENTRAL_NERVOUS_SYSTEM_NEURON_DIFFERENTIA...</td>
      <td>103</td>
      <td>-1.713882</td>
      <td>0.414190</td>
    </tr>
    <tr>
      <th>5</th>
      <td>GOBP_KIDNEY_MORPHOGENESIS</td>
      <td>47</td>
      <td>-1.730787</td>
      <td>0.438798</td>
    </tr>
    <tr>
      <th>6</th>
      <td>GOBP_L_AMINO_ACID_CATABOLIC_PROCESS</td>
      <td>37</td>
      <td>-2.021998</td>
      <td>0.000355</td>
    </tr>
    <tr>
      <th>7</th>
      <td>GOBP_POSITIVE_REGULATION_OF_SYNAPSE_ASSEMBLY</td>
      <td>37</td>
      <td>-1.904404</td>
      <td>0.137335</td>
    </tr>
    <tr>
      <th>8</th>
      <td>GOBP_POSITIVE_REGULATION_OF_CELL_JUNCTION_ASSE...</td>
      <td>63</td>
      <td>-1.690914</td>
      <td>0.380313</td>
    </tr>
    <tr>
      <th>9</th>
      <td>GOBP_GLUTAMATE_RECEPTOR_SIGNALING_PATHWAY</td>
      <td>43</td>
      <td>-1.974518</td>
      <td>0.024502</td>
    </tr>
    <tr>
      <th>10</th>
      <td>GOBP_NEPHRON_MORPHOGENESIS</td>
      <td>39</td>
      <td>-1.830385</td>
      <td>0.327920</td>
    </tr>
    <tr>
      <th>11</th>
      <td>GOBP_EXCITATORY_CHEMICAL_SYNAPTIC_TRANSMISSION</td>
      <td>10</td>
      <td>-1.925983</td>
      <td>0.103690</td>
    </tr>
    <tr>
      <th>12</th>
      <td>GOBP_GLUTAMINE_FAMILY_AMINO_ACID_CATABOLIC_PRO...</td>
      <td>16</td>
      <td>-2.017167</td>
      <td>0.000237</td>
    </tr>
    <tr>
      <th>13</th>
      <td>GOBP_VOCALIZATION_BEHAVIOR</td>
      <td>16</td>
      <td>-2.024461</td>
      <td>0.000710</td>
    </tr>
    <tr>
      <th>14</th>
      <td>GOBP_POSITIVE_REGULATION_OF_LIPID_STORAGE</td>
      <td>12</td>
      <td>2.028747</td>
      <td>0.028955</td>
    </tr>
  </tbody>
</table>
</div>



## Controlling for the batch

Each 10x run pooled two patients of the same condition, so the batches are nested within the condition, and samples from one
batch share its technical effects. The model above treats the 12 samples as independent replicates. Here we control for the
batch with the grouping term `(1 | batch)`: the condition labels are permuted between whole batches rather than between samples, so
the test compares three AD batches with three control batches. The effect estimates are unchanged; the number of
independent observations drops from 12 to 6.


```python
model_b = tl.set_model(adata, "~ condition + (1 | batch)", "condition", sample_meta=meta)
comp_b = tl.composition(adata, model_b, n_randomizations=N_PERM)
gs_b = tl.expression_shifts(adata, model_b, n_permutations=N_PERM)
sh_b = tl.expression_shifts(adata, model_b, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
dm_b = tl.density_map(adata, model_b, n_permutations=N_PERM, n_cores=N_CORES)
sm_b = tl.shift_map(adata, model_b, n_permutations=N_PERM, n_cores=N_CORES)
```

Composition without (left) and with (right) control for the batch:


```python
pl.composition([comp, comp_b], title=["~ condition", "~ condition + (1 | batch)"]);
```


    
<img src="alz_cacoa_files/output_60_0.png" width="977" />
    


Expression shifts without (top) and with (bottom) control for the batch:


```python
pl.expression_shifts(sh, gsd=gs, title="~ condition");
pl.expression_shifts(sh_b, gsd=gs_b, title="~ condition + (1 | batch)");
```


    
<img src="alz_cacoa_files/output_62_0.png" width="849" />
    



    
<img src="alz_cacoa_files/output_62_1.png" width="849" />
    


The cluster-free maps (adjusted z-scores) without (left) and with (right) control for the batch:


```python
pl.density_map(adata, [dm, dm_b], panels="z_adj", titles=["density: ~ condition", "density: ~ condition + (1 | batch)"])
pl.shift_map(adata, [sm, sm_b], panels="z_adj", titles=["expression shift: ~ condition", "expression shift: ~ condition + (1 | batch)"]);
```


    
<img src="alz_cacoa_files/output_64_0.png" width="979" />
    



    
<img src="alz_cacoa_files/output_64_1.png" width="979" />
    


With six batches, three per condition, there are only 20 permutations, and each gives the same statistic as its mirror image
(the two labels swapped), so no p-value can fall below 0.1. The loadings and shifts are unchanged, but after correction across
cell types none remains significant, and the maps detect no significant region: with batch-level replication, this design has too little
power to detect the changes.

Is controlling for the batch warranted? The sample distances left after the condition is removed, colored by the batch and the
mitochondrial fraction:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition"])
pl.sample_map([D_res] * 2, meta, color_by=["batch", "median.pct.mt"], shape_by="condition", title="residual after the model", adjusted=["condition"]);
```


    
<img src="alz_cacoa_files/output_66_0.png" width="965" />
    


It is: the two samples of a batch lie together after the condition is removed. Patients processed in the same batch are more
similar than patients of the same condition processed in different batches, so the 12 samples are not 12 independent
observations. The p-values of the model without batch control are therefore optimistic, while the batch-controlled test is
underpowered. We continue with the model without batch control and interpret its p-values with this caveat.

## Robustness

How much each sample moves each shift when it is left out:


```python
pl.sample_influence(sh, meta);
```


    
<img src="alz_cacoa_files/output_69_0.png" width="607" />
    


Leaving out `AD3` or `AD4` increases the shift in every cell type: they pull the AD mean toward the controls.

The fit diagnostics show, for each sample and cell type, how far the sample lies from its fitted position (left) and how much
it moves the estimate (right). Things to look for: a row that stands out in every cell type (a sample unlike the rest of its
group), rows that move together (samples that share something the model does not include), and one condition systematically
further from its fit (a condition that is more heterogeneous).


```python
pl.fit_diagnostics(sh, meta);
```


    
<img src="alz_cacoa_files/output_71_0.png" width="927" />
    


The two samples of each batch move together: `AD3` and `AD4` lie furthest from the AD fit in the oligodendrocytes, and the AD
samples are on the whole further from their fit than the controls (the heterogeneity of the dispersion test).


```python
pl.fit_diagnostics(comp, meta);
```


    
<img src="alz_cacoa_files/output_73_0.png" width="977" />
    


In the composition the residuals again come in batch pairs.

We refit the shifts with the technical summaries added one at a time and together:


```python
models = {"current": model.formula, "plus median.pct.mt": "~ condition + median.pct.mt", "plus median.umi": "~ condition + median.umi",
          "plus median.genes": "~ condition + median.genes", "all three": "~ condition + median.pct.mt + median.umi + median.genes"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
<img src="alz_cacoa_files/output_76_0.png" width="992" />
    


The four glial types stay significant in all five models, and adjusting for the mitochondrial fraction makes their shifts
larger, not smaller; the small neuron shift loses significance. The same check for the composition:


```python
csens = tl.check_composition_sensitivity(adata, model, formulas={k: models[k] for k in ["current", "plus median.pct.mt", "plus median.umi"]},
                                         n_permutations=N_PERM, current=comp)
pl.sensitivity(csens);
```


    
<img src="alz_cacoa_files/output_78_0.png" width="992" />
    


## Summary

- AD shifts the expression of the glia most: astrocytes, oligodendrocytes and OPCs, then the microglia. The composition moves
  toward oligodendrocytes and away from OPCs; the density map finds the same without the annotation.
- The gene programs follow one or two glial types each, often in opposite directions (OPCs against astrocytes); the AD astrocytes
  express less of their glutamate transporter (`SLC1A2`) and add a reactive and immune signature.
- The batch is nested in the condition. Adjusting for the technical summaries does not remove the glial shifts, but with control for the batch nothing is significant: a batch effect confounded with the disease cannot be excluded from these data.
