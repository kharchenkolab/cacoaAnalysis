# Lupus PBMC: SLE against healthy donors, covariates and a processing cohort (Perez et al. 2022)

Perez et al. (2022, Science) profiled peripheral blood mononuclear cells (PBMC) of 162 patients with systemic lupus
erythematosus (SLE) and 99 healthy donors by multiplexed scRNA-seq. The data come from CELLxGENE with the authors' annotation
(11 populations), at most 600 cells per donor: 156,456 cells of 261 donors. The donors were processed in four cohorts (`C1`-`C4`);
the study records their ancestry, sex and age and, for the patients, the disease state at sampling (`flare`, `managed`,
`treated`). The R version of this notebook (`sle_cacoa.Rmd`) runs the same analyses on the same input.

What this notebook shows beyond the quick start:

- a large cohort with **covariates and a processing cohort**: age and ancestry adjusted for, the cohort as a grouping term, and
  which results depend on that choice;
- a contrast that **cannot be separated from the processing cohort** (flare against managed disease), and how the model report
  and a check on the healthy donors show it;
- differential expression (limma-voom) and gene-set enrichment (the interferon signature of SLE), next to the expression shifts.


```python
import anndata
import pandas as pd
from cacoa import tl, pl
N_CORES, N_PERM = 16, 999
```

## Initialization

`prepare_sle_inputs.R` builds the input from a Harmony-aligned Seurat object of the data: raw counts in `X`, the sample and cell
type in `obs`, the UMAP and kNN graph of the Harmony embedding in `obsm["X_umap"]` and `obsp["connectivities"]`, and the sample
table in `uns["sample_meta"]` (per donor the condition, disease state, processing cohort, ancestry, sex, age, the number of cells
and the median UMI count per cell).


```python
adata = anndata.read_h5ad("sle_inputs.h5ad")
meta = adata.uns["sample_meta"]
meta["condition"] = pd.Categorical(meta["condition"], ["Healthy", "SLE"])   # the reference level first, as R
meta["disease_state"] = pd.Categorical(meta["disease_state"], ["healthy", "managed", "flare", "treated"])
adata.obs["condition"] = pd.Categorical(adata.obs["sample"].map(meta["condition"]).astype(str), ["Healthy", "SLE"])
meta.describe(include="all").T[["count", "unique", "top", "mean", "min", "max"]]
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
      <th>mean</th>
      <th>min</th>
      <th>max</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>condition</th>
      <td>261</td>
      <td>2</td>
      <td>SLE</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>disease_state</th>
      <td>261</td>
      <td>4</td>
      <td>managed</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>cohort</th>
      <td>261</td>
      <td>4</td>
      <td>C2</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>ethnicity</th>
      <td>261</td>
      <td>4</td>
      <td>European American</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>sex</th>
      <td>261</td>
      <td>2</td>
      <td>female</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>age</th>
      <td>261.0</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>41.164751</td>
      <td>20.0</td>
      <td>83.0</td>
    </tr>
    <tr>
      <th>n.cells</th>
      <td>261.0</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>599.448276</td>
      <td>456.0</td>
      <td>600.0</td>
    </tr>
    <tr>
      <th>median.umi</th>
      <td>261.0</td>
      <td>NaN</td>
      <td>NaN</td>
      <td>2156.172414</td>
      <td>740.5</td>
      <td>3858.5</td>
    </tr>
  </tbody>
</table>
</div>




```python
pd.crosstab(meta["condition"], meta["cohort"])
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
      <th>cohort</th>
      <th>C1</th>
      <th>C2</th>
      <th>C3</th>
      <th>C4</th>
    </tr>
    <tr>
      <th>condition</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>Healthy</th>
      <td>38</td>
      <td>12</td>
      <td>7</td>
      <td>42</td>
    </tr>
    <tr>
      <th>SLE</th>
      <td>0</td>
      <td>109</td>
      <td>17</td>
      <td>36</td>
    </tr>
  </tbody>
</table>
</div>



Cohort `C1` holds only healthy donors, and nearly all patients are in `C2` and `C4`. Women are 244 of the 261 donors.


```python
pl.embeddings(adata, ["cell_type", "condition"], titles=["cell type", "condition"]);
```


    
![png](sle_cacoa_files/output_6_0.png)
    


## The model

### The design

The associations between the covariates (the tested one framed) and their balance between the two arms:


```python
pl.design_associations(meta, test="condition");
```


    
![png](sle_cacoa_files/output_8_0.png)
    



```python
pl.design_balance(meta, "condition");
```


    
![png](sle_cacoa_files/output_9_0.png)
    


`disease_state` is defined only for the patients and determines the condition: it is the variable of a second contrast, not a
covariate of this one. The processing cohort is associated with the condition (`C1` holds only healthy donors) and with age and
ancestry: the cohorts differ in whom they recruited.

### What the covariates explain


```python
covariates = ["condition", "cohort", "ethnicity", "sex", "age", "median.umi"]
screen = tl.screen_covariates(adata, covariates=covariates, sample_meta=meta, n_permutations=199, seed=1)
pl.covariate_screen(screen);
```


    
![png](sle_cacoa_files/output_11_0.png)
    



```python
pl.covariate_summary(screen, mode="marginal");
```


    
![png](sle_cacoa_files/output_12_0.png)
    


The variance partition: the part of each cell type's between-donor variation that only the condition, the cohort, the ancestry
or the age explains, and the shared part.


```python
parts = tl.variance_partition(adata, ["condition", "cohort", "ethnicity", "age"], sample_meta=meta)
pl.variance_partition(parts);
```


    
![png](sle_cacoa_files/output_14_0.png)
    


The processing cohort is associated with the expression of every screened cell type and explains far more of the
between-donor variation than the condition: about 14 % against 3 % in the CD4 T cells, 11 % against 4 % in the classical
monocytes. Ancestry, age and sex explain a percent or two each; the median UMI count per cell differs between the cohorts and is
associated with expression in its own right.

Metadata separation: every usable column of the sample table against the expression distances combined over all cell types
(the screen's "all cell types" row, each column alone).


```python
sep = tl.screen_covariates(adata, sample_meta=meta, n_permutations=199, seed=1)
pl.metadata_separation(sep);
```


    
![png](sle_cacoa_files/output_17_0.png)
    


The sample maps place the donors by the distances of their profiles, for all cell types together and for the composition;
color is the cohort, shape the condition.


```python
D = tl.sample_space(adata, "expression", sample_meta=meta)
pl.sample_map(D, meta, color_by="cohort", shape_by="condition", title="all cell types");
```


    
![png](sle_cacoa_files/output_19_0.png)
    



```python
Dc = tl.sample_space(adata, "composition", sample_meta=meta)
pl.sample_map(Dc, meta, color_by="cohort", shape_by="condition", title="composition");
```


    
![png](sle_cacoa_files/output_20_0.png)
    


On the expression map the cohort explains 17 % of the distances and the condition 6 %: the donors group by cohort first
(`C1` and `C4` apart from `C2`), and within a cohort by condition. The composition is much less structured by the cohort.

### Setting the model

The model adjusts for age and ancestry and treats the cohort as a grouping term: `(1 | cohort)` is not fitted, it restricts the
relabeling of the condition to within cohorts. Sex is left out (17 men) and so is the median UMI count; the sensitivity analysis
adds them.


```python
FORMULA = "~ condition + age + ethnicity + (1 | cohort)"
model = tl.set_model(adata, FORMULA, "condition", sample_meta=meta)
model
```




    Model: ~ condition + age + ethnicity + (1 | cohort)
           grouping term (1 | cohort): not fitted; the tested variable is exchanged within its levels
    Test: condition: SLE vs Healthy  (reference 'Healthy': matched a control-like name; to change: test = "condition: Healthy vs SLE")
           adjusted for age, ethnicity; permutations: block within 9 strata (> 10 million distinct); 220 of 261 samples can change their value; smallest p-value 0.001
           shift > 0: SLE samples differ from Healthy samples in a common direction, beyond within-group variability
    Samples: 261 used.   Issues: 1 note
      note: 'cohort': 1 of 4 levels hold one value of 'condition'; their samples keep it in every relabeling (220 of 261 samples can change their value)



The condition is exchanged within the cohorts, and within each cohort among donors of the same ancestry (9 strata). The 38
healthy donors of `C1` and the 3 African American patients of `C3` keep their label, so 220 of the 261 donors can change their
value. (R's report adds a note that age, a continuous covariate, moves with the relabeled rows: the exchange is approximate.)

## Composition

### Cluster-based


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM)
pl.composition(comp);
```


    
![png](sle_cacoa_files/output_26_0.png)
    


The classical monocytes and proliferating cells expand in SLE, the non-classical monocytes too; the CD4 T, B and NK cells
contract. The plasmacytoid dendritic cells (`pDC`) point down but do not pass (adjusted p 0.086).


```python
pl.contrast_tree(comp);
```


    
![png](sle_cacoa_files/output_28_0.png)
    



```python
pl.predicted_composition(comp);
```


    
![png](sle_cacoa_files/output_29_0.png)
    


The donors' own proportions, for the cell types with the smallest p-values:


```python
pl.composition_samples(comp, n_top=8);
```


    
![png](sle_cacoa_files/output_31_0.png)
    


The changes are shifts of broad distributions, not of a few donors.

### Cluster-free


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
![png](sle_cacoa_files/output_34_0.png)
    


The density map agrees with the composition: the classical monocytes gain density, most of the CD4 T cells lose it.

## Expression shifts

### Cluster-based

The size of each cell type's shift from the distance model, its significance from gsd; the margin counts the genes changed at a
gene-level FDR of 10 %.


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);
```


    
![png](sle_cacoa_files/output_37_0.png)
    


All seven major populations shift (adjusted p 0.0014), and so do the proliferating cells; the plasmablasts and plasmacytoid
dendritic cells do not (0.3), and they, like the proliferating cells, have too few donors with 10 or more cells for a magnitude.
The classical monocytes and CD4 T cells shift most (0.17), the conventional dendritic cells and NK cells least (0.07).

The genes behind the shifts of the cell types that change most:


```python
pl.shift_genes(gs);
```


    
![png](sle_cacoa_files/output_40_0.png)
    


The dispersion effect asks whether the patients differ more from each other than the healthy donors do:


```python
pl.expression_shifts(sh, effect="var");
```


    
![png](sle_cacoa_files/output_42_0.png)
    


They do, in all seven populations, most in the CD4 T cells: beyond the common shift, the patients vary more among
themselves.


```python
pl.shift_detail(sh, "cM", meta);
```


    
![png](sle_cacoa_files/output_44_0.png)
    


### Cluster-free


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, n_cores=N_CORES)
pl.shift_map(adata, sm);
```


    
![png](sle_cacoa_files/output_46_0.png)
    


The shift map calls nearly every cell: the expression change of SLE reaches every population, so the map adds no
localization beyond the cell-type test here.

Per cell type, the group test of each map: the density map, then the shift map.


```python
pl.map_summary_plot(adata, dm);
pl.map_summary_plot(adata, sm);
```


    
![png](sle_cacoa_files/output_49_0.png)
    



    
![png](sle_cacoa_files/output_49_1.png)
    


The shift summaries are significant for every population. The density summaries largely repeat the composition and differ
from it for the CD8 T cells (density lost, loading not significant) and the NK cells (depleted in the composition, no significant
density change).

## Differential expression and its function

Pseudobulk limma-voom on the same model; the grouping term enters as a random intercept per cohort (one within-cohort
correlation per cell type, estimated from its genes).


```python
de = tl.de_per_cell_type(adata, model, method="limma-voom")
de.results["cM"].head(10)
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
      <td>EIF4B</td>
      <td>-0.717685</td>
      <td>7.048577</td>
      <td>-8.703922</td>
      <td>3.455824e-16</td>
      <td>1.015948e-12</td>
      <td>-8.156252</td>
      <td>-7.128329</td>
      <td>0.255304</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>EPSTI1</td>
      <td>1.774150</td>
      <td>6.681632</td>
      <td>8.648934</td>
      <td>5.035678e-16</td>
      <td>1.015948e-12</td>
      <td>8.110633</td>
      <td>7.128329</td>
      <td>0.269699</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>BST2</td>
      <td>0.680707</td>
      <td>7.996020</td>
      <td>8.457142</td>
      <td>1.853380e-15</td>
      <td>2.492796e-12</td>
      <td>7.950782</td>
      <td>7.003706</td>
      <td>0.446388</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>3</th>
      <td>IFITM3</td>
      <td>1.758378</td>
      <td>9.331744</td>
      <td>8.413393</td>
      <td>2.489292e-15</td>
      <td>2.511073e-12</td>
      <td>7.914159</td>
      <td>7.002683</td>
      <td>0.633906</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>4</th>
      <td>ANXA2</td>
      <td>0.369274</td>
      <td>9.066924</td>
      <td>8.363827</td>
      <td>3.473610e-15</td>
      <td>2.803203e-12</td>
      <td>7.872595</td>
      <td>6.987253</td>
      <td>0.635767</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>5</th>
      <td>CHMP5</td>
      <td>0.780200</td>
      <td>6.452139</td>
      <td>8.322090</td>
      <td>4.594726e-15</td>
      <td>3.089953e-12</td>
      <td>7.837536</td>
      <td>6.973571</td>
      <td>0.195477</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>6</th>
      <td>LAP3</td>
      <td>0.981458</td>
      <td>7.131670</td>
      <td>8.218389</td>
      <td>9.175027e-15</td>
      <td>5.242554e-12</td>
      <td>7.750197</td>
      <td>6.898849</td>
      <td>0.285877</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>7</th>
      <td>MT2A</td>
      <td>1.221758</td>
      <td>9.150796</td>
      <td>8.199603</td>
      <td>1.039416e-14</td>
      <td>5.242554e-12</td>
      <td>7.734339</td>
      <td>6.898849</td>
      <td>0.574467</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>8</th>
      <td>IRF7</td>
      <td>1.191243</td>
      <td>6.219212</td>
      <td>8.124401</td>
      <td>1.709928e-14</td>
      <td>7.666176e-12</td>
      <td>7.670751</td>
      <td>6.844652</td>
      <td>0.187544</td>
      <td>1.0</td>
    </tr>
    <tr>
      <th>9</th>
      <td>LY6E</td>
      <td>1.497245</td>
      <td>8.806107</td>
      <td>8.053629</td>
      <td>2.725103e-14</td>
      <td>1.099579e-11</td>
      <td>7.610750</td>
      <td>6.792826</td>
      <td>0.585605</td>
      <td>1.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.de_counts(de);
```


    
![png](sle_cacoa_files/output_53_0.png)
    



```python
pl.volcano(de, "cM");
```


    
![png](sle_cacoa_files/output_54_0.png)
    


The classical monocytes have the most DE genes, the conventional dendritic cells the fewest. Most of the top genes of the
classical monocytes are interferon-stimulated (EPSTI1, IFITM3, IRF7, LY6E, ISG15, IFI6, IFI44): the interferon signature known
from SLE blood, a positive control for the analysis.

Gene-set enrichment: GSEA of the GO biological processes (MSigDB, downloaded once) on the genes ranked by their signed DE
z-score, one column per cell type.


```python
enr = tl.enrichment(de, "GO:BP", method="gsea")
pl.enrichment(enr);
```


    
![png](sle_cacoa_files/output_57_0.png)
    


In every population the leading increased sets are the antiviral and interferon responses, and translation and ribosome
biogenesis go down in all but the conventional dendritic cells. The top increased sets of the classical monocytes:


```python
t = enr.results["cM"]
t[t["NES"] > 0].sort_values(["padj", "NES"], ascending=[True, False]).head(15)[["term", "size", "NES", "padj"]]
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
      <th>91</th>
      <td>GOBP_DEFENSE_RESPONSE_TO_VIRUS</td>
      <td>124</td>
      <td>2.795738</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>164</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_VIRAL_GENOME_REPLI...</td>
      <td>31</td>
      <td>2.766837</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>97</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_VIRAL_PROCESS</td>
      <td>44</td>
      <td>2.738708</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>102</th>
      <td>GOBP_RESPONSE_TO_VIRUS</td>
      <td>166</td>
      <td>2.632296</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>139</th>
      <td>GOBP_RESPONSE_TO_TYPE_II_INTERFERON</td>
      <td>62</td>
      <td>2.556266</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>116</th>
      <td>GOBP_RESPONSE_TO_TYPE_I_INTERFERON</td>
      <td>43</td>
      <td>2.477407</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>107</th>
      <td>GOBP_REGULATION_OF_VIRAL_GENOME_REPLICATION</td>
      <td>47</td>
      <td>2.466821</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>125</th>
      <td>GOBP_REGULATION_OF_VIRAL_PROCESS</td>
      <td>79</td>
      <td>2.448280</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>80</th>
      <td>GOBP_NEGATIVE_REGULATION_OF_INNATE_IMMUNE_RESP...</td>
      <td>40</td>
      <td>2.441659</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>138</th>
      <td>GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION</td>
      <td>63</td>
      <td>2.408688</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>86</th>
      <td>GOBP_INTERFERON_MEDIATED_SIGNALING_PATHWAY</td>
      <td>49</td>
      <td>2.397037</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>130</th>
      <td>GOBP_INNATE_IMMUNE_RESPONSE</td>
      <td>364</td>
      <td>2.308816</td>
      <td>0.011026</td>
    </tr>
    <tr>
      <th>87</th>
      <td>GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PE...</td>
      <td>39</td>
      <td>2.318685</td>
      <td>0.011874</td>
    </tr>
    <tr>
      <th>169</th>
      <td>GOBP_RESPONSE_TO_INTERFERON_BETA</td>
      <td>21</td>
      <td>2.323232</td>
      <td>0.012864</td>
    </tr>
    <tr>
      <th>88</th>
      <td>GOBP_CELLULAR_RESPONSE_TO_TYPE_II_INTERFERON</td>
      <td>49</td>
      <td>2.271288</td>
      <td>0.021555</td>
    </tr>
  </tbody>
</table>
</div>



## What the covariates change

The same contrast without covariates and without the grouping term:


```python
comp_plain = tl.composition(adata, "~ condition", "condition", sample_meta=meta, n_randomizations=N_PERM)
gs_plain = tl.expression_shifts(adata, "~ condition", "condition", sample_meta=meta, n_permutations=N_PERM)
sh_plain = tl.expression_shifts(adata, "~ condition", "condition", sample_meta=meta, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
for c, title in [(comp_plain, "~ condition"), (comp, FORMULA)]:
    print(title); pl.composition(c)
```

    ~ condition



    
![png](sle_cacoa_files/output_61_1.png)
    


    ~ condition + age + ethnicity + (1 | cohort)



    
![png](sle_cacoa_files/output_61_3.png)
    



```python
for s, g, title in [(sh_plain, gs_plain, "~ condition"), (sh, gs, FORMULA)]:
    print(title); pl.expression_shifts(s, gsd=g)
```

    ~ condition



    
![png](sle_cacoa_files/output_62_1.png)
    


    ~ condition + age + ethnicity + (1 | cohort)



    
![png](sle_cacoa_files/output_62_3.png)
    


Without covariates the plasmacytoid dendritic cells are depleted and their expression shifts; with them neither passes. The
other results hold, and the shift magnitudes shrink by 5-20 % with the adjustment.

The sensitivity analysis refits the result under alternative adjustment sets: without covariates, without each adjusting
covariate, without the grouping term, with each covariate the screen flags (the median UMI count, sex) and with both (199
relabelings per model).


```python
models = {"unadjusted": "~ condition + (1 | cohort)", "current": FORMULA, "minus age": "~ condition + ethnicity + (1 | cohort)",
          "minus ethnicity": "~ condition + age + (1 | cohort)", "minus (1 | cohort)": "~ condition + age + ethnicity",
          "plus median.umi": "~ condition + age + ethnicity + median.umi + (1 | cohort)",
          "plus sex": "~ condition + age + ethnicity + sex + (1 | cohort)",
          "all screened": "~ condition + age + ethnicity + median.umi + sex + (1 | cohort)"}   # R's automatic set (checkSensitivity())
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=199, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](sle_cacoa_files/output_65_0.png)
    


The seven major populations are significant in all eight models, with magnitudes in a narrow range: for SLE against healthy
donors the cohort changes little, because both conditions are present in three of the four cohorts.


```python
csens = tl.check_composition_sensitivity(adata, model, formulas=models, n_permutations=199, current=comp)
pl.sensitivity(csens);
```


    
![png](sle_cacoa_files/output_67_0.png)
    


Five cell types are significant in all eight models. The pDC depletion is significant only without the grouping term
(`minus (1 | cohort)`) and lies within the band of shuffled labels otherwise; the NK depletion holds in every model except the one
without age; the cDC depletion only without ancestry or without covariates.

## Flare against managed disease


```python
pd.crosstab(meta["disease_state"], meta["cohort"])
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
      <th>cohort</th>
      <th>C1</th>
      <th>C2</th>
      <th>C3</th>
      <th>C4</th>
    </tr>
    <tr>
      <th>disease_state</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>healthy</th>
      <td>38</td>
      <td>12</td>
      <td>7</td>
      <td>42</td>
    </tr>
    <tr>
      <th>managed</th>
      <td>0</td>
      <td>109</td>
      <td>1</td>
      <td>36</td>
    </tr>
    <tr>
      <th>flare</th>
      <td>0</td>
      <td>0</td>
      <td>13</td>
      <td>0</td>
    </tr>
    <tr>
      <th>treated</th>
      <td>0</td>
      <td>0</td>
      <td>3</td>
      <td>0</td>
    </tr>
  </tbody>
</table>
</div>



All 13 flare samples were processed in cohort `C3`, which holds a single managed patient; the other managed patients are in
`C2` and `C4`. With the cohort as a grouping term, the model report says what is left to relabel:


```python
patients = meta.index[meta["disease_state"].isin(["flare", "managed"])]
ad_p = adata[adata.obs["sample"].isin(patients)].copy(); meta_p = meta.loc[patients].copy()
meta_p["disease_state"] = pd.Categorical(meta_p["disease_state"].astype(str), ["managed", "flare"])
tl.set_model(ad_p, "~ disease_state + age + ethnicity + (1 | cohort)", "disease_state: flare vs managed", sample_meta=meta_p)
```




    Model: ~ disease_state + age + ethnicity + (1 | cohort)
           grouping term (1 | cohort): not fitted; the tested variable is exchanged within its levels
    Test: disease_state: flare vs managed  (reference 'managed': given)
           adjusted for age, ethnicity; permutations: block within 8 strata (5 distinct); 5 of 159 samples can change their value; smallest p-value 0.2
           shift > 0: flare samples differ from managed samples in a common direction, beyond within-group variability
    Samples: 159 used.   Issues: 1 warning, 1 note
      warning: only 5 distinct permutations; the smallest attainable p-value is 0.2 -> fewer strata (grouping terms), or more samples
      note: 'cohort': 2 of 3 levels hold one value of 'disease_state'; their samples keep it in every relabeling (5 of 159 samples can change their value)



5 of the 159 patients can change their value, there are 5 distinct relabelings, and the smallest attainable p-value is 0.2:
nothing can be tested, and the model report says so before any analysis is run.


```python
Dp = tl.sample_space(ad_p, "expression", sample_meta=meta_p)
pl.sample_map(Dp, meta_p, color_by="cohort", shape_by="disease_state", title="patients, all cell types");
```


    
![png](sle_cacoa_files/output_74_0.png)
    


The flare samples (all in `C3`) lie in one region of the map, next to the managed patients of `C4`: on the map one cannot
tell whether the cohort or the disease state separates them.

Without the grouping term the contrast can be tested, but whatever differs between cohort `C3` and the others becomes part of
the flare effect:


```python
model_f = tl.set_model(ad_p, "~ disease_state + age + ethnicity", "disease_state: flare vs managed", sample_meta=meta_p)
comp_f = tl.composition(ad_p, model_f, n_randomizations=N_PERM)
gs_f = tl.expression_shifts(ad_p, model_f, n_permutations=N_PERM)
sh_f = tl.expression_shifts(ad_p, model_f, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.composition(comp_f, center="none"); pl.expression_shifts(sh_f, gsd=gs_f);
```


    
![png](sle_cacoa_files/output_77_0.png)
    



    
![png](sle_cacoa_files/output_77_1.png)
    


Without the cohort, flare and managed disease differ in the expression of every major population, with larger normalized
shifts (0.13-0.24) than between SLE and healthy donors; in the composition only the conventional dendritic cells are depleted.

Whether these differences belong to the flare or to the cohort can be checked on the healthy donors, who have no disease
state: the healthy donors of `C3` against those of the other cohorts, with the same covariates.


```python
healthy = meta.index[meta["condition"] == "Healthy"]
ad_h = adata[adata.obs["sample"].isin(healthy)].copy(); meta_h = meta.loc[healthy].copy()
meta_h["cohort.C3"] = pd.Categorical((meta_h["cohort"] == "C3").map({True: "C3", False: "other"}), ["other", "C3"])
model_h = tl.set_model(ad_h, "~ cohort.C3 + age + ethnicity", "cohort.C3: C3 vs other", sample_meta=meta_h)
comp_h = tl.composition(ad_h, model_h, n_randomizations=N_PERM)
gs_h = tl.expression_shifts(ad_h, model_h, n_permutations=N_PERM)
sh_h = tl.expression_shifts(ad_h, model_h, statistic="distance", n_permutations=N_PERM, min_samp_per_level=2)
pl.composition(comp_h, center="none"); pl.expression_shifts(sh_h, gsd=gs_h);
```


    
![png](sle_cacoa_files/output_80_0.png)
    



    
![png](sle_cacoa_files/output_80_1.png)
    


The 7 healthy donors of `C3` differ from the 92 others in the expression of all seven populations, in the T and B cells by
about as much as flare from managed disease (0.17-0.19); their composition does not differ. The expression differences between
flare and managed disease are of the kind the processing cohort alone produces, and these data cannot attribute them to the flare.
Separating the two would need flare and managed samples within the same cohorts.

## Robustness

How much each donor moves each shift when it is left out:


```python
pl.sample_influence(sh, meta);
```


    
![png](sle_cacoa_files/output_83_0.png)
    


The fit diagnostics: each donor's residual in each cell type and its influence on the estimate, for the shifts and the
composition.


```python
pl.fit_diagnostics(sh, meta);
```


    
![png](sle_cacoa_files/output_85_0.png)
    



```python
pl.fit_diagnostics(comp, meta);
```


    
![png](sle_cacoa_files/output_86_0.png)
    


No donor changes a shift or a loading by a standard error.

The donor distances left after the model's fixed part (condition, age, ancestry) is removed, colored by what the model leaves
out:


```python
D_res = tl.sample_space(adata, "expression", sample_meta=meta, adjust_for=["condition", "age", "ethnicity"])
for col in ["cohort", "sex", "disease_state"]:
    pl.sample_map(D_res, meta, color_by=col, shape_by="condition", title="residual after the model", adjusted=["condition", "age", "ethnicity"])
```


    
![png](sle_cacoa_files/output_89_0.png)
    



    
![png](sle_cacoa_files/output_89_1.png)
    



    
![png](sle_cacoa_files/output_89_2.png)
    


## Summary

- SLE against healthy donors, adjusted for age and ancestry and relabeled within processing cohorts: the classical monocytes and
  proliferating cells expand, the CD4 T, B and NK cells contract, and all seven major populations shift in expression, the
  classical monocytes and CD4 T cells most. The patients are also more heterogeneous than the healthy donors.
- The DE behind the shifts is led by the interferon response in every population; translation and ribosome biogenesis go down.
- The processing cohort is the largest structured source of variation in the expression, but both conditions are present in three
  of the four cohorts, and ignoring it changes little for SLE against healthy donors.
- The model matters for the plasmacytoid dendritic cells: their depletion is significant only when the condition is relabeled
  across cohorts, and their shift only without covariates.
- Flare against managed disease cannot be separated from the processing cohort: with the cohort as a grouping term nothing can be
  tested (5 relabelings), and without it the expression differences are as broad as those the cohort alone produces among healthy
  donors.


```python
import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}
```




    {'cacoa': '0.0.1',
     'numpy': '2.5.5',
     'pandas': '3.1.1',
     'scipy': '1.18.1',
     'anndata': '0.13.4'}


