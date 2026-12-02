Pulmonary fibrosis: IPF against control lungs (Habermann et al. 2020)
================

- [Initialization](#initialization)
- [The model](#the-model)
  - [The design](#the-design)
  - [What the covariates explain](#what-the-covariates-explain)
  - [Setting the model](#setting-the-model)
- [Composition](#composition)
  - [Cluster-based](#cluster-based)
  - [Cluster-free](#cluster-free)
- [Expression shifts](#expression-shifts)
  - [Cluster-based](#cluster-based-1)
  - [Cluster-free](#cluster-free-1)
- [Differential expression and its
  function](#differential-expression-and-its-function)
- [Robustness](#robustness)
  - [Single samples](#single-samples)
  - [Other models](#other-models)
- [Summary](#summary)
- [Session info](#session-info)

Habermann et al. (2020, Science Advances) profiled lungs of pulmonary
fibrosis patients and of organ donors by scRNA-seq. As in the Cacoa
preprint, the idiopathic pulmonary fibrosis (IPF) lungs and the controls
are kept: 22 samples (12 IPF, 10 control) and about 89,000 cells in 31
populations of the paper’s annotation. The lungs were processed at two
sites.

What this notebook shows beyond the quick start:

- a covariate that **cannot** be adjusted for: the age is almost aliased
  with the diagnosis (the controls are young donors, the IPF lungs come
  from transplant patients), and the model report says what an
  adjustment would rest on;
- a covariate that is strong in the data but harmless: the processing
  site, balanced between the arms;
- the dependence of the **cluster-free maps on the cell graph**: on the
  alignment graph of the preprint the density map misses populations
  that some lungs lack, on a Harmony graph of the same cells it finds
  them;
- differential expression and its functional interpretation, next to the
  expression shifts.

``` r
library(cacoa)
```

## Initialization

`prepare_pf_inputs.R` (next to this notebook) builds the input from the
preprint’s Conos object: the raw counts, the cell annotation, the cell
graph and UMAP of the Conos alignment, a Harmony graph and UMAP of the
same cells as an alternative, and the sample table (the study’s
per-library metadata aggregated to the lungs, with the number of cells,
the median UMI count and the median mitochondrial fraction per lung).

``` r
d <- readRDS(params$inputs)
str(d[c("counts", "sample.per.cell", "cell.groups", "embedding", "graph")], max.level = 1)
```

    List of 5
     $ counts         :Formal class 'dgCMatrix' [package "Matrix"] with 6 slots
     $ sample.per.cell: Factor w/ 22 levels "THD0001","THD0002",..: 1 1 1 1 1 1 1 1 1 1 ...
      ..- attr(*, "names")= chr [1:89326] "F01157_ACTGTCCAGATCCCGC" "F01157_GTCATTTAGTGCGATG" "F01157_AAACGGGTCCTTTCGG" "F01157_AAATGCCGTTCTGTTT" ...
     $ cell.groups    : Factor w/ 31 levels "AT1","AT2","B Cells",..: 4 4 24 24 24 24 24 24 24 24 ...
      ..- attr(*, "names")= chr [1:89326] "F01157_ACTGTCCAGATCCCGC" "F01157_GTCATTTAGTGCGATG" "F01157_AAACGGGTCCTTTCGG" "F01157_AAATGCCGTTCTGTTT" ...
     $ embedding      : num [1:89326, 1:2] 12.8 47.4 47.9 21.4 22.9 ...
      ..- attr(*, "dimnames")=List of 2
     $ graph          :Formal class 'dgCMatrix' [package "Matrix"] with 6 slots

``` r
d$sample.meta
```

            Diagnosis Processing_site Sample_Source  Chemistry Gender Age Tobacco
    THD0001   Control            TGen           DNA    5_prime      M  36       Y
    THD0002   Control            TGen           DNA    5_prime   <NA>  40    <NA>
    THD0005   Control            TGen           DNA    5_prime      M  NA    <NA>
    TILD001       IPF            TGen           NTI    5_prime      M  65       N
    TILD006       IPF            TGen           NTI    5_prime      F  72       Y
    TILD010       IPF            TGen           NTI    5_prime      F  74       N
    TILD015       IPF            TGen           NTI    5_prime      M  67       Y
    TILD028       IPF            TGen           NTI    5_prime      F  54       Y
    VUHD071   Control      Vanderbilt    Vanderbilt    5_prime      M  38       Y
    VUHD65    Control      Vanderbilt    Vanderbilt    5_prime      M  17       Y
    VUHD66    Control      Vanderbilt    Vanderbilt    5_prime      M  30       Y
    VUHD67    Control      Vanderbilt    Vanderbilt    5_prime      F  30       Y
    VUHD68    Control      Vanderbilt    Vanderbilt    5_prime      M  41       Y
    VUHD69    Control      Vanderbilt    Vanderbilt    5_prime      F  31       N
    VUHD70    Control      Vanderbilt    Vanderbilt    5_prime      M  54       Y
    VUILD53       IPF      Vanderbilt    Vanderbilt 3_prime_V2      F  56       Y
    VUILD59       IPF      Vanderbilt    Vanderbilt    5_prime      M  69       N
    VUILD60       IPF      Vanderbilt    Vanderbilt    5_prime      M  59       Y
    VUILD61       IPF      Vanderbilt    Vanderbilt    5_prime      M  66       Y
    VUILD63       IPF      Vanderbilt    Vanderbilt    5_prime      F  64       N
    VUILD64       IPF      Vanderbilt    Vanderbilt    5_prime      M  68       N
    VUILD65       IPF      Vanderbilt    Vanderbilt    5_prime      M  68       N
            Flowcell_ID n.cells median.umi percent.mt seq.saturation
    THD0001   H75C7DRXX    2218    11270.0   4.202246          69.30
    THD0002   H75C7DRXX    2647     8138.0   3.583093          53.00
    THD0005   H75C7DRXX    3494     4566.0   3.975558          68.10
    TILD001   HWYTFBBXX    2128     7156.5   3.363597          50.60
    TILD006   H75C7DRXX    3313     5209.0   4.424607          39.30
    TILD010   H75C7DRXX    1584     5526.0   4.158644          28.40
    TILD015   H75C7DRXX    6402     6243.5   3.412665          64.25
    TILD028   H75C7DRXX    4393     5084.0   4.645477          33.00
    VUHD071   H75C7DRXX    2195     3582.0   6.028051          24.70
    VUHD65    H5LLNDSXX    2552    10526.5   4.888157          90.50
    VUHD66    H5LLFDSXX    2802     7210.5   6.333184          83.50
    VUHD67    H5LLFDSXX    7612     6708.5   4.581390          71.50
    VUHD68    H5LM5DSXX    5815     9263.0   6.579316          67.80
    VUHD69    HWYTFBBXX     800     2771.5   3.962241          77.80
    VUHD70    HCKWNDSXX    1509     6938.0   4.507594          91.60
    VUILD53   H5LLGDSXX    1116     4502.5   5.240760          94.90
    VUILD59   H5LM5DSXX   15142     6804.0   6.595235          61.45
    VUILD60   H5LM5DSXX    8463     7572.0   9.379491          77.15
    VUILD61   HC73FDSXX    8408     8780.5   8.576853          78.90
    VUILD63   HH7HWDSXX    2124     4651.0   6.564424          80.90
    VUILD64   H75C7DRXX    1419     4229.0   9.849521          45.20
    VUILD65   H75C7DRXX    3190     5734.0   7.016695          53.60

`Sample_Source` is the processing site refined by the diagnosis (within
TGen the controls come from an organ-donor network, the IPF lungs from a
transplant institute). The 3’ chemistry was used for one sample only,
and the flowcell has too many levels for 22 samples.

``` r
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = d$embedding, graph = d$graph, n.cores = params$n.cores, verbose = FALSE)
cao$setOptions(n.permutations = params$n.permutations, seed = 1)
```

``` r
cao$plotEmbedding(color.by = c("cell.groups", "Diagnosis"), size = 0.1, alpha = 0.1, font.size = c(2, 3))
```

![](pf_cacoa_files/figure-gfm/embedding-1.png)<!-- -->

Macrophages and ciliated cells are the largest populations. IPF cells
dominate the ciliated and secretory epithelium (`SCGB3A2+`, `MUC5B+`,
`Basal`, `KRT5-/KRT17+`), control cells the AT2 cells and part of the
macrophages; the lymphocytes mix.

## The model

### The design

The design check works on the sample table alone: the associations
between the covariates, the balance of each covariate over the two arms,
and the problems a model that adjusts for them would have.

``` r
print(cao$checkDesign(test = "Diagnosis"))
```

    Design check: 22 samples, 11 covariates, test variable 'Diagnosis'
      association with 'Diagnosis': Age 0.89, Sample_Source 0.53, percent.mt 0.33, Tobacco 0.32, seq.saturation 0.27, median.umi 0.27, n.cells 0.25, Processing_site 0.00, Chemistry 0.00, Gender 0.00
      Warning (6):
        - 'Sample_Source' is strongly associated with 'Diagnosis' (0.53): adjusting for it estimates the Diagnosis effect not explained by Sample_Source -> consider reporting both models (cao$checkSensitivity())
        - 11 of 12 'IPF' samples have 'Age' above the range of 'Control' (17-54): adjusted for 'Age', the Diagnosis effect there rests on a fitted trend of 'Age' beyond the values observed in 'Control' -> compare with the samples in the common range of 'Age' (cao$excludeSamples())
        - 'Age' is strongly associated with 'Diagnosis' (0.89): adjusting for it estimates the Diagnosis effect not explained by Age -> consider reporting both models (cao$checkSensitivity())
        - 3 of 12 'IPF' samples have 'n.cells' above the range of 'Control' (800-7610): adjusted for 'n.cells', the Diagnosis effect there rests on a fitted trend of 'n.cells' beyond the values observed in 'Control' -> compare with the samples in the common range of 'n.cells' (cao$excludeSamples())
        - 5 of 10 'Control' samples have 'median.umi' outside the range of 'IPF' (4230-8780): adjusted for 'median.umi', the Diagnosis effect there rests on a fitted trend of 'median.umi' beyond the values observed in 'IPF' -> compare with the samples in the common range of 'median.umi' (cao$excludeSamples())
        - 7 of 12 'IPF' samples have 'percent.mt' outside the range of 'Control' (3.58-6.58): adjusted for 'percent.mt', the Diagnosis effect there rests on a fitted trend of 'percent.mt' beyond the values observed in 'Control' -> compare with the samples in the common range of 'percent.mt' (cao$excludeSamples())
      Note (19):
        - 'Processing_site' and 'Sample_Source' are associated (0.97) -> adjusting for both estimates each one's unique contribution only
        - 'Sample_Source' and 'Age' are associated (0.51) -> adjusting for both estimates each one's unique contribution only
        - 'Age' and 'Tobacco' are associated (0.43) -> adjusting for both estimates each one's unique contribution only
        - 'Gender' and 'median.umi' are associated (0.48) -> adjusting for both estimates each one's unique contribution only
        - 'Tobacco' and 'median.umi' are associated (0.41) -> adjusting for both estimates each one's unique contribution only
        - 'n.cells' and 'median.umi' are associated (0.43) -> adjusting for both estimates each one's unique contribution only
        - 'Processing_site' and 'percent.mt' are associated (0.64) -> adjusting for both estimates each one's unique contribution only
        - 'Sample_Source' and 'percent.mt' are associated (0.64) -> adjusting for both estimates each one's unique contribution only
        - 'Gender' and 'percent.mt' are associated (0.32) -> adjusting for both estimates each one's unique contribution only
        - 'Processing_site' and 'seq.saturation' are associated (0.49) -> adjusting for both estimates each one's unique contribution only
        - 'Sample_Source' and 'seq.saturation' are associated (0.57) -> adjusting for both estimates each one's unique contribution only
        - 'Chemistry' and 'seq.saturation' are associated (0.34) -> adjusting for both estimates each one's unique contribution only
        - 'Age' and 'seq.saturation' are associated (0.44) -> adjusting for both estimates each one's unique contribution only
        - 2 empty cell(s) in Diagnosis x Sample_Source -> the design is unbalanced; a marginal contrast cannot average over empty cells
        - 1 cell(s) of Diagnosis x Chemistry hold a single sample -> estimates in those cells rest on one sample
        - 1 empty cell(s) in Diagnosis x Chemistry -> the design is unbalanced; a marginal contrast cannot average over empty cells
        - 1 cell(s) of Diagnosis x Tobacco hold a single sample -> estimates in those cells rest on one sample
        - 'Tobacco' differs between the levels of 'Diagnosis' (association 0.32) -> adjust for 'Tobacco' and compare with the unadjusted result (cao$checkSensitivity())
        - 'percent.mt' differs between the levels of 'Diagnosis' (association 0.33) -> adjust for 'percent.mt' and compare with the unadjusted result (cao$checkSensitivity())

``` r
cao$plotDesign("associations")
```

![](pf_cacoa_files/figure-gfm/plot-design-assoc-1.png)<!-- -->

``` r
cao$plotDesign("balance")
```

![](pf_cacoa_files/figure-gfm/plot-design-balance-1.png)<!-- -->

Age is the problem: the controls are 17-54 years old, the IPF patients
54-74, an association of 0.89 with the diagnosis. `Sample_Source` is
flagged for the same reason (it is the diagnosis within TGen). The
processing site, the chemistry and the sex are balanced between the
arms; smoking and the mitochondrial fraction differ moderately.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample
expression distances of every cell type, alone (marginal) and adjusted
for the other screened covariates (partial).

``` r
cao$screenCovariates(covariates = c("Diagnosis", "Processing_site", "Age", "Gender", "Tobacco", "seq.saturation", "n.cells",
                                    "median.umi", "percent.mt"))
```

``` r
cao$plotCovariateScreen()
```

![](pf_cacoa_files/figure-gfm/plot-screen-1.png)<!-- -->

``` r
cao$plotCovariateSummary(mode = "marginal")
```

![](pf_cacoa_files/figure-gfm/plot-screen-summary-1.png)<!-- -->

The processing site is the strongest covariate, followed by the
mitochondrial fraction (tied to the site), the diagnosis and the age.
The diagnosis and the age have the same profile across cell types, which
is the aliasing of the design check: adjusted for each other, both
shrink.

The variance partition splits the between-sample variation of each cell
type into the part only the diagnosis explains, the part only the site
or the age explains, and the shared part:

``` r
cao$plotVariancePartition(c("Diagnosis", "Processing_site", "Age"))
```

![](pf_cacoa_files/figure-gfm/plot-varpart-1.png)<!-- -->

The sample maps show the same structure without a model: the samples in
two dimensions (MDS of their distances) for one cell type, for all cell
types together, and for the composition.

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(cell.type = "Transitional AT2", color.by = "Processing_site", shape.by = "Diagnosis"),
  cao$plotSampleDistances(color.by = "Diagnosis", shape.by = "Processing_site"),
  cao$plotSampleDistances(space = "composition", color.by = "Diagnosis", shape.by = "Processing_site"),
  ncol = 3)
```

![](pf_cacoa_files/figure-gfm/plot-sample-maps-1.png)<!-- -->

Colored by the age, the samples over all cell types order along the same
axis as the diagnosis: the aliasing again.

``` r
cao$plotSampleDistances(color.by = "Age", shape.by = "Diagnosis")
```

![](pf_cacoa_files/figure-gfm/plot-sample-map-age-1.png)<!-- -->

Metadata separation asks the same question of every column of the sample
table at once, on the distances combined over all cell types (the
covariate screen’s “all cell types” row, each column alone):

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

![](pf_cacoa_files/figure-gfm/metadata-separation-1.png)<!-- -->

### Setting the model

The model contains the diagnosis only; the reference level is `Control`.

``` r
cao$setModel(~ Diagnosis, test = "Diagnosis")
cao$model
```

    Model: ~Diagnosis      dispersion: ~Diagnosis
    Test: Diagnosis: IPF vs Control  (reference 'Control': matched a control-like name; to change: test = "Diagnosis: Control vs IPF")
           unadjusted; permutations: block (646,646 distinct); 22 of 22 samples can change their value; smallest p-value 0.001
           shift > 0: IPF samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 22 used.   Issues: none

Could the age be adjusted for? The model report of the age-adjusted
model says what that adjustment would rest on:

``` r
print(cao$checkDesign(formula = ~ Diagnosis + Age, test = "Diagnosis"))
```

    Design check: 22 samples, 11 covariates, test variable 'Diagnosis'
      model: 3 parameters, 18 residual degrees of freedom
      permutations for 'Diagnosis: IPF vs Control': freedman-lane, 5.109094e+19 distinct (smallest p 0.001)
      association with 'Diagnosis': Age 0.89, Sample_Source 0.53, percent.mt 0.33, Tobacco 0.32, seq.saturation 0.27, median.umi 0.27, n.cells 0.25, Processing_site 0.00, Chemistry 0.00, Gender 0.00
      Warning (7):
        - 11 of 12 'IPF' samples have 'Age' above the range of 'Control' (17-54): adjusted for 'Age', the Diagnosis effect there rests on a fitted trend of 'Age' beyond the values observed in 'Control' -> compare with the samples in the common range of 'Age' (cao$excludeSamples())
        - 'Age' is strongly associated with 'Diagnosis' (0.89): adjusting for it estimates the Diagnosis effect not explained by Age -> consider reporting both models (cao$checkSensitivity())
        - 'Sample_Source' is strongly associated with 'Diagnosis' (0.53): adjusting for it estimates the Diagnosis effect not explained by Sample_Source -> consider reporting both models (cao$checkSensitivity())
        - 3 of 12 'IPF' samples have 'n.cells' above the range of 'Control' (800-7610): adjusted for 'n.cells', the Diagnosis effect there rests on a fitted trend of 'n.cells' beyond the values observed in 'Control' -> compare with the samples in the common range of 'n.cells' (cao$excludeSamples())
        - 5 of 10 'Control' samples have 'median.umi' outside the range of 'IPF' (4230-8780): adjusted for 'median.umi', the Diagnosis effect there rests on a fitted trend of 'median.umi' beyond the values observed in 'IPF' -> compare with the samples in the common range of 'median.umi' (cao$excludeSamples())
        - 7 of 12 'IPF' samples have 'percent.mt' outside the range of 'Control' (3.58-6.58): adjusted for 'percent.mt', the Diagnosis effect there rests on a fitted trend of 'percent.mt' beyond the values observed in 'Control' -> compare with the samples in the common range of 'percent.mt' (cao$excludeSamples())
        - 1 sample(s) dropped for missing covariate values: THD0005 -> complete the metadata or remove the covariate
      Note (20):
        - 'Age' and 'Sample_Source' are associated (0.51) -> adjusting for both estimates each one's unique contribution only
        - 'Processing_site' and 'Sample_Source' are associated (0.97) -> adjusting for both estimates each one's unique contribution only
        - 'Age' and 'Tobacco' are associated (0.43) -> adjusting for both estimates each one's unique contribution only
        - 'Gender' and 'median.umi' are associated (0.48) -> adjusting for both estimates each one's unique contribution only
        - 'Tobacco' and 'median.umi' are associated (0.41) -> adjusting for both estimates each one's unique contribution only
        - 'n.cells' and 'median.umi' are associated (0.43) -> adjusting for both estimates each one's unique contribution only
        - 'Processing_site' and 'percent.mt' are associated (0.64) -> adjusting for both estimates each one's unique contribution only
        - 'Sample_Source' and 'percent.mt' are associated (0.64) -> adjusting for both estimates each one's unique contribution only
        - 'Gender' and 'percent.mt' are associated (0.32) -> adjusting for both estimates each one's unique contribution only
        - 'Age' and 'seq.saturation' are associated (0.44) -> adjusting for both estimates each one's unique contribution only
        - 'Processing_site' and 'seq.saturation' are associated (0.49) -> adjusting for both estimates each one's unique contribution only
        - 'Sample_Source' and 'seq.saturation' are associated (0.57) -> adjusting for both estimates each one's unique contribution only
        - 'Chemistry' and 'seq.saturation' are associated (0.34) -> adjusting for both estimates each one's unique contribution only
        - 2 empty cell(s) in Diagnosis x Sample_Source -> the design is unbalanced; a marginal contrast cannot average over empty cells
        - 1 cell(s) of Diagnosis x Chemistry hold a single sample -> estimates in those cells rest on one sample
        - 1 empty cell(s) in Diagnosis x Chemistry -> the design is unbalanced; a marginal contrast cannot average over empty cells
        - 1 cell(s) of Diagnosis x Tobacco hold a single sample -> estimates in those cells rest on one sample
        - 'Tobacco' differs between the levels of 'Diagnosis' (association 0.32) -> adjust for 'Tobacco' and compare with the unadjusted result (cao$checkSensitivity())
        - 'percent.mt' differs between the levels of 'Diagnosis' (association 0.33) -> adjust for 'percent.mt' and compare with the unadjusted result (cao$checkSensitivity())
        - test 'Diagnosis: IPF vs Control': continuous covariate(s) -> Freedman-Lane residual permutation (approximate; conservative for shift) -> exact block permutations need discrete covariates only

Only a fifth of the variance of the diagnosis is independent of the age,
and 11 of the 12 IPF samples are older than every control: adjusted for
age, the IPF effect would be estimated from a straight-line age trend
continued beyond the controls’ ages. The notebook keeps the
diagnosis-only model; the age-adjusted fit appears in the robustness
section as a check, not as the result.

## Composition

### Cluster-based

The loadings of the cell-type proportions, relative to a reference set
of cell types that do not change among themselves:

``` r
cao$estimateComposition()
cao$plotComposition()
```

![](pf_cacoa_files/figure-gfm/composition-1.png)<!-- -->

Five epithelial populations change (filled points, adjusted p \< 0.05):
the basal cells, the `SCGB3A2+` secretory cells and the aberrant
basaloid `KRT5-/KRT17+` cells expand in IPF, the AT1 and transitional
AT2 cells contract. This is the picture of the paper: the alveolar
epithelium is lost and airway-type epithelium takes its place. Two
alternative views of the same fit:

- `center = "none"` draws the loadings relative to the geometric mean of
  all cell types instead of the reference set;
- the contrast tree explains the change with as few balances as
  possible: each node compares the geometric-mean proportions of its two
  sides between the conditions.

``` r
cao$plotContrastTree()
```

![](pf_cacoa_files/figure-gfm/contrast-tree-1.png)<!-- -->

The predicted proportions at the two conditions do not depend on a
reference:

``` r
cao$plotCodaCellTypes(value = "predicted")
```

![](pf_cacoa_files/figure-gfm/predicted-proportions-1.png)<!-- -->

### Cluster-free

The density map asks the composition question without the annotation: in
diffusion neighborhoods of the cell graph, whether the cells of one
condition are denser. The panels show the change of the density (log2
fold change), its z-score against the null pooled over the cells, and
the adjusted z-score; the outlines mark the regions where most cells are
significant.

``` r
cao$estimateDensityMap()
cao$plotDensityMap()
```

![](pf_cacoa_files/figure-gfm/density-1.png)<!-- -->

On this graph, the alignment of the preprint, no region passes the
threshold, although the composition analysis calls the basal,
`SCGB3A2+`, `KRT5-/KRT17+` and AT1 changes clearly. The map points the
right way (the basal cells are the strongest region), but the per-cell
effects are far smaller than the compositional fold changes.

#### The map depends on the graph

The reason is the graph, not the test. The Conos alignment links the
cells of every lung to the cells of the other lungs, and a population
that a lung lacks is linked to that lung through other cell types: the
diffusion neighborhood of a basal cell keeps only two thirds of its
weight on basal cells, that of an AT1 cell a fifth. A Harmony graph of
the same cells (30 nearest neighbors on a Harmony-corrected PCA) has no
such links. The same analysis on it:

``` r
cao.h <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                   embedding = d$alternatives$harmony$embedding, graph = d$alternatives$harmony$graph, n.cores = params$n.cores, verbose = FALSE)
cao.h$setOptions(n.permutations = params$n.permutations, seed = 1)
cao.h$setModel(~ Diagnosis, test = "Diagnosis")
cao.h$estimateDensityMap()
cao.h$plotDensityMap()
```

![](pf_cacoa_files/figure-gfm/density-harmony-1.png)<!-- -->

On the Harmony graph the map calls the region of the basal,
`KRT5-/KRT17+` and `SCGB3A2+` cells, in agreement with the composition.
It also calls two small myeloid regions (part of the dendritic cells and
a group of macrophages), which the composition, working on whole cell
types, does not see. The lesson is general: a cluster-free map is only
as good as the graph, and a graph that integrates samples aggressively
can hide a population that only some samples have. The cohorts of the
other notebooks, whose populations are present in every sample, are not
affected.

## Expression shifts

### Cluster-based

For each cell type, the size of the shift comes from the distances
between the samples’ pseudobulk profiles (the normalized shift, with the
noise band of the relabelings and a jackknife interval); its
significance comes from gsd, which sums the per-gene changes against a
sampling-noise model. The margin counts the genes changed at a
gene-level FDR of 10 %.

``` r
cao$estimateExpressionShifts()
```

``` r
cao$plotExpressionShifts()
```

![](pf_cacoa_files/figure-gfm/plot-shifts-1.png)<!-- -->

The genes behind the shifts: the top genes of the gene-level test in the
cell types that shift most, dots for the genes changed at a gene-level
FDR of 10 % (size \|z\|, color the log2 fold change):

``` r
cao$plotExpressionShiftGenes()
```

![](pf_cacoa_files/figure-gfm/shift-genes-1.png)<!-- -->

19 of the 30 tested cell types shift significantly. The largest shifts
are in the epithelium (proliferating epithelial cells, transitional AT2,
differentiating ciliated and `MUC5B+` secretory cells, AT2) and the
endothelium; the stromal and myeloid populations shift less, and the
lymphocytes (T, NK, B and plasma cells) not at all. Three
disease-associated populations (`KRT5-/KRT17+`, `PLIN2+ Fibroblasts`,
`HAS1 High Fibroblasts`) have at most one control sample and cannot be
tested.

The dispersion change (`effect = "var"`: the log2 ratio of the
within-condition spread, at equal cell numbers) asks whether one
condition is more heterogeneous:

``` r
cao$plotExpressionShifts(effect = "var")
```

![](pf_cacoa_files/figure-gfm/plot-var-1.png)<!-- -->

One cell type in detail: the samples on the first two MDS axes of its
distances, and each sample’s distance to its condition’s center.

``` r
cao$plotShiftDetail("Transitional AT2")
```

![](pf_cacoa_files/figure-gfm/plot-shift-detail-1.png)<!-- -->

### Cluster-free

The expression-shift map tests every neighborhood with the same per-gene
statistic: the shift magnitude, its z-score against the pooled null and
the adjusted z-score.

`keep.genes = TRUE` keeps the per-gene evidence of the map, for the gene
programs below.

``` r
cao$estimateShiftMap(keep.genes = TRUE)
cao$plotShiftMap(font.size = c(2, 3))
```

![](pf_cacoa_files/figure-gfm/shift-map-1.png)<!-- -->

The map agrees with the cluster-based result and extends it: the
strongest regions are AT1, the `KRT5-/KRT17+` cells (which could not be
tested per cell type), the basal, transitional AT2 and secretory cells,
and the disease-associated fibroblast states, also untestable per cell
type, are shifted too. Per cell type, both maps are summarized by an
exact group-level permutation test of the type’s mean statistic (the
label gives the share of the type’s cells called):

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

![](pf_cacoa_files/figure-gfm/map-summary-1.png)<!-- -->

On this graph the density map calls no cell type, as above. The shift
map calls 26 of the 31 cell types, most of them in nearly all of their
cells; only the T, NK and B cells, the mast cells and the plasmacytoid
dendritic cells are not called.

#### Gene programs

Which genes change together, and where: the genes changed in the shift
map, clustered into programs by the correlation of their changes over
the cells. Each program has a score per cell (where it changes) and
member genes; programs are found and described on the same data, so they
are descriptive.

The 1,000 genes changed in the most cells are clustered (`n.top.genes`).
Genes changed in only a few cells add noise rather than structure to the
clustering.

``` r
cao$estimateGenePrograms(source = "shift.map", n.top.genes = 1000)
```

``` r
cao$plotGeneProgramScores()
```

![](pf_cacoa_files/figure-gfm/gene-program-scores-1.png)<!-- -->

Many programs are broad: they change in most cell types at once, up
(red) or down (blue) in IPF. Program 1, for example, is lower in IPF in
almost every population except the ciliated cells. Its top genes (the
z-scores of the map per gene, below) include `TXNIP`, `CDKN1B` and
`PIK3IP1`, genes of quiescent, nutrient-starved cells. A change that
spans all cell types can be biology of the diseased lung or a difference
in how the explanted and the donor lungs were handled; the map alone
cannot tell.

``` r
cao$plotGeneProgramGenes(program.id = 1)
```

![](pf_cacoa_files/figure-gfm/gene-program-genes-1.png)<!-- -->

To test programs, the split-sample test finds them on a random half of
the samples and tests each one on the other half, by the shift map on
its genes alone:

``` r
split <- cao$testGeneProgramsSplit(n.programs = 8)
split$summary
```

      program n.genes n.cells.tested     called  median.z group.p.min
    1       1     168          52609 0.00000000 1.3246646       0.007
    2       2     182          52609 0.45184284 1.5853969       0.010
    3       3     137          52609 0.70356783 1.9481311       0.005
    4       4     126          52609 0.46484442 1.5936475       0.003
    5       5     172          52609 0.00000000 0.4219730       0.036
    6       6     111          52609 0.08941436 1.5393719       0.003
    7       7      60          52609 0.08831189 0.9493862       0.003
    8       8      44          52609 0.00000000 0.9227226       0.003

All eight programs found on the discovery half have a group-level
p-value of 0.036 or less on the test half (`group.p.min`, the smallest
over the cell types). Five of them are also called cell by cell in part
of the map (`called`, the share of the tested cells, up to 70 %); the
other three hold only as a shift of whole cell types.

## Differential expression and its function

Differential expression asks which genes change, so that the change can
be interpreted; it is not a measure of how much a cell type changed. Its
counts follow the statistical power (the number of samples and cells),
which is why the shift plot above shows them only as a margin.
Pseudobulk limma-voom on the same model; positive fold changes are
higher in IPF:

``` r
cao$estimateDEPerCellType(test = "limma-voom")
head(cao$test.results$de[["Transitional AT2"]]$res[, c("Gene", "log2FoldChange", "pvalue", "padj", "CellFrac")], 10)
```

             Gene log2FoldChange       pvalue         padj   CellFrac
    PDLIM3 PDLIM3       4.350143 5.460202e-08 0.0005487503 0.17089844
    SCG5     SCG5       3.704458 2.460857e-07 0.0012365805 0.09765625
    CRIP2   CRIP2       2.953931 6.544311e-07 0.0021690423 0.62597656
    DKK3     DKK3       4.681394 1.083223e-06 0.0021690423 0.14160156
    SPOCK2 SPOCK2       3.828859 1.108680e-06 0.0021690423 0.13085938
    LGALS1 LGALS1       3.933488 1.294951e-06 0.0021690423 0.41113281
    SEPW1   SEPW1       1.962414 1.534500e-06 0.0021887361 0.93261719
    NXN       NXN       1.925878 1.748695e-06 0.0021887361 0.25195312
    NDNF     NDNF       2.230107 2.419883e-06 0.0021887361 0.55078125
    FBXO2   FBXO2       2.278479 2.562438e-06 0.0021887361 0.21093750

``` r
cao$plotDECounts()
```

![](pf_cacoa_files/figure-gfm/plot-de-counts-1.png)<!-- -->

``` r
cao$plotVolcano(cell.types = "Transitional AT2")
```

![](pf_cacoa_files/figure-gfm/plot-volcano-1.png)<!-- -->

Gene-set enrichment (GSEA over the GO biological processes) ranks the
genes of each cell type by their signed DE z-score. The collapsed
heatmaps group the enriched terms into clusters named by their most
frequent words, one column per cell type, separately for the terms up
and down in IPF:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](pf_cacoa_files/figure-gfm/plot-gsea-up-1.png)<!-- -->

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](pf_cacoa_files/figure-gfm/plot-gsea-down-1.png)<!-- -->

Up in IPF are adhesion, junction, actin and migration terms, strongest
in the transitional AT2, AT2 and ciliated cells, and leukocyte
activation terms in the lymphocytes and myeloid cells. Down in IPF are
translation, ribosome and mitochondrial respiration terms across the
epithelium and the fibroblasts. The top terms of the transitional AT2
cells are extracellular-matrix, adhesion and migration terms, the
program of the aberrant alveolar repair described in the paper:

``` r
cao$plotEnrichment(cell.type = "Transitional AT2", name = "GSEA", genes = "up", n = 15)
```

![](pf_cacoa_files/figure-gfm/plot-gsea-tat2-1.png)<!-- -->

## Robustness

### Single samples

How much each sample moves each shift when it is left out (in jackknife
standard errors):

``` r
cao$plotSampleInfluence()
```

![](pf_cacoa_files/figure-gfm/plot-influence-1.png)<!-- -->

The sample distances left after the diagnosis is removed, colored by the
covariates the model leaves out:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "Processing_site", shape.by = "Diagnosis"),
                   cao$plotSampleDistances(values = "residual", color.by = "Tobacco", shape.by = "Diagnosis"),
                   cao$plotSampleDistances(values = "residual", color.by = "Age", shape.by = "Diagnosis"), ncol = 3)
```

![](pf_cacoa_files/figure-gfm/residual-maps-1.png)<!-- -->

The processing site still structures the residual distances (adjusted R²
0.10, p 0.001): it is balanced between the arms, so it widens the
within-arm spread without biasing the comparison. Smoking and the age do
not (R² below zero): whatever the age contributes goes with the
diagnosis.

The fit diagnostics: each sample’s residual in each cell type (how far
it lies from its fitted position) and its influence (how much leaving it
out moves the estimate), for the shifts and for the composition:

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "Processing_site")
```

![](pf_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png)<!-- -->

``` r
cao$plotFitDiagnostics("composition", color.by = "Processing_site")
```

![](pf_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png)<!-- -->

### Other models

The shifts refitted under alternative adjustment sets: the site, the
age, the mitochondrial fraction, and site and age together.

``` r
cao$checkSensitivity(covariate.sets = list(current = ~ Diagnosis, "plus Processing_site" = ~ Diagnosis + Processing_site,
                                           "plus Age" = ~ Diagnosis + Age, "plus percent.mt" = ~ Diagnosis + percent.mt,
                                           "plus site and Age" = ~ Diagnosis + Processing_site + Age))
```

``` r
cao$plotSensitivity()
```

![](pf_cacoa_files/figure-gfm/plot-sensitivity-1.png)<!-- -->

Adjusting for the site keeps the picture; adjusting for the age leaves
almost nothing significant and makes the estimates erratic. That is not
evidence that the IPF effect is an age effect: with an association of
0.89, “IPF at equal age” is estimated from almost no information, and
the age-adjusted models say only that the two cannot be separated in
this design.

The same check for the composition:

``` r
cao$checkSensitivity(analysis = "composition", covariate.sets = list(current = ~ Diagnosis, "plus Processing_site" = ~ Diagnosis + Processing_site,
                                                                     "plus Age" = ~ Diagnosis + Age, "plus percent.mt" = ~ Diagnosis + percent.mt))
```

``` r
cao$plotSensitivity(analysis = "composition")
```

![](pf_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png)<!-- -->

The AT1, basal and `SCGB3A2+` loadings are stable: significant with the
site and with the mitochondrial fraction in the model, and not with the
age, for the same reason as above.

## Summary

- IPF lung differs from control lung in expression in most epithelial
  populations and the endothelium, less in the stromal and myeloid
  populations, not in the lymphocytes (19 of 30 cell types shift).
- The composition shows the expansion of the basal, secretory and
  aberrant basaloid epithelium and the loss of AT1 and transitional AT2
  cells, as in the paper. The cluster-free expression map adds the
  aberrant basaloid epithelium, which cannot be tested per cell type.
- The density map depends on the graph: on the preprint’s alignment it
  calls nothing, on a Harmony graph it calls the populations the
  composition finds.
- The processing site is the strongest covariate in the data but
  balanced between the arms, and adjusting for it changes little.
- The gene programs of the shift map are broad and replicate across
  halves of the samples; enrichment points to adhesion and migration up,
  translation and respiration down in IPF.
- The age is aliased with the diagnosis: it cannot be adjusted for, and
  the age-adjusted models say so rather than contradicting the main
  result.

## Session info

``` r
sessionInfo()
```

    R version 4.5.1 (2025-06-13)
    Platform: x86_64-pc-linux-gnu
    Running under: Red Hat Enterprise Linux 10.2 (Coughlan)

    Matrix products: default
    BLAS/LAPACK: FlexiBLAS OPENBLAS;  LAPACK version 3.12.0

    locale:
     [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
     [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
     [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   

    time zone: Europe/Vienna
    tzcode source: system (glibc)

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] cacoa_0.5.0  Matrix_1.7-6

    loaded via a namespace (and not attached):
      [1] DBI_1.3.0                   gson_0.2.2                 
      [3] rlang_1.3.0                 magrittr_2.0.4             
      [5] DOSE_4.4.0                  matrixStats_1.5.0          
      [7] compiler_4.5.1              RSQLite_3.53.3             
      [9] coda.base_1.0.8             sccore_1.0.7               
     [11] png_0.1-9                   systemfonts_1.3.1          
     [13] vctrs_0.7.3                 reshape2_1.4.5             
     [15] stringr_1.5.2               pkgconfig_2.0.3            
     [17] crayon_1.5.3                fastmap_1.2.0              
     [19] XVector_0.50.0              labeling_0.4.3             
     [21] rmarkdown_2.30              enrichplot_1.30.5          
     [23] purrr_1.1.0                 bit_4.6.0                  
     [25] xfun_0.53                   cachem_1.1.0               
     [27] aplot_0.3.2                 jsonlite_2.0.0             
     [29] blob_1.3.0                  tidydr_0.0.7               
     [31] DelayedArray_0.36.1         BiocParallel_1.44.0        
     [33] tweenr_2.0.3                irlba_2.4.1                
     [35] cluster_2.1.8.3             parallel_4.5.1             
     [37] R6_2.6.1                    stringi_1.8.7              
     [39] RColorBrewer_1.1-3          GenomicRanges_1.62.1       
     [41] GOSemSim_2.36.0             SummarizedExperiment_1.40.0
     [43] Rcpp_1.1.2                  Seqinfo_1.0.0              
     [45] knitr_1.50                  ggtangle_0.1.5             
     [47] R.utils_2.13.0              IRanges_2.44.0             
     [49] splines_4.5.1               igraph_2.3.4               
     [51] tidyselect_1.2.1            abind_1.4-8                
     [53] qvalue_2.42.0               yaml_2.3.10                
     [55] codetools_0.2-20            lattice_0.23-1             
     [57] tibble_3.3.0                plyr_1.8.9                 
     [59] Biobase_2.70.0              treeio_1.34.0              
     [61] withr_3.0.2                 KEGGREST_1.50.0            
     [63] S7_1.0.0                    evaluate_1.0.5             
     [65] gridGraphics_0.5-1          scatterpie_0.2.6           
     [67] polyclip_1.10-7             Biostrings_2.78.0          
     [69] pillar_1.11.1               ggtree_4.0.5               
     [71] MatrixGenerics_1.22.0       stats4_4.5.1               
     [73] clusterProfiler_4.18.4      ggfun_0.2.2                
     [75] generics_0.1.4              S4Vectors_0.48.1           
     [77] ggplot2_4.0.4               scales_1.4.0               
     [79] tidytree_0.4.9              glue_1.8.0                 
     [81] gdtools_0.6.0               lazyeval_0.2.3             
     [83] tools_4.5.1                 ggnewscale_0.5.2           
     [85] data.table_1.18.6.1         locfit_1.5-9.12            
     [87] fgsea_1.36.2                ggiraph_0.9.7              
     [89] fs_1.6.6                    fastmatch_1.1-8            
     [91] cowplot_1.2.0               grid_4.5.1                 
     [93] tidyr_1.3.2                 ape_5.8-1                  
     [95] AnnotationDbi_1.72.0        nlme_3.1-172               
     [97] patchwork_1.3.2             ggforce_0.5.0              
     [99] cli_3.6.5                   rappdirs_0.3.3             
    [101] fontBitstreamVera_0.1.1     S4Arrays_1.10.1            
    [103] dplyr_1.2.1                 gtable_0.3.6               
    [105] R.methodsS3_1.8.2           yulab.utils_0.2.6          
    [107] DESeq2_1.50.2               digest_0.6.37              
    [109] fontquiver_0.2.1            BiocGenerics_0.56.0        
    [111] SparseArray_1.10.10         ggrepel_0.9.8              
    [113] ggplotify_0.1.4             org.Hs.eg.db_3.22.0        
    [115] htmlwidgets_1.6.4           farver_2.1.2               
    [117] memoise_2.0.1               htmltools_0.5.8.1          
    [119] R.oo_1.27.1                 lifecycle_1.0.5            
    [121] httr_1.4.7                  GO.db_3.22.0               
    [123] fontLiberation_0.1.0        bit64_4.8.6                
    [125] MASS_7.3-66                
