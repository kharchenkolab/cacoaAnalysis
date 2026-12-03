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

Habermann et al. (2020, Science Advances) profiled lungs of pulmonary
fibrosis patients and of organ donors by scRNA-seq. As in the Cacoa
preprint, we keep the idiopathic pulmonary fibrosis (IPF) lungs and the
controls: 22 samples (12 IPF, 10 control) and about 89,000 cells in 31
populations of the paper’s annotation. The lungs were processed at two
sites.

What this notebook shows beyond the quick start:

- a covariate that **cannot** be adjusted for: age is almost aliased
  with the diagnosis (the controls are young donors, the IPF lungs come
  from transplant patients);
- a covariate that is strong in the data but balanced between the arms:
  the processing site, with the results without and with adjustment for
  it side by side;
- the dependence of the **cluster-free maps on the cell graph**: the
  density map on the alignment graph of the preprint and on a Harmony
  graph of the same cells;
- differential expression and its functional interpretation, next to the
  expression shifts.

``` r
library(cacoa)
```

## Initialization

`prepare_pf_inputs.R` (next to this notebook) builds the input from the
preprint’s Conos object: the raw counts, the cell annotation, the Conos
graph and UMAP, a Harmony graph and UMAP of the same cells, and the
sample table (the study’s metadata per lung, with the number of cells,
median UMI count and median mitochondrial fraction).

``` r
d <- readRDS(params$inputs)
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
transplant institute).

``` r
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = d$embedding, graph = d$graph, n.cores = params$n.cores, verbose = FALSE)
cao$setOptions(n.permutations = params$n.permutations, seed = 1)
```

``` r
cao$plotEmbedding(color.by = c("cell.groups", "Diagnosis"), size = 0.1, alpha = 0.1)
```

<img src="pf_cacoa_files/figure-gfm/embedding-1.png" width="990" />

IPF cells dominate the ciliated and secretory epithelium (`SCGB3A2+`,
`MUC5B+`, `Basal`, `KRT5-/KRT17+`), control cells the AT2 cells and part
of the macrophages.

## The model

### The design

The design check uses the sample table alone: the associations between
the covariates and their balance between the arms.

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

<img src="pf_cacoa_files/figure-gfm/plot-design-assoc-1.png" width="770" />

``` r
cao$plotDesign("balance")
```

<img src="pf_cacoa_files/figure-gfm/plot-design-balance-1.png" width="990" />

Age is the problem: the controls are 17-54 years old, the IPF patients
54-74 (association 0.89). `Sample_Source` is flagged for the same
reason. The processing site, the chemistry and the sex are balanced
between the arms.

### What the covariates explain

Here we test each covariate against the sample-to-sample expression
distances of every cell type, alone (marginal) and adjusted for the
others (partial):

``` r
cao$screenCovariates(covariates = c("Diagnosis", "Processing_site", "Age", "Gender", "Tobacco", "seq.saturation", "n.cells",
                                    "median.umi", "percent.mt"))
```

``` r
cao$plotCovariateScreen()
```

<img src="pf_cacoa_files/figure-gfm/plot-screen-1.png" width="990" />

``` r
cao$plotCovariateSummary(mode = "marginal")
```

<img src="pf_cacoa_files/figure-gfm/plot-screen-summary-1.png" width="880" />

The processing site is the strongest covariate, followed by the
mitochondrial fraction (tied to the site), the diagnosis and age.
Diagnosis and age have the same profile across cell types: adjusted for
each other, both shrink.

The variance partition splits the between-sample variation of each cell
type into the parts only the diagnosis, the site or age explain, and the
shared part:

``` r
cao$plotVariancePartition(c("Diagnosis", "Processing_site", "Age"))
```

<img src="pf_cacoa_files/figure-gfm/plot-varpart-1.png" width="990" />

The sample maps (MDS of the sample distances) for one cell type, all
cell types together, and the composition:

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(cell.type = "Transitional AT2", color.by = "Processing_site", shape.by = "Diagnosis"),
  cao$plotSampleDistances(color.by = "Diagnosis", shape.by = "Processing_site"),
  cao$plotSampleDistances(space = "composition", color.by = "Diagnosis", shape.by = "Processing_site"),
  ncol = 3)
```

<img src="pf_cacoa_files/figure-gfm/plot-sample-maps-1.png" width="990" />

Colored by age, the samples order along the same axis as the diagnosis:

``` r
cao$plotSampleDistances(color.by = "Age", shape.by = "Diagnosis")
```

<img src="pf_cacoa_files/figure-gfm/plot-sample-map-age-1.png" width="605" />

Metadata separation tests every column of the sample table at once, on
the distances combined over all cell types:

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

<img src="pf_cacoa_files/figure-gfm/metadata-separation-1.png" width="770" />

### Setting the model

The model tests the diagnosis (reference `Control`). Below, each main
result is shown next to the same analysis adjusted for the processing
site, the strongest covariate in the data.

``` r
cao$setModel(~ Diagnosis, test = "Diagnosis")
cao$model
```

    Model: ~Diagnosis      dispersion: ~Diagnosis
    Test: Diagnosis: IPF vs Control  (reference 'Control': matched a control-like name; to change: test = "Diagnosis: Control vs IPF")
           unadjusted; permutations: block (646,646 distinct); 22 of 22 samples can change their value; smallest p-value 0.001
           shift > 0: IPF samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 22 used.   Issues: none

Age cannot be added. The report of the age-adjusted model:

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

Only a fifth of the variance of the diagnosis is independent of age, and
11 of the 12 IPF lungs are older than every control: adjusted for age,
the IPF effect would rest on a straight-line age trend extrapolated
beyond the controls’ ages.

## Composition

### Cluster-based

Here we estimate the change of each cell type’s proportion, relative to
a reference set of cell types that do not change among themselves,
without and with adjustment for the processing site:

``` r
cao$estimateComposition()
cao$estimateComposition(formula = ~ Diagnosis + Processing_site, name = "coda.site")
```

``` r
cao$plotComposition(name = c("coda", "coda.site"), title = c("~ Diagnosis", "~ Diagnosis + Processing_site"))
```

<img src="pf_cacoa_files/figure-gfm/plot-composition-1.png" width="990" />

Five epithelial populations change (filled points): the basal,
`SCGB3A2+` and aberrant basaloid `KRT5-/KRT17+` cells expand in IPF, the
AT1 and transitional AT2 cells contract. The alveolar epithelium is lost
and airway-type epithelium takes its place, as in the paper. Adjusting
for the site changes neither the loadings nor which cell types are
significant.

The samples behind the loadings (open symbols: samples without cells of
the type):

``` r
cao$plotCompositionSamples(n.top = 8, shape.by = "Gender")
```

<img src="pf_cacoa_files/figure-gfm/composition-samples-1.png" width="990" />

AT1 cells are rare in every IPF lung; the basal and `KRT5-/KRT17+` cells
are absent from most controls.

The contrast tree explains the change with a few balances (each node
compares the geometric-mean proportions of its two sides), and the
predicted proportions do not depend on a reference:

``` r
cao$plotContrastTree()
```

<img src="pf_cacoa_files/figure-gfm/contrast-tree-1.png" width="990" />

``` r
cao$plotCodaCellTypes(value = "predicted")
```

<img src="pf_cacoa_files/figure-gfm/predicted-proportions-1.png" width="990" />

### Cluster-free

The density map asks the same question without the annotation: in
diffusion neighborhoods of the cell graph, whether cells of one
condition are denser. Panels: the log2 fold change of the density, its
z-score against the pooled null, and the adjusted z-score (outlined:
regions where most cells are significant).

``` r
cao$estimateDensityMap()
cao$plotDensityMap()
```

<img src="pf_cacoa_files/figure-gfm/density-1.png" width="990" />

On the preprint’s alignment graph no region passes, although the
composition test detects the basal, `SCGB3A2+`, `KRT5-/KRT17+` and AT1
changes clearly.

#### The map depends on the graph

The Conos alignment links the cells of every lung to the cells of the
other lungs, and a population that a lung lacks is linked to that lung
through other cell types: the diffusion neighborhood of a basal cell
keeps only two thirds of its weight on basal cells, that of an AT1 cell
a fifth. A Harmony graph of the same cells has no such links. Here we
run the density map on it, without and with adjustment for the
processing site:

``` r
cao.h <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                   embedding = d$alternatives$harmony$embedding, graph = d$alternatives$harmony$graph, n.cores = params$n.cores, verbose = FALSE)
cao.h$setOptions(n.permutations = params$n.permutations, seed = 1)
cao.h$setModel(~ Diagnosis, test = "Diagnosis", verbose = FALSE)
cao.h$estimateDensityMap()
cao.h$estimateDensityMap(formula = ~ Diagnosis + Processing_site, name = "density.site")
```

``` r
cowplot::plot_grid(cao$plotDensityMap(panels = "z.adj", titles = c(z.adj = "Conos graph, ~ Diagnosis")),
                   cao.h$plotDensityMap(panels = "z.adj", titles = c(z.adj = "Harmony graph, ~ Diagnosis")),
                   cao.h$plotDensityMap(name = "density.site", panels = "z.adj", cell.groups = NULL,
                                        titles = c(z.adj = "Harmony graph, ~ Diagnosis + Processing_site")), ncol = 3)
```

<img src="pf_cacoa_files/figure-gfm/plot-density-harmony-1.png" width="990" />

On the Harmony graph the map detects a significant region of the basal,
`KRT5-/KRT17+` and `SCGB3A2+` cells, in agreement with the composition,
and two small myeloid regions that the per-cell-type test does not
resolve. The site adjustment leaves these regions significant. A
cluster-free map is only as good as the graph: a graph that integrates
samples aggressively can hide a population that only some samples have.

## Expression shifts

### Cluster-based

For each cell type, the size of the shift comes from the distances
between the samples’ pseudobulk profiles (normalized by the within-group
spread, with the range expected under permutation of the diagnosis and a
jackknife interval); its significance comes from gsd, which sums the
per-gene changes against a sampling-noise model. Here we fit the model
without and with adjustment for the processing site:

``` r
cao$estimateExpressionShifts()
cao$estimateExpressionShifts(formula = ~ Diagnosis + Processing_site, name = "shifts.site")
```

``` r
cao$plotExpressionShifts(name = c("expression.shifts", "shifts.site"),
                         title = c("~ Diagnosis", "~ Diagnosis + Processing_site"))
```

<img src="pf_cacoa_files/figure-gfm/plot-shifts-1.png" width="990" />

19 of the 30 tested cell types shift. The largest shifts are in the
epithelium (proliferating epithelial cells, transitional AT2,
differentiating ciliated and `MUC5B+` cells, AT2) and the endothelium;
the lymphocytes do not shift. Three disease-associated populations
(`KRT5-/KRT17+`, `PLIN2+` and `HAS1 High` fibroblasts) have at most one
control sample and cannot be tested. The site-adjusted fit gives the
same order and almost the same significant cell types.

The genes behind the largest shifts (dots: changed at a gene-level FDR
of 10 %; size \|z\|, color log2 fold change):

``` r
cao$plotExpressionShiftGenes()
```

<img src="pf_cacoa_files/figure-gfm/shift-genes-1.png" width="605" />

The dispersion change (`effect = "var"`) asks whether one condition is
more heterogeneous:

``` r
cao$plotExpressionShifts(effect = "var")
```

<img src="pf_cacoa_files/figure-gfm/plot-var-1.png" width="825" />

One cell type in detail: the samples on the first two MDS axes of its
distances, and each sample’s distance to its group’s center.

``` r
cao$plotShiftDetail("Transitional AT2")
```

<img src="pf_cacoa_files/figure-gfm/plot-shift-detail-1.png" width="990" />

### Cluster-free

The expression-shift map tests every neighborhood with the same per-gene
statistic. `keep.genes = TRUE` keeps the per-gene evidence for the gene
programs below. Here we compute it without and with adjustment for the
processing site:

``` r
cao$estimateShiftMap(keep.genes = TRUE)
cao$estimateShiftMap(formula = ~ Diagnosis + Processing_site, name = "shift.map.site")
```

``` r
cao$plotShiftMap()
```

<img src="pf_cacoa_files/figure-gfm/plot-shift-map-1.png" width="990" />

``` r
cowplot::plot_grid(cao$plotShiftMap(panels = "z.adj", titles = c(z.adj = "~ Diagnosis")),
                   cao$plotShiftMap(name = "shift.map.site", panels = "z.adj", cell.groups = NULL, titles = c(z.adj = "~ Diagnosis + Processing_site")),
                   ncol = 2)
```

<img src="pf_cacoa_files/figure-gfm/plot-shift-map-site-1.png" width="990" />

The map agrees with the cluster-based result and extends it: the
strongest regions are AT1, the `KRT5-/KRT17+` cells (untestable per cell
type), the basal, transitional AT2 and secretory cells, and the
disease-associated fibroblast states. The site adjustment does not
change the map.

Per cell type, an exact group-level test of each map (the label gives
the share of the type’s cells that are significant):

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

<img src="pf_cacoa_files/figure-gfm/map-summary-1.png" width="990" />

On the Conos graph the density map finds no significant cell type; the
shift map finds 26 of the 31.

#### Gene programs

Gene programs group the genes whose changes follow the same pattern over
the map. We take the 1,000 genes changed in the most cells and cluster
their effects (log fold changes) by their correlation over the cells,
each cell weighted by the precision of its estimate, into 10 programs.
Clustering the effects rather than the z-scores keeps the statistical
power, which is high for every gene in well-sampled regions, out of the
similarity. The programs are numbered from the most localized
(program 1) to the broadest; they are found and described on the same
data, so they are descriptive.

``` r
cao$estimateGenePrograms(source = "shift.map", n.top.genes = 1000)
```

``` r
cao$plotGeneProgramScores()
```

<img src="pf_cacoa_files/figure-gfm/gene-program-scores-1.png" width="990" />

Per program, its genes most correlated with the program’s score:

``` r
cao$getGenePrograms()
```

               n.genes localization                                       top.genes
    Program 1      123        0.945  FAM173A, ZDHHC12, DCTN2, TLN1, CCDC124, SPPL2A
    Program 2       55        0.941     CDS2, MATR3.1, ZCCHC7, RNF13, RARRES1, RIN2
    Program 3       98        0.708        IRS2, MAP3K5, TMEM63A, STOM, DPYD, RAB8A
    Program 4      108        0.691 FCGR2A, TRIM22, CTNNB1, PHLDA3, AKR1B1, B4GALT1
    Program 5       85        0.584        ZMAT3, RRBP1, ABCC3, PDLIM4, MPZL2, RRS1
    Program 6       78        0.364         TAZ, ARRB1, FLI1, CDKN1B, RNPC3, FAM63B
    Program 7      190        0.350        SLC7A7, SARAF, UBXN1, EIF1, DBNDD2, PHF3
    Program 8      127        0.345             MMP7, SAA1, GCLC, MT1X, PLPP5, CYBA
    Program 9       67        0.340      C15orf48, PRDX1, G0S2, METTL1, IFI6, LIMS1
    Program 10      69        0.188            LDHA, ANKH, MANF, PFN1, CDC42, CALM1

Most programs span several cell types and split along the compartments
of the lung. Program 1 is higher in the IPF macrophages, ciliated and
secretory cells and lower in the monocytes, the T cells and the AT2
cells; its genes include `FN1` and `S100A8`, raised in the macrophages
(below). Programs 3 and 4 are higher in the IPF epithelium, program 3
lower in the immune and endothelial cells, program 4 lower in the
macrophages. Program 8 rises in the epithelium and the macrophages and
holds `MMP7`, a marker of IPF, with `SAA1` and the metallothionein
`MT1X`. Programs 6 and 7 are lower in IPF, the first most in the T
cells, the second in the monocytes and macrophages; program 9 is higher
there (`C15orf48`, `G0S2`, `IFI6`). A change that spans all cell types
can be biology of the diseased lung or a difference in how explanted and
donor lungs were handled; the map alone cannot tell.

The genes of program 1:

``` r
cao$plotGeneProgramGenes(program.id = 1)
```

<img src="pf_cacoa_files/figure-gfm/gene-program-genes-1.png" width="990" />

To test the programs, the split-sample test finds them on a random half
of the samples and tests each on the other half:

``` r
split <- cao$testGeneProgramsSplit(n.programs = 8)
split$summary
```

      program n.genes n.cells.tested    called median.z group.p.min
    1       1     126          29060 0.6370613 1.856713       0.003
    2       2     105          29060 0.7425671 2.445533       0.003
    3       3     127          29060 0.9097385 2.856034       0.003
    4       4     111          29060 0.8190640 2.090875       0.003
    5       5     208          29060 0.4822436 1.772027       0.003
    6       6     133          29060 0.7739504 2.260417       0.003
    7       7     109          29060 0.2831383 1.085018       0.003
    8       8      81          29060 0.2746043 1.245197       0.005

All eight programs found on the discovery half have a group-level
p-value of 0.005 or less on the test half (`group.p.min`); most are also
called cell by cell in a large part of the map (`called`, 27-91 % of the
tested cells).

## Differential expression and its function

Differential expression asks which genes change, so that the change can
be interpreted; its counts follow the statistical power, so they do not
measure how much a cell type changed. Here we run pseudobulk limma-voom
on the same model (positive fold changes: higher in IPF):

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

<img src="pf_cacoa_files/figure-gfm/plot-de-counts-1.png" width="990" />

``` r
cao$plotVolcano(cell.types = "Transitional AT2")
```

<img src="pf_cacoa_files/figure-gfm/plot-volcano-1.png" width="660" />

Gene-set enrichment: GSEA over the GO biological processes on the genes
ranked by their signed DE z-score. The collapsed plots group the terms
into clusters named by their most frequent words, one column per cell
type, for the terms up and down in IPF:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="pf_cacoa_files/figure-gfm/plot-gsea-up-1.png" width="990" />

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="pf_cacoa_files/figure-gfm/plot-gsea-down-1.png" width="990" />

Up in IPF: adhesion, junction, actin and migration terms in the
transitional AT2, AT2 and ciliated cells, and leukocyte activation in
the lymphocytes and myeloid cells. Down: translation, ribosome and
respiration terms across the epithelium and the fibroblasts. The top
terms of the transitional AT2 cells are the extracellular-matrix,
adhesion and migration program of the aberrant alveolar repair described
in the paper:

``` r
cao$plotEnrichment(cell.type = "Transitional AT2", name = "GSEA", genes = "up", n = 15)
```

<img src="pf_cacoa_files/figure-gfm/plot-gsea-tat2-1.png" width="990" />

## Robustness

### Single samples

The fit diagnostics show, for each sample and cell type, how far the
sample lies from the model’s fit (left) and how much leaving it out
moves the estimate (right). Patterns to look for: a row with many dark
tiles (one sample driving several results), a column (a cell type the
model fits poorly), or rows of one color that lean the same way (a
covariate missing from the model).

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "Processing_site")
```

<img src="pf_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png" width="990" />

For the shifts, the TGen samples lie somewhat further from the fit than
the Vanderbilt samples (warmer left rows): the site adds spread within
the arms, which the balanced design absorbs. One TGen lung, THD0005,
moves several shifts at once (mast, plasma and proliferating T cells) by
about one standard error; none of the significant results rests on it
alone.

``` r
cao$plotFitDiagnostics("composition", color.by = "Processing_site")
```

<img src="pf_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png" width="990" />

For the composition, the residuals are scattered without a site pattern;
two single tiles (the `KRT5-/KRT17+` and `PLIN2+` fibroblast counts of
TILD001) are large, but no sample moves a loading by more than a
standard error.

The sample distances left after the diagnosis is removed, colored by
covariates not included in the model:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "Processing_site", shape.by = "Diagnosis"),
                   cao$plotSampleDistances(values = "residual", color.by = "Tobacco", shape.by = "Diagnosis"),
                   cao$plotSampleDistances(values = "residual", color.by = "Age", shape.by = "Diagnosis"), ncol = 3)
```

<img src="pf_cacoa_files/figure-gfm/residual-maps-1.png" width="990" />

The site still structures the residual distances (adjusted R² 0.10):
balanced between the arms, it widens the spread without biasing the
comparison. Smoking and age do not.

### Other models

Here we refit the shifts under alternative adjustment sets (site, age,
mitochondrial fraction, site and age):

``` r
cao$checkSensitivity(covariate.sets = list(current = ~ Diagnosis, "plus Processing_site" = ~ Diagnosis + Processing_site,
                                           "plus Age" = ~ Diagnosis + Age, "plus percent.mt" = ~ Diagnosis + percent.mt,
                                           "plus site and Age" = ~ Diagnosis + Processing_site + Age))
```

``` r
cao$plotSensitivity()
```

<img src="pf_cacoa_files/figure-gfm/plot-sensitivity-1.png" width="990" />

Adjusting for the site keeps the picture; adjusting for age leaves
almost nothing significant and makes the estimates erratic. This is not
evidence that the IPF effect is an age effect: with an association of
0.89, “IPF at equal age” is estimated from almost no information.

The same check for the composition:

``` r
cao$checkSensitivity(analysis = "composition", covariate.sets = list(current = ~ Diagnosis, "plus Processing_site" = ~ Diagnosis + Processing_site,
                                                                     "plus Age" = ~ Diagnosis + Age, "plus percent.mt" = ~ Diagnosis + percent.mt))
```

``` r
cao$plotSensitivity(analysis = "composition")
```

<img src="pf_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png" width="990" />

The AT1, basal and `SCGB3A2+` loadings stay significant with the site
and the mitochondrial fraction in the model, and not with age, for the
same reason.

## Summary

- IPF lung differs from control lung in expression in most epithelial
  populations and the endothelium, not in the lymphocytes (19 of 30 cell
  types shift).
- The composition shows the expansion of basal, secretory and aberrant
  basaloid epithelium and the loss of AT1 and transitional AT2 cells;
  the cluster-free expression map adds the aberrant basaloid cells,
  untestable per cell type.
- The processing site is the strongest covariate but balanced between
  the arms: the results with and without adjustment for it agree.
- The density map depends on the graph: on the preprint’s alignment it
  detects nothing, on a Harmony graph it finds the populations detected
  by the composition test.
- Age is aliased with the diagnosis and cannot be adjusted for.
