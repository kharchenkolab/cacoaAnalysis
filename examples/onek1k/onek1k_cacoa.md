Aging of the blood immune system: age as a continuous variable (OneK1K,
Yazar et al. 2022)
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
- [Alternative models](#alternative-models)
  - [Age as a continuous variable or as a median
    split](#age-as-a-continuous-variable-or-as-a-median-split)
  - [The pool as a random or as a fixed
    effect](#the-pool-as-a-random-or-as-a-fixed-effect)
- [Robustness](#robustness)
  - [Single donors](#single-donors)
  - [Other models](#other-models)
- [Summary](#summary)

Yazar et al. (2022, Science) profiled the peripheral blood mononuclear
cells (PBMCs) of about 1,000 healthy donors aged 19-97 by scRNA-seq
(OneK1K). The donors were processed in pools of several donors per
library and assigned back to their cells by genotype. This notebook uses
200 of the donors, drawn evenly over age (20 from each of ten age bins
of equal donor count) and sex (100 women, 100 men), with at most 800
cells per donor: about 159,000 cells in 22 populations of the authors’
annotation. The 200 donors come from 70 pools of one to seven donors.

What this notebook shows beyond the quick start:

- a **continuous tested variable**: age, tested as a slope and reported
  per decade (`numeric.step = 10`);
- a **grouping term** for the processing pool, `(1 | pool)`: age is
  compared only among donors processed together;
- how to find what structures the samples when the sample map shows
  groups that the tested variable does not explain (here: the processing
  pools, through sequencing depth);
- what is lost when age is cut into two groups, and what a pool costs
  when it is fitted as a factor.

``` r
library(cacoa)
```

## Initialization

`prepare_onek1k_inputs.R` (next to this notebook) builds the input from
a Harmony-aligned Seurat object of the 200 donors
(`prepare_onek1k_harmony.R`): the raw counts, the cell annotation, the
kNN graph and UMAP, and the donor table (age, sex, pool and its number,
the number of cells per donor, and the median UMI and gene counts per
cell of each donor).

``` r
d <- readRDS(params$inputs)
str(d[c("counts", "sample.per.cell", "cell.groups", "embedding", "graph")], max.level = 1)
```

    List of 5
     $ counts         :Formal class 'dgCMatrix' [package "Matrix"] with 6 slots
     $ sample.per.cell: Factor w/ 200 levels "1003_1004","101_101",..: 148 149 149 148 149 147 147 149 148 147 ...
      ..- attr(*, "names")= chr [1:158866] "AAACCTGAGAATGTTG-1" "AAACCTGAGAGAACAG-1" "AAACCTGCACTGTTAG-1" "AAACCTGGTCGATTGT-1" ...
     $ cell.groups    : Factor w/ 22 levels "B intermediate",..: 8 17 17 7 17 7 7 10 12 8 ...
      ..- attr(*, "names")= chr [1:158866] "AAACCTGAGAATGTTG-1" "AAACCTGAGAGAACAG-1" "AAACCTGCACTGTTAG-1" "AAACCTGGTCGATTGT-1" ...
     $ embedding      : num [1:158866, 1:2] 2.46 6.33 5.9 -4.06 4.82 ...
      ..- attr(*, "dimnames")=List of 2
     $ graph          :Formal class 'dgCMatrix' [package "Matrix"] with 6 slots

``` r
summary(d$sample.meta)
```

          age            sex           pool        n.cells       n.cells.all  
     Min.   :19.00   female:100   P65    :  7   Min.   :524.0   Min.   : 524  
     1st Qu.:57.00   male  :100   P29    :  6   1st Qu.:799.0   1st Qu.:1045  
     Median :67.00                P44    :  6   Median :800.0   Median :1240  
     Mean   :64.13                P55    :  6   Mean   :794.3   Mean   :1277  
     3rd Qu.:75.25                P3     :  5   3rd Qu.:800.0   3rd Qu.:1471  
     Max.   :97.00                P36    :  5   Max.   :800.0   Max.   :3511  
                                  (Other):165                                 
      pool.number      median.umi    median.genes   
     Min.   : 1.00   Min.   :1714   Min.   : 536.0  
     1st Qu.:23.00   1st Qu.:2413   1st Qu.: 755.2  
     Median :41.50   Median :2807   Median : 881.5  
     Mean   :40.08   Mean   :3031   Mean   : 900.3  
     3rd Qu.:58.00   3rd Qu.:3716   3rd Qu.:1037.6  
     Max.   :77.00   Max.   :5020   Max.   :1363.5  
                                                    

``` r
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = d$embedding, graph = d$graph, n.cores = params$n.cores, verbose = FALSE)
cao$setOptions(n.permutations = params$n.permutations, seed = 1)
```

``` r
cowplot::plot_grid(cao$plotEmbedding(color.by = "cell.groups", title = "cell type", size = 0.1, alpha = 0.1),
                   cao$plotEmbedding(color.by = "age", title = "donor age", size = 0.1, alpha = 0.3), ncol = 2)
```

<img src="onek1k_cacoa_files/figure-gfm/embedding-1.png" width="990" />

T and NK cells make up most of the cells. Cells of young and old donors
overlap in most populations; the naive CD8 T cells come mostly from
younger donors.

## The model

### The design

Here we test the dependency on *age*, a continuous variable. The design
check relates every column of the donor table to it:

``` r
print(cao$checkDesign(test = "age"))
```

    Design check: 200 samples, 7 covariates, test variable 'age'
      association with 'age': pool.number 0.30, median.genes 0.20, median.umi 0.08, n.cells.all 0.03, n.cells 0.02, sex 0.00
      Note (3):
        - 'pool.number' and 'median.umi' are associated (0.64) -> adjusting for both estimates each one's unique contribution only
        - 'pool.number' and 'median.genes' are associated (0.65) -> adjusting for both estimates each one's unique contribution only
        - 'median.umi' and 'median.genes' are associated (0.92) -> adjusting for both estimates each one's unique contribution only

``` r
cao$plotDesign("associations")
```

<img src="onek1k_cacoa_files/figure-gfm/plot-design-assoc-1.png" width="660" />

``` r
cao$plotDesign("balance")
```

<img src="onek1k_cacoa_files/figure-gfm/plot-design-balance-1.png" width="990" />

Age is balanced against sex and the cell numbers by the sampling of the
donors. It is associated with the pool number (0.30): older donors were
processed in earlier pools. The pool number is in turn associated with
the sequencing depth (0.64). The pool itself (70 levels for 200 donors)
cannot be a covariate; it enters the model as a grouping term.

### What the covariates explain

The covariate screen tests each column against the between-donor
distances of each cell type, alone and next to the others:

``` r
cao$screenCovariates(covariates = c("age", "sex", "median.umi", "pool.number", "n.cells.all"))
```

``` r
cao$plotCovariateScreen()
```

<img src="onek1k_cacoa_files/figure-gfm/plot-screen-1.png" width="990" />

``` r
cao$plotCovariateSummary(mode = "marginal")
```

<img src="onek1k_cacoa_files/figure-gfm/plot-screen-summary-1.png" width="880" />

The variance partition splits each cell type’s between-donor variation
into the parts only age, only sex or only the sequencing depth explains:

``` r
cao$plotVariancePartition(c("age", "sex", "median.umi"))
```

<img src="onek1k_cacoa_files/figure-gfm/plot-varpart-1.png" width="990" />

The sample maps place the donors by the distances between their
profiles: of the naive CD8 T cells, of all cell types together, and of
the composition.

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(cell.type = "CD8 Naive", color.by = "age", shape.by = "sex"),
  cao$plotSampleDistances(color.by = "age", shape.by = "sex"),
  cao$plotSampleDistances(space = "composition", color.by = "age", shape.by = "sex"), ncol = 3)
```

<img src="onek1k_cacoa_files/figure-gfm/plot-sample-maps-1.png" width="990" />

On the expression map (middle) the donors fall into two groups, which
neither age nor sex explains. Colored by the sequencing depth and by the
pool:

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(color.by = "median.umi", shape.by = "sex"),
  cao$plotSampleDistances(color.by = "pool.number", shape.by = "sex"),
  cao$plotSampleDistances(space = "composition", color.by = "median.umi", shape.by = "sex"), ncol = 3)
```

<img src="onek1k_cacoa_files/figure-gfm/plot-sample-maps-depth-1.png" width="990" />

The two groups are the processing pools. Donors of the earlier pools
(median pool 18) were sequenced deeper, about 3,900 UMIs per cell, than
those of the later pools (median pool 55, about 2,500); the first axis
of the expression map follows the depth (r = -0.76) and the pool number
(0.69), not age (-0.11), and only 2 of the 70 pools have donors on both
sides. The composition is not affected. The same structure in one view,
every column of the donor table against the distances combined over all
cell types:

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

<img src="onek1k_cacoa_files/figure-gfm/metadata-separation-1.png" width="770" />

The pool and the depth separate the donors most. Because the earlier
pools also hold older donors, a difference between pools could be taken
for an age effect; the grouping term `(1 | pool)` prevents this, because
the permutation test then exchanges ages only among donors of the same
pool.

### Setting the model

Age is tested per decade (`numeric.step = 10`), adjusted for sex, with
the pool as a grouping term:

``` r
cao$setModel(~ age + sex + (1 | pool), test = "age", numeric.step = 10)
cao$model
```

    Model: ~age + sex + (1 | pool)      dispersion: ~age
           grouping term (1 | pool): not fitted; the tested variable is exchanged within its levels; levels that hold one value of it are exchanged as wholes
    Test: age: per 10 units
           adjusted for sex; permutations: block within 95 strata (> 10 million distinct); 173 of 200 samples can change their value; smallest p-value 0.001
           shift > 0: samples move in a common direction as age increases (per 10 units)
    Samples: 200 used.   Issues: 2 notes
      note: test 'age: per 10 units': 11 of the 13 levels of 'pool' that hold one value of the tested variable are exchanged as wholes, among levels with the same make-up; the others keep their value
      note: 'pool': 13 of 70 levels hold one value of 'age'; 11 of them are exchanged as wholes among levels with the same make-up, the others keep their value (173 of 200 samples can change their value)

## Composition

### Cluster-based

Here we estimate the change of each population’s log proportion per
decade, relative to the populations that do not change:

``` r
cao$estimateComposition()
cao$plotComposition()
```

<img src="onek1k_cacoa_files/figure-gfm/composition-1.png" width="825" />

Six populations change with age: naive CD8 T cells decline most
(1.5-fold per decade), naive CD4 T cells decline, and CD16 monocytes,
cytotoxic CD4 T cells, NK cells and effector-memory CD8 T cells expand.

``` r
cao$plotContrastTree()
```

<img src="onek1k_cacoa_files/figure-gfm/contrast-tree-1.png" width="990" />

The first split of the contrast tree separates the declining from the
expanding populations; the naive CD8 T cells are the largest single
component.

The donors’ own proportions against their age:

``` r
cao$plotCompositionSamples(n.top = 8, shape.by = "sex")
```

<img src="onek1k_cacoa_files/figure-gfm/composition-samples-1.png" width="990" />

The naive CD8 fraction falls from about 10 % of the cells in the
twenties to 1-2 % above 70, with a wide spread at every age.

### Cluster-free

The density map asks the same question without the annotation, in
diffusion neighborhoods of the cell graph:

``` r
cao$estimateDensityMap()
cao$plotDensityMap()
```

<img src="onek1k_cacoa_files/figure-gfm/density-1.png" width="990" />

The map finds a significant loss of density with age in most of the
naive CD8 T cells. The other changes are spread over whole populations
and are small per cell; the per-type summary below picks them up.

## Expression shifts

### Cluster-based

Here we estimate, for each cell type, the expression shift per decade
(relative to the spread between donors of the same age) and test it with
gsd:

``` r
cao$estimateExpressionShifts()
```

``` r
cao$plotExpressionShifts()
```

<img src="onek1k_cacoa_files/figure-gfm/plot-shifts-1.png" width="825" />

12 of the 22 populations shift with age, the T and NK populations most.
The shifts per decade are small but consistent over many genes; the
naive CD4 T cells have the largest significant shift and the most
changed genes.

The genes with the strongest age dependence in the most shifted cell
types:

``` r
cao$plotExpressionShiftGenes()
```

<img src="onek1k_cacoa_files/figure-gfm/shift-genes-1.png" width="605" />

In the naive CD4 T cells LEF1-AS1, LRRN3 and NOG decrease with age and
TSHZ2 and TNFSF8 increase; LRRN3 is a known aging marker of whole-blood
expression. In the NK cells PTGDS increases and XCL2 decreases.

Do donors become more or less different from each other with age? The
dispersion effect:

``` r
cao$plotExpressionShifts(effect = "var")
```

<img src="onek1k_cacoa_files/figure-gfm/plot-var-1.png" width="825" />

Only the naive CD8 T cells become more dispersed with age. The dagger
marks that their cell numbers decline with age, which can make this test
anticonservative.

``` r
cao$plotShiftDetail("CD4 Naive")
```

<img src="onek1k_cacoa_files/figure-gfm/plot-shift-detail-1.png" width="990" />

For the naive CD4 T cells, the age effect does not separate the donors
on the map: it is a small shift shared by many genes.

### Cluster-free

The expression-shift map tests the age effect on the expression of each
cell’s neighborhood:

``` r
cao$estimateShiftMap()
cao$plotShiftMap()
```

<img src="onek1k_cacoa_files/figure-gfm/shift-map-1.png" width="990" />

The map finds significant expression changes in nearly all T and NK
cells and in parts of the B cells. Per cell type, both maps summarized
by a group-level permutation test:

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

<img src="onek1k_cacoa_files/figure-gfm/map-summary-1.png" width="990" />

Ten populations change in density as a whole (left): the naive and
central-memory T cells and the regulatory T cells lose density, the NK,
gamma-delta, effector-memory CD8 and cytotoxic CD4 T cells and the CD16
monocytes gain. The expression summary (right) is significant for 15
populations. With age shuffled among the donors (run outside this
notebook), the map found no significant cells in one permutation and a
fifth to a third of the cells in two others, so a shift map significant
over most cells should be interpreted together with the cell-type test.

## Differential expression and its function

Here we test each gene by pseudobulk limma-voom on the same model; the
pool enters as a random intercept (one within-pool correlation per cell
type). Fold changes are per decade.

``` r
cao$estimateDEPerCellType(test = "limma-voom")
head(cao$test.results$de[["CD4 Naive"]]$res[, c("Gene", "log2FoldChange", "pvalue", "padj", "CellFrac")], 10)
```

                 Gene log2FoldChange       pvalue         padj   CellFrac
    TSHZ2       TSHZ2     0.12861994 3.792172e-13 1.461124e-09 0.37398631
    LEF1-AS1 LEF1-AS1    -0.16572357 2.288135e-11 4.408092e-08 0.05569405
    SYNE2       SYNE2     0.13216896 2.748933e-10 3.530546e-07 0.13619009
    ANKRD12   ANKRD12     0.08083219 7.890117e-10 6.675607e-07 0.39986116
    AIF1         AIF1    -0.11817453 8.662870e-10 6.675607e-07 0.27348459
    TNFSF8     TNFSF8     0.15846116 1.212897e-09 7.788820e-07 0.11037834
    PYHIN1     PYHIN1     0.17571238 1.142509e-08 5.532171e-06 0.06225742
    LRRN3       LRRN3    -0.25677897 1.148647e-08 5.532171e-06 0.05916506
    USP10       USP10     0.16091684 1.450950e-08 6.211678e-06 0.12060206
    NOG           NOG    -0.15731948 1.686235e-07 5.935633e-05 0.05654602

``` r
cao$plotDECounts()
```

<img src="onek1k_cacoa_files/figure-gfm/plot-de-counts-1.png" width="880" />

The counts follow power: most genes in the naive CD4 (245) and NK cells
(103), none in four populations that shift significantly.

``` r
cao$plotVolcano(cell.types = "CD4 Naive")
```

<img src="onek1k_cacoa_files/figure-gfm/plot-volcano-1.png" width="660" />

Gene-set enrichment (GSEA over GO biological processes) of the genes
ranked by their signed DE z-score, grouped by the most frequent words of
the terms, up and down with age:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="onek1k_cacoa_files/figure-gfm/plot-gsea-up-1.png" width="990" />

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="onek1k_cacoa_files/figure-gfm/plot-gsea-down-1.png" width="990" />

``` r
cao$plotEnrichment(cell.type = "CD4 Naive", name = "GSEA", genes = "up", n = 15)
```

<img src="onek1k_cacoa_files/figure-gfm/plot-gsea-cd4n-1.png" width="990" />

Translation and ribosome biogenesis rise with age in the naive CD4 and
NK cells and fall in the regulatory, effector-memory CD4 and naive CD8 T
cells.

## Alternative models

### Age as a continuous variable or as a median split

A common alternative is to compare age groups. Here we refit the
composition and the expression shifts with age split at the median
(`old` against `young`), keeping sex and the grouping term:

``` r
meta <- cao$sample.meta
meta$age.group <- factor(ifelse(meta$age > median(meta$age), "old", "young"), levels = c("young", "old"))
cao$sample.meta <- meta
cao$setModel(~ age.group + sex + (1 | pool), test = "age.group", verbose = FALSE)
cao$estimateComposition(name = "composition.groups")
cao$estimateExpressionShifts(name = "expression.shifts.groups")
cao$setModel(~ age + sex + (1 | pool), test = "age", numeric.step = 10, verbose = FALSE)
```

``` r
cao$plotComposition(name = c("coda", "composition.groups"),
                    title = c("~ age + sex + (1 | pool), per decade", "~ age.group + sex + (1 | pool), median split"))
```

<img src="onek1k_cacoa_files/figure-gfm/age-groups-composition-1.png" width="990" />

``` r
cao$plotExpressionShifts(name = c("expression.shifts", "expression.shifts.groups"),
                         title = c("~ age + sex + (1 | pool), per decade", "~ age.group + sex + (1 | pool), median split"))
```

<img src="onek1k_cacoa_files/figure-gfm/age-groups-shifts-1.png" width="990" />

The split loses evidence: 6 against 3 populations in the composition, 12
against 9 in the expression shifts. It discards the order of the donors
within each half, so a donor of 30 and one of 65 count the same. The
naive CD8 T cells are the exception in the expression shifts
(significant only with the groups), perhaps because their change is not
linear in age.

### The pool as a random or as a fixed effect

For the DE, the pool can also be fitted as a fixed factor (69 parameters
for 200 donors) instead of a random intercept:

``` r
cao$setModel(~ age + sex + pool, test = "age", numeric.step = 10, verbose = FALSE)
cao$estimateDEPerCellType(test = "limma-voom", name = "de.pool.fixed")
cao$setModel(~ age + sex + (1 | pool), test = "age", numeric.step = 10, verbose = FALSE)
cowplot::plot_grid(cao$plotDECounts() + ggplot2::ggtitle("~ age + sex + (1 | pool): pool as a random effect"),
                   cao$plotDECounts(name = "de.pool.fixed") + ggplot2::ggtitle("~ age + sex + pool: pool as a fixed effect"), ncol = 2)
```

<img src="onek1k_cacoa_files/figure-gfm/de-pool-fixed-1.png" width="990" />

Note the different scales: the fixed factor finds 35 genes in all cell
types together against 503 with the random intercept. The within-pool
correlations are small, so a parameter per pool costs more degrees of
freedom than it removes variation.

## Robustness

### Single donors

How much each donor moves each shift when it is left out, in jackknife
standard errors (values beyond 1 would mean that a result rests on a
single donor):

``` r
cao$plotSampleInfluence()
```

<img src="onek1k_cacoa_files/figure-gfm/plot-influence-1.png" width="990" />

No donor moves a shift by more than one standard error, except two in
the plasmablasts, where few donors have enough cells.

The fit diagnostics show, per cell type, each donor’s residual (left)
and its influence on the estimate (right). What to look for: one group
of donors (here colored by sequencing depth) systematically above or
below zero points to a variable missing from the model; single donors
beyond the dotted lines are outliers that may drive the result.

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "median.umi")
```

<img src="onek1k_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png" width="990" />

``` r
cao$plotFitDiagnostics("composition", color.by = "median.umi")
```

<img src="onek1k_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png" width="990" />

The expression residuals of the naive and central-memory CD4 T cells are
the widest; deeply sequenced donors do not lie systematically on one
side. A few donors lie beyond three residual standard deviations of the
composition fit in single cell types (named), but none changes a loading
by a standard error.

The donor distances left once age and sex are removed, colored by
variables not included in the model:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "median.umi", shape.by = "sex"),
                   cao$plotSampleDistances(values = "residual", color.by = "pool.number", shape.by = "sex"),
                   cao$plotSampleDistances(space = "composition", values = "residual", color.by = "median.umi", shape.by = "sex"), ncol = 3)
```

<img src="onek1k_cacoa_files/figure-gfm/residual-maps-1.png" width="990" />

The pools, through sequencing depth, remain the main structure of the
expression residuals: the grouping term guards the test of age against
them, but does not remove them from the distances.

### Other models

Here we refit the shifts and the composition without sex, without the
grouping term, and with the sequencing depth as a covariate:

``` r
cao$checkSensitivity(covariate.sets = list(current = ~ age + sex + (1 | pool), "without sex" = ~ age + (1 | pool),
                                           "without the pool" = ~ age + sex, "plus median.umi" = ~ age + sex + median.umi + (1 | pool)))
```

``` r
cao$plotSensitivity()
```

<img src="onek1k_cacoa_files/figure-gfm/plot-sensitivity-1.png" width="990" />

``` r
cao$checkSensitivity(analysis = "composition", covariate.sets = list(current = ~ age + sex + (1 | pool), "without sex" = ~ age + (1 | pool),
                                                                     "without the pool" = ~ age + sex, "plus median.umi" = ~ age + sex + median.umi + (1 | pool)))
```

``` r
cao$plotSensitivity(analysis = "composition")
```

<img src="onek1k_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png" width="990" />

The composition result does not depend on the model: the six populations
stay significant in all four, with the same loadings. The T and NK
shifts hold as well. Adding the sequencing depth shrinks the shift of
the central-memory CD4 T cells and removes the significance of the two B
populations and of the naive CD8 T cells, whose shifts lie near the
threshold.

## Summary

- Age, tested per decade with permutations within the processing pools,
  changes the composition of the blood: fewer naive CD8 and CD4 T cells,
  more cytotoxic and effector-memory T cells, NK cells and CD16
  monocytes.
- 12 of 22 populations shift in expression with age, most T and NK
  populations among them; the shifts are small per decade but consistent
  over many genes.
- The donors’ expression profiles group by processing pool, through
  sequencing depth, not by age; the grouping term keeps this structure
  out of the test of age.
- Cutting age into two groups loses evidence; fitting the pool as a
  factor loses most of the DE genes.
