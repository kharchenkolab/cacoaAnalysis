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
  - [Age as a number or as two
    groups](#age-as-a-number-or-as-two-groups)
  - [The pool as a random intercept or as a fixed
    factor](#the-pool-as-a-random-intercept-or-as-a-fixed-factor)
- [Robustness](#robustness)
  - [Single donors](#single-donors)
  - [Other models](#other-models)
- [Summary](#summary)
- [Session info](#session-info)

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
  per decade (`numeric.step = 10`), instead of a comparison of two
  groups;
- a **grouping term** for the processing pool, `(1 | pool)`: age is
  compared only among donors processed together, because the pools are
  associated with age;
- what is lost when the age is cut into two groups, and what a pool
  costs when it is fitted as a factor;
- a large cohort with small effects: 200 donors give power to changes
  that no single donor shows.

``` r
library(cacoa)
```

## Initialization

`prepare_onek1k_inputs.R` (next to this notebook) builds the input from
a Harmony-aligned Seurat object of the 200 donors
(`prepare_onek1k_harmony.R`): the raw counts, the cell annotation, the
kNN graph and UMAP, and the donor table (age, sex, pool, the number of
cells per donor in this object, the number before the subsampling to
800, and the number in the pool’s name).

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
      pool.number   
     Min.   : 1.00  
     1st Qu.:23.00  
     Median :41.50  
     Mean   :40.08  
     3rd Qu.:58.00  
     Max.   :77.00  
                    

``` r
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = d$embedding, graph = d$graph, n.cores = params$n.cores, verbose = FALSE)
cao$setOptions(n.permutations = params$n.permutations, seed = 1)
```

``` r
age.per.cell <- setNames(d$sample.meta[as.character(d$sample.per.cell), "age"], names(d$sample.per.cell))   # a number: a color gradient
cowplot::plot_grid(cao$plotEmbedding(color.by = "cell.groups", title = "cell type", size = 0.1, alpha = 0.1, font.size = c(2, 3)),
                   cao$plotEmbedding(colors = age.per.cell, title = "age", legend.title = "age", size = 0.1, alpha = 0.1), ncol = 2)
```

![](onek1k_cacoa_files/figure-gfm/embedding-1.png)<!-- -->

The T and NK cells make up most of the cells, followed by the monocytes
and B cells. Age is not visible on the embedding: the populations of old
and young donors overlap.

## The model

### The design

``` r
print(cao$checkDesign(test = "age"))
```

    Design check: 200 samples, 5 covariates, test variable 'age'
      association with 'age': pool.number 0.30, n.cells.all 0.03, n.cells 0.02, sex 0.00
      no issues found

``` r
cao$plotDesign("associations")
```

![](onek1k_cacoa_files/figure-gfm/plot-design-assoc-1.png)<!-- -->

Age and sex are not associated (the donors were drawn evenly over both),
nor are the cell numbers. The pool has 70 levels for 200 donors, so the
design check sets it aside as a covariate; it enters the model below as
a grouping term. The number in the pool’s name is associated with age
(0.30): older donors were processed in lower-numbered pools, so the pool
is a candidate confounder.

### What the covariates explain

``` r
cao$screenCovariates(covariates = c("age", "sex", "n.cells", "n.cells.all"))
```

``` r
cao$plotCovariateScreen()
```

![](onek1k_cacoa_files/figure-gfm/plot-screen-1.png)<!-- -->

``` r
cao$plotCovariateSummary(mode = "marginal")
```

![](onek1k_cacoa_files/figure-gfm/plot-screen-summary-1.png)<!-- -->

The variance partition splits the between-donor variation of each cell
type’s expression into the parts that only age or only sex explains, the
shared part and the rest:

``` r
cao$plotVariancePartition(c("age", "sex"))
```

![](onek1k_cacoa_files/figure-gfm/plot-varpart-1.png)<!-- -->

Sex is associated with the expression of 16 of 19 cell types, age with
11, but both shares are small: sex explains up to about 5 % of the
between-donor variation (in the naive and central-memory CD4 T cells),
age up to about 2 %. Age explains more of the composition (adjusted R²
0.06) than of the expression. Most of the variation between donors is
explained by neither; an age effect can still be detected, because 200
donors give power to small, consistent changes.

The sample maps place the donors by the distances between their
profiles: of the naive CD8 T cells, of all cell types together, and of
the composition.

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(cell.type = "CD8 Naive", color.by = "age", shape.by = "sex"),
  cao$plotSampleDistances(color.by = "age", shape.by = "sex"),
  cao$plotSampleDistances(space = "composition", color.by = "age", shape.by = "sex"), ncol = 3)
```

![](onek1k_cacoa_files/figure-gfm/plot-sample-maps-1.png)<!-- -->

Metadata separation asks the same question of every column of the donor
table at once, on the distances combined over all cell types:

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

![](onek1k_cacoa_files/figure-gfm/metadata-separation-1.png)<!-- -->

The pool separates the donors most (adjusted R² 0.26, with 69
parameters), followed by the pool number, sex and age: the donors
processed together resemble each other.

### Setting the model

Age is the tested variable, adjusted for sex, with the pool as a
grouping term. With a numeric tested variable the contrast is a step of
`numeric.step` units: here 10 years, so the loadings and shifts below
are changes per decade.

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

Within the pools, the ages are exchanged among the donors; the pools of
a single donor are exchanged as wholes among themselves, so a few donors
keep their age in every relabeling.

## Composition

### Cluster-based

The loadings are the change of each population’s log proportion per
decade, relative to a reference set of populations that do not change
among themselves:

``` r
cao$estimateComposition()
cao$plotComposition()
```

![](onek1k_cacoa_files/figure-gfm/composition-1.png)<!-- -->

Six populations change: the naive CD8 T cells decline most (1.5-fold per
decade relative to the reference populations), the naive CD4 T cells
decline, and the CD16 monocytes, cytotoxic CD4 T cells, NK cells and
effector-memory CD8 T cells increase.

``` r
cao$plotContrastTree()
```

![](onek1k_cacoa_files/figure-gfm/contrast-tree-1.png)<!-- -->

The contrast tree explains the change with as few balances as possible.
The first split (+0.28 per decade, 54 % of the change) separates the
populations that decline with age from those that increase; within the
declining side, the naive CD8 T cells separate from the rest (+0.48, 27
%): their decline is the largest single component.

With a continuous variable, the donors’ own proportions are drawn
against the age:

``` r
cao$plotCompositionSamples(n.top = 8)
```

![](onek1k_cacoa_files/figure-gfm/composition-samples-1.png)<!-- -->

The naive CD8 fraction falls from about 10 % of the cells in donors in
their twenties to 1-2 % above 70, with a wide spread at every age; for
the populations that increase, the trend is shallower than the spread
between donors of the same age.

### Cluster-free

The density map asks the composition question without the annotation, in
diffusion neighborhoods of the cell graph: the change of the density per
decade (log2), its z-score and the adjusted z-score.

``` r
cao$estimateDensityMap()
cao$plotDensityMap()
```

![](onek1k_cacoa_files/figure-gfm/density-1.png)<!-- -->

The map calls one region: most of the naive CD8 T cells, which lose
density with age (outlined). The other changes of the composition are
spread over whole populations and are smaller per cell; the per-type
summary below picks them up.

## Expression shifts

### Cluster-based

For each cell type, the size of the shift comes from the distances
between the donors’ pseudobulk profiles (per decade, relative to the
spread between donors of the same age), its significance from gsd, which
sums the per-gene changes against a sampling-noise model. The margin
counts the genes changed at a gene-level FDR of 10 %.

``` r
cao$estimateExpressionShifts()
```

``` r
cao$plotExpressionShifts()
```

![](onek1k_cacoa_files/figure-gfm/plot-shifts-1.png)<!-- -->

12 of the 22 populations shift in expression with age (adjusted p \<
0.05): most CD4 and CD8 T populations, the NK, gamma-delta and
regulatory T cells, the CD16 monocytes and two B populations. The
normalized shifts per decade are small (at most 0.003: the distance
between the expected profiles of donors ten years apart, relative to the
spread between donors of the same age) but consistent over many genes;
the naive CD4 T cells have the largest significant shift and the most
genes changing (462 at a gene-level FDR of 10 %).

The genes behind the shifts of the cell types that change most:

``` r
cao$plotExpressionShiftGenes()
```

![](onek1k_cacoa_files/figure-gfm/shift-genes-1.png)<!-- -->

In the naive CD4 T cells LEF1-AS1, LRRN3 and NOG decrease with age and
TSHZ2 and TNFSF8 increase; LRRN3 is a known marker of aging in
whole-blood expression studies. In the NK cells PTGDS increases and XCL2
decreases.

The dispersion effect asks whether donors become more or less different
from each other with age:

``` r
cao$plotExpressionShifts(effect = "var")
```

![](onek1k_cacoa_files/figure-gfm/plot-var-1.png)<!-- -->

Only the naive CD8 T cells change significantly (more dispersed at older
ages, adjusted p 0.019); the dagger marks that their cell numbers per
donor depend on age (they decline), which can make this test
anticonservative.

One cell type in detail: the donors on the distances of their naive CD4
T cell profiles after sex is removed, and each donor’s dispersion
against age.

``` r
cao$plotShiftDetail("CD4 Naive")
```

![](onek1k_cacoa_files/figure-gfm/plot-shift-detail-1.png)<!-- -->

The age effect is not visible as a separation on the map: it is a small
shift shared by many genes, which the gene-level test accumulates. The
dispersion rises slightly with age, not significantly (adjusted p
0.066).

### Cluster-free

The expression-shift map tests the age effect on the expression of each
cell’s neighborhood, with the same model and relabeling.

``` r
cao$estimateShiftMap()
cao$plotShiftMap(font.size = c(2, 3))
```

![](onek1k_cacoa_files/figure-gfm/shift-map-1.png)<!-- -->

The map calls nearly all T and NK cells and parts of the B cells and
platelets, in line with the cell-type test. Per cell type, both maps are
summarized by an exact group-level permutation test of the type’s mean
statistic:

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

![](onek1k_cacoa_files/figure-gfm/map-summary-1.png)<!-- -->

In the density summary (left), ten populations change as a whole: the
naive and central-memory CD4 and CD8 T cells and the regulatory T cells
lose density, the NK, gamma-delta, effector-memory CD8 and cytotoxic CD4
T cells and the CD16 monocytes gain. The expression summary (right)
calls 15 populations, all T and NK populations among them, but not the
naive B cells, monocytes, dendritic cells, plasmablasts or progenitors.

The calls of the expression-shift map are protected at the level of the
data set: the test of the chosen scale is designed so that about one
data set in ten without any effect produces calls, and when one does,
the calls cover whole regions, because overlapping neighborhoods share
the same chance association. With age shuffled among the donors (three
shuffles, run outside this notebook with the previous version), the map
called nothing in one shuffle and a fifth to a third of the cells in the
other two; at the level of whole cell types, 40 shuffles gave p-values
below 0.05 in 5 % of the tests, as expected. A map that calls most of
the cells is therefore read together with the cell-type test and the
size of the shift.

## Differential expression and its function

Differential expression asks which genes change with age, so that the
change can be interpreted; its counts follow the power, which is why the
shift plot shows them only as a margin. Pseudobulk limma-voom on the
same model fits the grouping term as a random intercept: one correlation
between the donors of a pool, shared by the genes of a cell type. The
fold changes are per decade.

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

![](onek1k_cacoa_files/figure-gfm/plot-de-counts-1.png)<!-- -->

Genes are found in 11 populations, most in the naive CD4 T cells (245),
the NK cells (103), the central-memory CD4 (46), naive CD8 (45) and
effector-memory CD8 T cells (33). The counts follow the power: four
populations that shift significantly (the CD16 monocytes, regulatory T
cells, memory B cells and cytotoxic CD4 T cells) have no DE gene at all.

``` r
cao$plotVolcano(cell.types = "CD4 Naive")
```

![](onek1k_cacoa_files/figure-gfm/plot-volcano-1.png)<!-- -->

The fold changes are per decade and small: at most about 0.26 log2 units
in the naive CD4 T cells. The most significant genes are those that lead
the gsd test of this cell type (above).

Gene-set enrichment (GSEA over the GO biological processes) ranks the
genes of each cell type by their signed DE z-score; the collapsed
heatmaps group the enriched terms by their most frequent words,
separately for the terms up and down with age:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](onek1k_cacoa_files/figure-gfm/plot-gsea-up-1.png)<!-- -->

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](onek1k_cacoa_files/figure-gfm/plot-gsea-down-1.png)<!-- -->

``` r
cao$plotEnrichment(cell.type = "CD4 Naive", name = "GSEA", genes = "up", n = 15)
```

![](onek1k_cacoa_files/figure-gfm/plot-gsea-cd4n-1.png)<!-- -->

Cytoplasmic translation and ribosome biogenesis go up with age in the
naive CD4 T cells and the NK cells, and down in the regulatory,
effector-memory CD4 and naive CD8 T cells; in the naive CD4 T cells the
responses to lipopolysaccharide and lipids and apoptotic signaling also
rise.

## Alternative models

### Age as a number or as two groups

A common alternative is to split the donors into age groups. The same
donors and model, with the age replaced by a split at the median (`old`
against `young`):

``` r
meta <- cao$sample.meta
meta$age.group <- factor(ifelse(meta$age > median(meta$age), "old", "young"), levels = c("young", "old"))
cao$sample.meta <- meta
cao$setModel(~ age.group + sex + (1 | pool), test = "age.group", verbose = FALSE)
cao$estimateComposition(name = "composition.groups")
cao$estimateExpressionShifts(name = "expression.shifts.groups")
cao$setModel(~ age + sex + (1 | pool), test = "age", numeric.step = 10, verbose = FALSE)
padj.composition <- function(nm) cao$test.results[[nm]]$contrast$per_cell$padj
padj.shifts <- function(nm) { r <- cao$test.results[[nm]]$results; r <- r[r$effect == "shift", ]; setNames(r$padj, r$celltype) }
ct <- names(padj.composition("coda")); cs <- names(padj.shifts("expression.shifts"))
cmp <- data.frame(continuous = padj.composition("coda")[ct], groups = padj.composition("composition.groups")[ct])
shf <- data.frame(continuous = padj.shifts("expression.shifts")[cs], groups = padj.shifts("expression.shifts.groups")[cs])
rbind(composition = colSums(cmp < 0.05, na.rm = TRUE), expression.shifts = colSums(shf < 0.05, na.rm = TRUE))
```

                      continuous groups
    composition                6      3
    expression.shifts         12      9

``` r
signif(shf[order(shf$continuous), ], 2)
```

                   continuous groups
    CD4 Naive          0.0055 0.0052
    CD8 TCM            0.0055 0.0610
    CD8 TEM            0.0055 0.0052
    Treg               0.0055 0.0230
    NK                 0.0063 0.0052
    CD4 TEM            0.0063 0.0170
    CD16 Mono          0.0063 0.2000
    B intermediate     0.0082 0.0920
    CD4 TCM            0.0130 0.0180
    gdT                0.0130 0.0052
    CD4 CTL            0.0280 0.0690
    B memory           0.0460 0.0210
    B naive            0.0580 0.0840
    CD8 Naive          0.1300 0.0230
    Platelet           0.1300 0.9100
    CD14 Mono          0.3200 0.0860
    Plasmablast        0.3200 0.0920
    cDC2               0.8100 0.9100
    MAIT               0.8500 0.4100
    NK_CD56bright      0.9400 0.8100
    HSPC               0.9400     NA
    pDC                0.9400 0.6800

Splitting the donors at the median age (67) loses evidence: the
composition test finds 6 cell types with age as a number and 3 with the
two groups, the expression shifts 12 against 9. The central-memory CD8 T
cells, CD16 monocytes, intermediate B cells and cytotoxic CD4 T cells
are significant only with the number; the naive CD8 T cells only with
the groups (adjusted p 0.13 against 0.023), perhaps because their change
is not a straight line in age (not tested here). The split discards the
order of the donors within each half: a donor of 30 and one of 65 count
the same.

### The pool as a random intercept or as a fixed factor

For the DE, the pool can also be fitted as a fixed factor (69 parameters
for 200 donors) instead of a random intercept:

``` r
cao$setModel(~ age + sex + pool, test = "age", numeric.step = 10, verbose = FALSE)
cao$estimateDEPerCellType(test = "limma-voom", name = "de.pool.fixed")
cao$setModel(~ age + sex + (1 | pool), test = "age", numeric.step = 10, verbose = FALSE)
cowplot::plot_grid(cao$plotDECounts() + ggplot2::ggtitle("pool as a random intercept"),
                   cao$plotDECounts(name = "de.pool.fixed") + ggplot2::ggtitle("pool as a fixed factor"), ncol = 2)
```

![](onek1k_cacoa_files/figure-gfm/de-pool-fixed-1.png)<!-- -->

``` r
round(attr(cao$test.results$de, "block.correlation"), 2)
```

    B intermediate       B memory        B naive      CD14 Mono      CD16 Mono 
              0.05           0.04           0.08           0.08           0.06 
           CD4 CTL      CD4 Naive        CD4 TCM        CD4 TEM      CD8 Naive 
              0.05           0.17           0.21           0.05           0.08 
           CD8 TCM        CD8 TEM           cDC2            gdT           MAIT 
              0.05           0.11           0.00           0.05           0.04 
                NK  NK_CD56bright    Plasmablast           Treg 
              0.13           0.03             NA           0.04 

Note the different scales: the fixed factor finds 35 genes in all cell
types together against 503 with the random intercept (22 against 245 in
the naive CD4 T cells, 3 against 103 in the NK cells); only the MAIT
cells gain (4 against none). The within-pool correlations are small (at
most 0.21, in the central-memory CD4 T cells): the pools differ little,
and a parameter per pool costs more degrees of freedom than it removes
variation. The gsd test of the expression shifts fits no pool parameters
either; it only restricts the relabeling.

## Robustness

### Single donors

How much each donor moves each shift when it is left out (in jackknife
standard errors):

``` r
cao$plotSampleInfluence()
```

![](onek1k_cacoa_files/figure-gfm/plot-influence-1.png)<!-- -->

No donor moves a shift by more than one standard error, except two in
the plasmablasts, where few donors have enough cells.

The fit diagnostics: each donor’s residual in each cell type and its
influence on the estimate, for the shifts and the composition:

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "sex")
```

![](onek1k_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png)<!-- -->

``` r
cao$plotFitDiagnostics("composition", color.by = "sex")
```

![](onek1k_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png)<!-- -->

A few donors lie more than three residual standard deviations from the
composition fit in single cell types (named), but none changes a loading
by a standard error: the results do not rest on single donors.

The donor distances left once age and sex are removed, colored by two
technical variables the model leaves out: the number of cells the donor
had before the subsampling to 800, and the number in the pool’s name.

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "n.cells.all", shape.by = "sex"),
                   cao$plotSampleDistances(values = "residual", color.by = "pool.number", shape.by = "sex"),
                   cao$plotSampleDistances(space = "composition", values = "residual", color.by = "n.cells.all", shape.by = "sex"), ncol = 3)
```

![](onek1k_cacoa_files/figure-gfm/residual-maps-1.png)<!-- -->

The pool number structures the expression residuals (adjusted R² 0.04):
donors of low-numbered pools lie on one side of the map, those of
high-numbered pools on the other. The pool number is also associated
with age, so a difference between pools could be taken for an age
effect. The grouping term guards the tests against this: the age is
relabeled only among donors of the same pool. It does not remove the
pool differences from the estimates. The number of cells before the
subsampling explains about 1 % of the expression residuals and nothing
of the composition residuals.

### Other models

The shifts refitted without sex, without the grouping term, and with the
number of cells per donor:

``` r
cao$checkSensitivity(covariate.sets = list(current = ~ age + sex + (1 | pool), "without sex" = ~ age + (1 | pool),
                                           "without the pool" = ~ age + sex, "plus n.cells.all" = ~ age + sex + n.cells.all + (1 | pool)))
```

``` r
cao$plotSensitivity()
```

![](onek1k_cacoa_files/figure-gfm/plot-sensitivity-1.png)<!-- -->

Eleven populations are significant under all four models, with nearly
the same magnitudes. The naive CD8 T cells become significant without
sex or without the grouping term, the naive B cells only without the
grouping term, and the intermediate B cells lose significance without
sex: differences of significance near the threshold, not of the size of
the effect.

``` r
cao$checkSensitivity(analysis = "composition", covariate.sets = list(current = ~ age + sex + (1 | pool), "without sex" = ~ age + (1 | pool),
                                                                     "without the pool" = ~ age + sex))
```

``` r
cao$plotSensitivity(analysis = "composition")
```

![](onek1k_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png)<!-- -->

The six populations of the main result stay significant in all three
models with the same loadings. Four more (MAIT cells, CD14 monocytes,
intermediate and memory B cells) become significant when sex or the
grouping term is left out, and the central-memory CD4 T cells when sex
is left out: their loadings are small, within the range of shuffled
labels, and their significance depends on the model.

## Summary

- Age is tested as a continuous variable, per decade, adjusted for sex
  and relabeled within the processing pools; the pools are associated
  with age, which the grouping term handles.
- The composition shows the known changes of the aging immune system:
  fewer naive CD8 and CD4 T cells, more cytotoxic and effector-memory T
  cells, NK cells and CD16 monocytes.
- 12 of 22 populations shift in expression with age, the T and NK
  populations most; the shifts are small per decade but consistent over
  many genes (LRRN3 and NOG decrease in the naive CD4 T cells).
- The density map calls mainly the naive CD8 T cells; tested as whole
  populations, ten populations change in density. The expression-shift
  map calls nearly all T and NK cells and is read together with the
  cell-type test.
- Cutting the age into two groups loses evidence; fitting the pool as a
  factor loses most of the DE genes.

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
      [9] mgcv_1.9-5                  coda.base_1.0.8            
     [11] sccore_1.0.7                png_0.1-9                  
     [13] systemfonts_1.3.1           vctrs_0.7.3                
     [15] reshape2_1.4.5              stringr_1.5.2              
     [17] pkgconfig_2.0.3             crayon_1.5.3               
     [19] fastmap_1.2.0               XVector_0.50.0             
     [21] labeling_0.4.3              rmarkdown_2.30             
     [23] enrichplot_1.30.5           purrr_1.1.0                
     [25] bit_4.6.0                   xfun_0.53                  
     [27] cachem_1.1.0                aplot_0.3.2                
     [29] jsonlite_2.0.0              blob_1.3.0                 
     [31] tidydr_0.0.7                DelayedArray_0.36.1        
     [33] BiocParallel_1.44.0         tweenr_2.0.3               
     [35] irlba_2.4.1                 cluster_2.1.8.3            
     [37] parallel_4.5.1              R6_2.6.1                   
     [39] stringi_1.8.7               RColorBrewer_1.1-3         
     [41] GenomicRanges_1.62.1        GOSemSim_2.36.0            
     [43] SummarizedExperiment_1.40.0 Rcpp_1.1.2                 
     [45] Seqinfo_1.0.0               knitr_1.50                 
     [47] ggtangle_0.1.5              R.utils_2.13.0             
     [49] IRanges_2.44.0              splines_4.5.1              
     [51] igraph_2.3.4                tidyselect_1.2.1           
     [53] abind_1.4-8                 qvalue_2.42.0              
     [55] yaml_2.3.10                 codetools_0.2-20           
     [57] lattice_0.23-1              tibble_3.3.0               
     [59] plyr_1.8.9                  Biobase_2.70.0             
     [61] treeio_1.34.0               withr_3.0.2                
     [63] KEGGREST_1.50.0             S7_1.0.0                   
     [65] evaluate_1.0.5              gridGraphics_0.5-1         
     [67] scatterpie_0.2.6            polyclip_1.10-7            
     [69] Biostrings_2.78.0           pillar_1.11.1              
     [71] ggtree_4.0.5                MatrixGenerics_1.22.0      
     [73] stats4_4.5.1                clusterProfiler_4.18.4     
     [75] ggfun_0.2.2                 generics_0.1.4             
     [77] S4Vectors_0.48.1            ggplot2_4.0.4              
     [79] scales_1.4.0                tidytree_0.4.9             
     [81] glue_1.8.0                  gdtools_0.6.0              
     [83] lazyeval_0.2.3              tools_4.5.1                
     [85] ggnewscale_0.5.2            data.table_1.18.6.1        
     [87] locfit_1.5-9.12             fgsea_1.36.2               
     [89] ggiraph_0.9.7               fs_1.6.6                   
     [91] fastmatch_1.1-8             cowplot_1.2.0              
     [93] grid_4.5.1                  tidyr_1.3.2                
     [95] ape_5.8-1                   AnnotationDbi_1.72.0       
     [97] nlme_3.1-172                patchwork_1.3.2            
     [99] ggforce_0.5.0               cli_3.6.5                  
    [101] rappdirs_0.3.3              fontBitstreamVera_0.1.1    
    [103] S4Arrays_1.10.1             dplyr_1.2.1                
    [105] gtable_0.3.6                R.methodsS3_1.8.2          
    [107] yulab.utils_0.2.6           DESeq2_1.50.2              
    [109] digest_0.6.37               fontquiver_0.2.1           
    [111] BiocGenerics_0.56.0         SparseArray_1.10.10        
    [113] ggrepel_0.9.8               ggplotify_0.1.4            
    [115] org.Hs.eg.db_3.22.0         htmlwidgets_1.6.4          
    [117] farver_2.1.2                memoise_2.0.1              
    [119] htmltools_0.5.8.1           R.oo_1.27.1                
    [121] lifecycle_1.0.5             httr_1.4.7                 
    [123] GO.db_3.22.0                fontLiberation_0.1.0       
    [125] bit64_4.8.6                 MASS_7.3-66                
