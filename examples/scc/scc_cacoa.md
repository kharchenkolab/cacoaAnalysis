Squamous cell carcinoma: tumor against normal skin of the same patients
(Ji et al. 2020)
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
- [What the pairing changes](#what-the-pairing-changes)
- [Robustness](#robustness)
- [Summary](#summary)
- [Session info](#session-info)

Ji et al. (2020, Cell) profiled cutaneous squamous cell carcinomas and
normal skin of the same patients by scRNA-seq. The cohort of the Cacoa
preprint: 17 samples of 10 patients, 7 of them with both a tumor and a
normal sample.

What this notebook shows beyond the quick start:

- a **paired design**: the grouping term `(1 | patient)` relabels the
  condition within patients, and the notebook compares it with the
  unpaired model, with the patient as a fitted factor and, for the
  composition and the DE, with a random intercept per patient;
- populations present in one condition only (the tumor-specific
  keratinocytes), left out of the composition test;
- differential expression and its functional interpretation, next to the
  expression shifts.

``` r
library(cacoa)
```

## Initialization

`prepare_scc_inputs.R` (next to this notebook) builds the input from the
preprint’s Conos object: raw counts, the paper’s annotation, the cell
graph and UMAP, a Harmony graph of the same cells, and the sample table
(per sample the condition, the patient and two technical summaries: the
number of cells and the median UMI count per cell).

``` r
d <- readRDS(params$inputs)
d$sample.meta
```

               condition patient n.cells median.umi
    P10_Normal    Normal     P10    2032    10040.5
    P10_Tumor      Tumor     P10    2244     9672.5
    P1_Normal     Normal      P1     937    10694.0
    P1_Tumor       Tumor      P1    1378    22269.0
    P2_Normal     Normal      P2    3972     7447.5
    P2_Tumor       Tumor      P2    2438    10499.0
    P3_Normal     Normal      P3    1224     2759.0
    P4_Tumor       Tumor      P4    2987     6751.0
    P5_Normal     Normal      P5     982     8040.0
    P5_Tumor       Tumor      P5    1477     7744.0
    P6_Normal     Normal      P6    4329     7869.0
    P6_Tumor       Tumor      P6    2008    11222.5
    P7_Normal     Normal      P7    2161     9377.0
    P7_Tumor       Tumor      P7    3190    12070.0
    P8_Tumor       Tumor      P8    1441     5899.0
    P9_Normal     Normal      P9    4641     8667.0
    P9_Tumor       Tumor      P9    1633    12283.0

``` r
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = d$embedding, graph = d$graph, n.cores = params$n.cores, verbose = FALSE)
cao$setOptions(n.permutations = params$n.permutations, seed = 1)
```

``` r
cao$plotEmbedding(color.by = c("cell.groups", "condition"), size = 0.2, alpha = 0.2, font.size = c(2, 3))
```

![](scc_cacoa_files/figure-gfm/embedding-1.png)<!-- -->

The keratinocyte compartment separates by condition on the embedding;
the immune and stromal populations mix more.

## The model

### The design

``` r
print(cao$checkDesign(test = "condition"))
```

    Design check: 17 samples, 3 covariates, test variable 'condition'
      association with 'condition': median.umi 0.36, n.cells 0.20
      Warning (2):
        - 6 of 8 'Normal' samples have 'n.cells' outside the range of 'Tumor' (1380-3190): adjusted for 'n.cells', the condition effect there rests on a fitted trend of 'n.cells' beyond the values observed in 'Tumor' -> compare with the samples in the common range of 'n.cells' (cao$excludeSamples())
        - 4 of 9 'Tumor' samples have 'median.umi' above the range of 'Normal' (2760-10700): adjusted for 'median.umi', the condition effect there rests on a fitted trend of 'median.umi' beyond the values observed in 'Normal' -> compare with the samples in the common range of 'median.umi' (cao$excludeSamples())
      Note (2):
        - 'median.umi' differs between the levels of 'condition' (association 0.36) -> adjust for 'median.umi' and compare with the unadjusted result (cao$checkSensitivity())
        - 'patient' pairs the samples across 'condition' (7 of 10 patients have a sample at more than one level): a blocking factor -> use block.vars = "patient" (permutations within patient), or add it to the model if the degrees of freedom allow

``` r
cao$plotDesign("balance")
```

![](scc_cacoa_files/figure-gfm/plot-design-balance-1.png)<!-- -->

The check recognizes the pairing: every patient holds at most one sample
per condition, which makes `patient` a grouping factor rather than a
covariate. The median UMI count is somewhat higher in the tumor samples.

### What the covariates explain

The patient has 10 levels for 17 samples, so it is screened only when
named:

``` r
cao$screenCovariates(covariates = c("condition", "patient", "n.cells", "median.umi"))
```

``` r
cao$plotCovariateScreen()
```

![](scc_cacoa_files/figure-gfm/plot-screen-1.png)<!-- -->

``` r
cao$plotVariancePartition(c("condition", "patient"))
```

![](scc_cacoa_files/figure-gfm/plot-varpart-1.png)<!-- -->

Metadata separation: every column of the sample table against the
expression distances combined over all cell types (the screen’s “all
cell types” row, each column alone):

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

![](scc_cacoa_files/figure-gfm/metadata-separation-1.png)<!-- -->

Once the condition is accounted for, the patient explains about as much
of the between-sample variation as the condition in most cell types (its
unique share in the variance partition). On its own it explains nothing
(adjusted R² below zero on the sample maps below): the tumor-normal
difference dominates the distances, and the patient differences show
only within each arm. On the maps the condition separates the arms along
the first axis, in the differentiated keratinocytes most clearly.

``` r
cowplot::plot_grid(cao$plotSampleDistances(cell.type = "KC_Diff", color.by = "patient", shape.by = "condition"),
                   cao$plotSampleDistances(color.by = "patient", shape.by = "condition"),
                   cao$plotSampleDistances(space = "composition", color.by = "patient", shape.by = "condition"), ncol = 3)
```

![](scc_cacoa_files/figure-gfm/plot-sample-maps-1.png)<!-- -->

### Setting the model

The pairing enters the model as a grouping term: `(1 | patient)` is not
fitted, it restricts the relabeling of the condition to within patients.

``` r
cao$setModel(~ condition + (1 | patient), test = "condition")
cao$model
```

    Model: ~condition + (1 | patient)      dispersion: ~condition
           grouping term (1 | patient): not fitted; the tested variable is exchanged within its levels; levels that hold one value of it are exchanged as wholes
    Test: condition: Tumor vs Normal  (reference 'Normal': matched a control-like name; to change: test = "condition: Normal vs Tumor")
           unadjusted; permutations: block within 8 strata (384 distinct); 17 of 17 samples can change their value; smallest p-value 0.0026
           shift > 0: Tumor samples differ from Normal samples in a common direction, beyond within-group variability
    Samples: 17 used.   Issues: 1 note
      note: test 'condition: Tumor vs Normal': 3 of the 3 levels of 'patient' that hold one value of the tested variable are exchanged as wholes, among levels with the same make-up

The printout gives the relabelings: the 7 pairs flip their labels, and
the three patients with one sample exchange their labels among
themselves as whole patients, which bounds the smallest attainable
p-value.

## Composition

### Cluster-based

As in the preprint, the tumor-specific keratinocytes (`TSK`) are left
out of the composition test: they occur in tumors only, so their change
is a property of the annotation rather than a finding.

``` r
cao$estimateComposition(cells.to.remove = "TSK")
cao$plotComposition()
```

![](scc_cacoa_files/figure-gfm/composition-1.png)<!-- -->

The tumor-enriched dendritic cells (`PDC`, `ASDC`), B cells and
macrophages rise, the differentiated and cycling keratinocytes and the
eccrine cells take a smaller share of the tumors.

``` r
cao$plotContrastTree()
```

![](scc_cacoa_files/figure-gfm/contrast-tree-1.png)<!-- -->

``` r
cao$plotCodaCellTypes(value = "predicted")
```

![](scc_cacoa_files/figure-gfm/predicted-proportions-1.png)<!-- -->

Each patient’s two samples joined by a line show what the pairing uses:
the patients differ widely in their proportions, but the change from
normal to tumor goes the same way in nearly every patient.

``` r
cao$plotCompositionSamples(n.top = 8, pair.by = "patient")
```

![](scc_cacoa_files/figure-gfm/composition-samples-1.png)<!-- -->

### Cluster-free

``` r
cao$estimateDensityMap()
cao$plotDensityMap()
```

![](scc_cacoa_files/figure-gfm/density-1.png)<!-- -->

The density map finds the same changes without the annotation: denser in
the tumors are the plasmacytoid dendritic cells, the macrophage and
`CD1C` dendritic-cell region and the tip of the `CLEC9A` dendritic
cells; less dense are the basal and the differentiated keratinocytes.

## Expression shifts

### Cluster-based

``` r
cao$estimateExpressionShifts()
```

``` r
cao$plotExpressionShifts()
```

![](scc_cacoa_files/figure-gfm/plot-shifts-1.png)<!-- -->

The genes behind the shifts of the cell types that change most (dots:
changed at a gene-level FDR of 10 %):

``` r
cao$plotExpressionShiftGenes()
```

![](scc_cacoa_files/figure-gfm/shift-genes-1.png)<!-- -->

The tumor-only populations (`TSK`, `PDC`, B cells) cannot be tested. Of
the 13 cell types with a measured shift, 12 shift significantly; only
the MDSC do not. The keratinocyte states change most, followed by the
fibroblasts and a group of immune and adnexal populations. The gene
margin follows the same order: thousands of genes in the keratinocytes,
about a hundred in the endothelial cells.

``` r
cao$plotExpressionShifts(effect = "var")
```

![](scc_cacoa_files/figure-gfm/plot-var-1.png)<!-- -->

``` r
cao$plotShiftDetail("Fibroblast")
```

![](scc_cacoa_files/figure-gfm/plot-shift-detail-1.png)<!-- -->

### Cluster-free

`keep.genes = TRUE` keeps the per-gene evidence of the map, for the gene
programs below.

``` r
cao$estimateShiftMap(keep.genes = TRUE)
cao$plotShiftMap(font.size = c(2, 3))
```

![](scc_cacoa_files/figure-gfm/shift-map-1.png)<!-- -->

#### The map on another graph

The same map on a Harmony graph of the same cells, to see how much the
result depends on the graph:

``` r
cao.h <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                   embedding = d$alternatives$harmony$embedding, graph = d$alternatives$harmony$graph, n.cores = params$n.cores, verbose = FALSE)
cao.h$setOptions(n.permutations = params$n.permutations, seed = 1)
cao.h$setModel(~ condition + (1 | patient), test = "condition")
cao.h$estimateShiftMap()
cao.h$plotShiftMap(font.size = c(2, 3))
```

![](scc_cacoa_files/figure-gfm/shift-map-harmony-1.png)<!-- -->

Per cell type, the maps are summarized by an exact group-level
permutation test of the type’s mean statistic. The density map and the
shift map on the preprint’s graph, then the shift map on both graphs:

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

![](scc_cacoa_files/figure-gfm/map-summary-1.png)<!-- -->

``` r
cao.h$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cluster.free.expr.shifts") + ggplot2::ggtitle("preprint graph"),
                   cao.h$plotMapSummary("cluster.free.expr.shifts") + ggplot2::ggtitle("Harmony graph"), ncol = 2)
```

![](scc_cacoa_files/figure-gfm/map-summary-graphs-1.png)<!-- -->

The density map calls the populations the composition calls. The shift
map calls every cell type on both graphs, and on the preprint’s graph in
nearly all of their cells. On the Harmony graph, the tumor-only B cells
and plasmacytoid dendritic cells are called in only 6 % and 4 % of their
cells: there they form their own neighborhoods without normal cells,
which cannot be compared between the conditions. On the preprint’s
alignment the same cells are linked to normal cells of other types and
get a value. This is the graph dependence of the pf notebook seen from
the other side: whether a population present in one condition only is
compared at all depends on how the graph links it to the rest.

#### Gene programs

Which genes change together, and where: the genes changed in the shift
map, clustered into programs by the correlation of their changes over
the cells; each program has a score per cell and member genes
(descriptive: found and described on the same data).

The 1,000 genes changed in the most cells are clustered (`n.top.genes`).
Genes changed in only a few cells add noise rather than structure to the
clustering.

``` r
cao$estimateGenePrograms(source = "shift.map", n.top.genes = 1000)
```

``` r
cao$plotGeneProgramScores()
```

![](scc_cacoa_files/figure-gfm/gene-program-scores-1.png)<!-- -->

Most programs change throughout the tissue, in the keratinocytes and the
immune cells alike. Program 1 is up in the tumors in nearly every cell;
its top genes (the z-scores of the map per gene, below) are
interferon-response genes (`IFI6`, `MX1`, `EPSTI1`, `LY6E`, `TYMP`): the
tumor tissue as a whole is in an interferon-stimulated state.

``` r
cao$plotGeneProgramGenes(program.id = 1)
```

![](scc_cacoa_files/figure-gfm/gene-program-genes-1.png)<!-- -->

The split-sample test finds programs on a random half of the samples and
tests each one on the other half:

``` r
split <- cao$testGeneProgramsSplit(n.programs = 8)
split$summary
```

      program n.genes n.cells.tested    called median.z group.p.min
    1       1     118          21262 0.8720252 2.075844       0.094
    2       2     110          21262 0.9907346 2.161367       0.094
    3       3     125          21262 0.9970370 2.234852       0.094
    4       4     185          21262 0.9970370 2.422012       0.094
    5       5     174          21262 0.9931803 2.189155       0.094
    6       6      76          21262 0.5364970 1.971149       0.094
    7       7      81          21262 0.9899351 2.187427       0.094
    8       8     131          21262 0.9898881 2.345978       0.094

On the test half, seven of the eight programs are called in 87-100 % of
the tested cells (`called`). The group-level p-value is 0.094 for all of
them: with about half of the 17 samples, a few pairs, that is the
smallest value the relabeling allows, so the per-cell calls carry the
evidence here.

## Differential expression and its function

Pseudobulk limma-voom on the same model. The grouping term enters limma
as a random intercept per patient: one correlation between the samples
of a patient, shared by the genes of a cell type and estimated from
them.

``` r
cao$estimateDEPerCellType(test = "limma-voom")
head(cao$test.results$de[["KC_Diff"]]$res[, c("Gene", "log2FoldChange", "pvalue", "padj", "CellFrac")], 10)
```

               Gene log2FoldChange       pvalue         padj  CellFrac
    RORA       RORA      -3.660672 5.281906e-12 5.056369e-08 0.7343677
    CYBA       CYBA       2.483761 3.246851e-11 1.554105e-07 0.3235543
    GYG1       GYG1       1.878359 1.078181e-10 2.868325e-07 0.3180066
    COBL       COBL      -2.660606 1.198506e-10 2.868325e-07 0.1623883
    SDC4       SDC4      -2.020311 1.864508e-10 3.209350e-07 0.5817583
    NMB         NMB       1.764405 2.027975e-10 3.209350e-07 0.1644570
    TXNDC17 TXNDC17       1.766639 2.346752e-10 3.209350e-07 0.7701928
    PTTG1     PTTG1       1.865171 3.105635e-10 3.716281e-07 0.3243065
    TPPP3     TPPP3      -4.020132 4.381660e-10 4.468121e-07 0.6692995
    TIPARP   TIPARP      -2.111340 4.667420e-10 4.468121e-07 0.3569346

``` r
cao$plotDECounts()
```

![](scc_cacoa_files/figure-gfm/plot-de-counts-1.png)<!-- -->

``` r
cao$plotVolcano(cell.types = "Fibroblast")
```

![](scc_cacoa_files/figure-gfm/plot-volcano-1.png)<!-- -->

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](scc_cacoa_files/figure-gfm/plot-gsea-up-1.png)<!-- -->

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](scc_cacoa_files/figure-gfm/plot-gsea-down-1.png)<!-- -->

Up in the tumors: mitochondrial, ribosome-biogenesis and metabolic terms
in the keratinocytes, the pilosebaceous cells and the melanocytes,
interferon and innate-immune terms in the melanocytes, the macrophages
and the dendritic cells, and cell-cycle terms in the T cells. Down in
the tumors: epithelial development and differentiation terms in the
keratinocytes and the adnexal cells, and cytoplasmic translation in the
immune cells. The top terms of the fibroblasts, collagen and antigen
presentation among them:

``` r
cao$plotEnrichment(cell.type = "Fibroblast", name = "GSEA", genes = "up", n = 15)
```

![](scc_cacoa_files/figure-gfm/plot-gsea-fibroblast-1.png)<!-- -->

## What the pairing changes

The paired model against the unpaired one and against the patient as a
fitted factor. For the expression shifts, the sensitivity check refits
all three:

``` r
cao$checkSensitivity(covariate.sets = list(current = ~ condition + (1 | patient), "unpaired" = ~ condition,
                                           "patient as a factor" = ~ condition + patient,
                                           "plus n.cells" = ~ condition + n.cells + (1 | patient),
                                           "plus median.umi" = ~ condition + median.umi + (1 | patient)))
```

``` r
cao$plotSensitivity()
```

![](scc_cacoa_files/figure-gfm/plot-sensitivity-1.png)<!-- -->

The grouping term only restricts the relabeling, so the paired shifts
and their intervals are those of the unpaired model; the unpaired test
already reaches its smallest p-value in most cell types, so the pairing
gains little for the shifts. The patient as a fitted factor makes the
normalized shifts larger (the within-group spread shrinks once the
patients are removed) but leaves 6 residual degrees of freedom, and the
gene-level test then calls nothing.

For the composition, the pairing matters. The loadings without the
pairing, with it, and with a random intercept per patient
(`random.baseline = TRUE`: the patient as a random baseline, every
patient contributing):

``` r
cao$setModel(~ condition, test = "condition", verbose = FALSE)
cao$estimateComposition(cells.to.remove = "TSK", name = "coda.unpaired")
cao$setModel(~ condition + (1 | patient), test = "condition", verbose = FALSE)
cao$estimateComposition(cells.to.remove = "TSK", random.baseline = TRUE, name = "coda.random")
cowplot::plot_grid(cao$plotComposition(name = "coda.unpaired", center = "none") + ggplot2::ggtitle("unpaired"),
                   cao$plotComposition(center = "none") + ggplot2::ggtitle("paired: relabeling within patients"),
                   cao$plotComposition(name = "coda.random", center = "none") + ggplot2::ggtitle("random intercept per patient"), ncol = 3)
```

![](scc_cacoa_files/figure-gfm/pairing-composition-1.png)<!-- -->

The loadings hardly change; what changes is how much they stand out from
the relabeling noise (gray bands). Comparing the samples within patients
removes the patient differences from the comparison, and more cell types
pass the adjustment: 2 without the pairing, 7 with the relabeling within
patients, 9 with the random intercept. The random intercept estimates
how much of each cell type’s log-ratio variance lies between patients:

``` r
round(cao$test.results$coda.random$random$icc, 2)
```

                ASDC           B Cell             CD1C           CLEC9A 
                0.00             0.50             0.82             0.76 
             Eccrine Endothelial Cell       Fibroblast         KC_Basal 
                0.50             0.59             0.09             0.82 
              KC_Cyc          KC_Diff               LC             MDSC 
                0.94             0.91             0.76             0.87 
                 Mac       Melanocyte               NK              PDC 
                0.82             0.82             0.50             0.00 
       Pilosebaceous            Tcell 
                0.50             0.50 

For the DE, limma-voom with the patient as a random intercept against
the unpaired model and the patient as a fixed factor:

``` r
cao$setModel(~ condition, test = "condition", verbose = FALSE)
cao$estimateDEPerCellType(test = "limma-voom", name = "de.unpaired")
cao$setModel(~ condition + patient, test = "condition", verbose = FALSE)
cao$estimateDEPerCellType(test = "limma-voom", name = "de.fixed")
cao$setModel(~ condition + (1 | patient), test = "condition", verbose = FALSE)
cowplot::plot_grid(cao$plotDECounts(name = "de.unpaired") + ggplot2::ggtitle("unpaired"),
                   cao$plotDECounts() + ggplot2::ggtitle("random intercept per patient"),
                   cao$plotDECounts(name = "de.fixed") + ggplot2::ggtitle("patient as a fixed factor"), ncol = 3)
```

![](scc_cacoa_files/figure-gfm/pairing-de-1.png)<!-- -->

With the random intercept, more genes are found than without the pairing
in every cell type with DE genes (in `KC_Diff`, about 4,900 against
4,000). The patient as a fixed factor finds about as many in the
keratinocytes, at the price of 9 of the 15 residual degrees of freedom
(10 patients).

## Robustness

``` r
cao$plotSampleInfluence()
```

![](scc_cacoa_files/figure-gfm/plot-influence-1.png)<!-- -->

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "median.umi", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "n.cells", shape.by = "condition"), ncol = 2)
```

![](scc_cacoa_files/figure-gfm/residual-maps-1.png)<!-- -->

The technical summaries, not in the model, hardly structure the residual
distances, and adding them to the model (above) changes little.

The fit diagnostics: each sample’s residual in each cell type and its
influence on the estimate, for the shifts and the composition:

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "median.umi")
```

![](scc_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png)<!-- -->

``` r
cao$plotFitDiagnostics("composition", color.by = "median.umi")
```

![](scc_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png)<!-- -->

``` r
cao$checkSensitivity(analysis = "composition", covariate.sets = list(current = ~ condition + (1 | patient), "unpaired" = ~ condition,
                                                                     "plus n.cells" = ~ condition + n.cells + (1 | patient),
                                                                     "plus median.umi" = ~ condition + median.umi + (1 | patient)))
```

``` r
cao$plotSensitivity(analysis = "composition")
```

![](scc_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png)<!-- -->

## Summary

- Tumor against normal skin is a strong contrast in almost every
  population, led by the keratinocyte states; the tumor-only populations
  show up in the composition and the cluster-free maps instead.
- The patient pairing is a large second source of variation. As a
  grouping term it restricts the relabeling to within patients and makes
  the composition test sharper; for the expression shifts it changes
  little here; as a fitted factor it spends most of the degrees of
  freedom and finds nothing.
- In the DE, the random intercept per patient finds more genes than the
  unpaired model.
- The gene programs of the shift map are broad and replicate on held-out
  samples; the first is an interferon response raised in the tumors
  throughout the tissue.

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
