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
- [Robustness](#robustness)
  - [Single samples](#single-samples)
  - [Other models](#other-models)
- [Summary](#summary)

Ji et al. (2020, Cell) profiled cutaneous squamous cell carcinomas and
normal skin of the same patients by scRNA-seq. The cohort of the Cacoa
preprint: 17 samples of 10 patients, 7 of them with both a tumor and a
normal sample.

What this notebook shows beyond the quick start:

- a **paired design**: the grouping term `(1 | patient)` restricts the
  permutations of the condition to within patients, so each tumor is
  compared with the normal skin of the same patient. Each main result is
  shown for the unpaired and the paired model side by side, and for the
  patient as a fitted factor or a random intercept where these apply;
- populations present in one condition only (the tumor-specific
  keratinocytes), left out of the composition test;
- the expression-shift map on two cell graphs;
- differential expression and its functional interpretation, next to the
  expression shifts.

``` r
library(cacoa)
```

## Initialization

`prepare_scc_inputs.R` (next to this notebook) builds the input from the
preprint’s Conos object: raw counts, the paper’s annotation, the cell
graph and UMAP, a Harmony graph of the same cells, and the sample table
(condition, patient, the number of cells and the median UMI count per
cell).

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
cao$plotEmbedding(color.by = c("cell.groups", "condition"), size = 0.2, alpha = 0.2)
```

<img src="scc_cacoa_files/figure-gfm/embedding-1.png" width="990" />

The keratinocytes separate by condition on the embedding; the immune and
stromal populations mix more.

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

<img src="scc_cacoa_files/figure-gfm/plot-design-balance-1.png" width="990" />

Every patient holds at most one sample per condition, so `patient` is a
grouping factor rather than a covariate. The median UMI count is
somewhat higher in the tumors.

### What the covariates explain

The patient has 10 levels for 17 samples, so it is screened only when
named:

``` r
cao$screenCovariates(covariates = c("condition", "patient", "n.cells", "median.umi"))
```

``` r
cao$plotCovariateScreen()
```

<img src="scc_cacoa_files/figure-gfm/plot-screen-1.png" width="990" />

``` r
cao$plotVariancePartition(c("condition", "patient"))
```

<img src="scc_cacoa_files/figure-gfm/plot-varpart-1.png" width="990" />

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

<img src="scc_cacoa_files/figure-gfm/metadata-separation-1.png" width="660" />

Once the condition is accounted for, the patient explains about as much
of the between-sample variation as the condition in most cell types. On
its own it explains nothing: the tumor-normal difference dominates the
distances, and the patient differences show only within each arm. On the
sample maps the condition separates the arms along the first axis:

``` r
cowplot::plot_grid(cao$plotSampleDistances(cell.type = "KC_Diff", color.by = "patient", shape.by = "condition"),
                   cao$plotSampleDistances(color.by = "patient", shape.by = "condition"),
                   cao$plotSampleDistances(space = "composition", color.by = "patient", shape.by = "condition"), ncol = 3)
```

<img src="scc_cacoa_files/figure-gfm/plot-sample-maps-1.png" width="990" />

### Setting the model

The pairing enters the model as a grouping term: `(1 | patient)` is not
estimated as an effect; it restricts the permutations of the condition
to within patients.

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

The permutations swap the labels within each of the 7 pairs, and the
three patients with a single sample exchange labels among themselves;
this limits the number of distinct permutations and hence the smallest
attainable p-value. Below, each main analysis is run with this model and
with the unpaired model `~ condition`.

## Composition

### Cluster-based

The tumor-specific keratinocytes (`TSK`) occur in tumors only, so they
are left out of the composition test. Here we estimate the loadings
without the pairing, with permutation within patients, and with a random
intercept per patient (`random.baseline = TRUE`: every patient
contributes a baseline):

``` r
cao$estimateComposition(cells.to.remove = "TSK")
cao$estimateComposition(cells.to.remove = "TSK", formula = ~ condition, name = "coda.unpaired")
cao$estimateComposition(cells.to.remove = "TSK", random.baseline = TRUE, name = "coda.random")
```

``` r
cao$plotComposition(name = c("coda.unpaired", "coda", "coda.random"),
                    title = c("unpaired: ~ condition", "paired: ~ condition + (1 | patient)", "random intercept per patient"))
```

<img src="scc_cacoa_files/figure-gfm/plot-composition-1.png" width="990" />

The loadings hardly change; what changes is how far they stand out from
the permutation null (grey bands). Comparing samples within patients
removes the patient differences, and more cell types pass: 2 without the
pairing, 7 with permutation within patients, 9 with the random
intercept. The dendritic cells (`PDC`, `ASDC`), B cells and macrophages
rise in the tumors; the differentiated and cycling keratinocytes and the
eccrine cells fall.

The random intercept also estimates the share of each cell type’s
log-ratio variance that lies between patients:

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

Each patient’s two samples joined by a line show what the pairing uses:
the patients differ widely in their proportions, but the change from
normal to tumor goes the same way in nearly every patient.

``` r
cao$plotCompositionSamples(n.top = 8, pair.by = "patient")
```

<img src="scc_cacoa_files/figure-gfm/composition-samples-1.png" width="990" />

``` r
cao$plotContrastTree()
```

<img src="scc_cacoa_files/figure-gfm/contrast-tree-1.png" width="990" />

``` r
cao$plotCodaCellTypes(value = "predicted")
```

<img src="scc_cacoa_files/figure-gfm/predicted-proportions-1.png" width="990" />

### Cluster-free

Here we compute the density map with the paired and the unpaired model:

``` r
cao$estimateDensityMap()
cao$estimateDensityMap(formula = ~ condition, name = "density.unpaired")
```

``` r
cao$plotDensityMap()
```

<img src="scc_cacoa_files/figure-gfm/plot-density-1.png" width="990" />

``` r
cowplot::plot_grid(cao$plotDensityMap(name = "density.unpaired", panels = "z.adj", titles = c(z.adj = "unpaired: ~ condition")),
                   cao$plotDensityMap(panels = "z.adj", cell.groups = NULL, titles = c(z.adj = "paired: ~ condition + (1 | patient)")), ncol = 2)
```

<img src="scc_cacoa_files/figure-gfm/plot-density-pairing-1.png" width="990" />

The density map finds the composition changes without the annotation:
denser in the tumors are the plasmacytoid dendritic cells, the
macrophage and `CD1C` dendritic-cell region and the tip of the `CLEC9A`
dendritic cells; less dense are the basal and differentiated
keratinocytes. As for the cluster-based test, the pairing sharpens the
map.

## Expression shifts

### Cluster-based

Here we estimate the shifts with the paired model, the unpaired model
and the patient as a fitted factor:

``` r
cao$estimateExpressionShifts()
cao$estimateExpressionShifts(formula = ~ condition, name = "shifts.unpaired")
cao$estimateExpressionShifts(formula = ~ condition + patient, name = "shifts.patient")
```

``` r
cao$plotExpressionShifts(name = c("shifts.unpaired", "expression.shifts", "shifts.patient"),
                         title = c("unpaired: ~ condition", "paired: ~ condition + (1 | patient)", "patient as a factor"))
```

<img src="scc_cacoa_files/figure-gfm/plot-shifts-1.png" width="990" />

The tumor-only populations (`TSK`, `PDC`, B cells) cannot be tested.
With the pairing, 12 of the 13 cell types with a measured shift change;
only the MDSC do not. The keratinocyte states change most, then the
fibroblasts. The grouping term only restricts the permutations, so the
shifts and intervals are those of the unpaired model; what changes is
the p-values. Permuting within patients allows far fewer distinct
permutations, so the smallest attainable p-value rises (adjusted
0.014-0.019 against 0.0016 unpaired), and the MDSC fall below the
threshold. Here the paired analysis gains validity rather than power:
the unpaired test treats the two samples of a patient as independent.
The patient as a fitted factor makes the normalized shifts larger (the
within-group spread shrinks once the patients are removed) but leaves 6
residual degrees of freedom, and the gene-level test then detects no
genes.

The genes behind the largest shifts (dots: changed at a gene-level FDR
of 10 %):

``` r
cao$plotExpressionShiftGenes()
```

<img src="scc_cacoa_files/figure-gfm/shift-genes-1.png" width="605" />

``` r
cao$plotExpressionShifts(effect = "var")
```

<img src="scc_cacoa_files/figure-gfm/plot-var-1.png" width="825" />

``` r
cao$plotShiftDetail("Fibroblast")
```

<img src="scc_cacoa_files/figure-gfm/plot-shift-detail-1.png" width="990" />

### Cluster-free

Here we compute the expression-shift map with the paired model, keeping
the per-gene evidence for the gene programs below, and with the unpaired
model:

``` r
cao$estimateShiftMap(keep.genes = TRUE)
cao$estimateShiftMap(formula = ~ condition, name = "shift.map.unpaired")
```

``` r
cao$plotShiftMap()
```

<img src="scc_cacoa_files/figure-gfm/plot-shift-map-1.png" width="990" />

``` r
cowplot::plot_grid(cao$plotShiftMap(name = "shift.map.unpaired", panels = "z.adj", titles = c(z.adj = "unpaired: ~ condition")),
                   cao$plotShiftMap(panels = "z.adj", cell.groups = NULL, titles = c(z.adj = "paired: ~ condition + (1 | patient)")), ncol = 2)
```

<img src="scc_cacoa_files/figure-gfm/plot-shift-map-pairing-1.png" width="990" />

As for the cluster-based shifts, the two models give nearly the same
map.

#### The map on another graph

Here we compute the same map on a Harmony graph of the same cells:

``` r
cao.h <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                   embedding = d$alternatives$harmony$embedding, graph = d$alternatives$harmony$graph, n.cores = params$n.cores, verbose = FALSE)
cao.h$setOptions(n.permutations = params$n.permutations, seed = 1)
cao.h$setModel(~ condition + (1 | patient), test = "condition", verbose = FALSE)
cao.h$estimateShiftMap()
cao.h$plotShiftMap()
```

<img src="scc_cacoa_files/figure-gfm/shift-map-harmony-1.png" width="990" />

Per cell type, an exact permutation test of each map at the group level:
the density and shift maps on the preprint’s graph, then the shift map
on both graphs.

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

<img src="scc_cacoa_files/figure-gfm/map-summary-1.png" width="990" />

``` r
cao.h$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cluster.free.expr.shifts") + ggplot2::ggtitle("preprint graph"),
                   cao.h$plotMapSummary("cluster.free.expr.shifts") + ggplot2::ggtitle("Harmony graph"), ncol = 2)
```

<img src="scc_cacoa_files/figure-gfm/map-summary-graphs-1.png" width="990" />

On both graphs, the shift map detects changes in every cell type. On the
Harmony graph, the tumor-only B cells and plasmacytoid dendritic cells
are significant in only 6 % and 4 % of their cells: there they form
their own neighborhoods without normal cells, which cannot be compared.
On the preprint’s alignment the same cells are linked to normal cells of
other types and get a value. Whether a population present in one
condition only is compared at all depends on how the graph links it to
the rest.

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

<img src="scc_cacoa_files/figure-gfm/gene-program-scores-1.png" width="990" />

Per program, its genes most correlated with the program’s score:

``` r
cao$getGenePrograms()
```

               n.genes localization                                     top.genes
    Program 1       63        0.829     RPL23A, RPL18A, RPS2, RPL31, RPL21, EEF1D
    Program 2      109        0.603    ANKRD22, GRINA, FAM26F, ZNF706, GNB4, CD81
    Program 3       61        0.575       IGSF8, KLK11, PSMB8, BAIAP2, ANO1, EMP2
    Program 4      266        0.446       YWHAZ, TRIM29, PER2, SH3GL1, JUND, SIK1
    Program 5       76        0.357     PLA2G4E, ITPKC, NDEL1, CMIP, TLE3, LGALSL
    Program 6      114        0.298     ACTR3, PSMA5, SLC25A25, TAP1, CNDP2, TWF2
    Program 7       65        0.291      IFFO2, ACTN4, TMEM154, PKP1, GPC1, MACF1
    Program 8       71        0.193 ERRFI1, TIPARP, WNT7B, AC025335.1, FOXQ1, ERF
    Program 9      114        0.150     TXNDC17, GJB2, TUFM, CLCA2, KRT6B, AGTRAP
    Program 10      61        0.117        AP2M1, PKM, BSG, SERINC2, PSMB5, PSMA7

The programs separate the two compartments. Program 1, ribosomal-protein
genes (`RPL23A`, `RPL18A`, `RPS2`), is higher in the tumor keratinocytes
and lower in the macrophages and the CD1C dendritic cells. Programs 2, 3
and 6 rise in the myeloid cells (programs 3 and 6 also in the T cells
and the fibroblasts) and hold interferon-induced and antigen-processing
genes (`ANKRD22`, `PSMB8`, `TAP1`). Programs 4, 5, 7 and 8 are lower in
the tumor keratinocytes, programs 9 and 10 higher, program 9 with the
genes of activated keratinocytes `KRT6B` and `GJB2`.

The genes of program 1:

``` r
cao$plotGeneProgramGenes(program.id = 1)
```

<img src="scc_cacoa_files/figure-gfm/gene-program-genes-1.png" width="990" />

To test the programs, the split-sample test finds them on a random half
of the samples and tests each on the other half:

``` r
split <- cao$testGeneProgramsSplit(n.programs = 8)
split$summary
```

      program n.genes n.cells.tested    called median.z group.p.min
    1       1     133          23803 0.9945385 2.642024       0.029
    2       2     117          23803 0.9142545 2.443296       0.029
    3       3      76          23803 0.9803806 2.642135       0.029
    4       4      88          23803 0.9840356 2.236481       0.029
    5       5     158          23803 0.9929421 2.377657       0.029
    6       6     225          23803 1.0000000 2.950347       0.029
    7       7      85          23803 0.8948452 2.129181       0.029
    8       8     118          23803 0.9860942 2.334435       0.029

On the test half, all eight programs are called in 89-100 % of the
tested cells (`called`), and the group-level p-value is 0.029 for each
of them.

## Differential expression and its function

Here we run pseudobulk limma-voom with the pairing as a random intercept
per patient (one within-patient correlation per cell type, estimated
from its genes), with the unpaired model and with the patient as a fixed
factor:

``` r
cao$estimateDEPerCellType(test = "limma-voom")
cao$estimateDEPerCellType(test = "limma-voom", formula = ~ condition, name = "de.unpaired")
cao$estimateDEPerCellType(test = "limma-voom", formula = ~ condition + patient, name = "de.fixed")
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
cowplot::plot_grid(cao$plotDECounts(name = "de.unpaired") + ggplot2::ggtitle("unpaired"),
                   cao$plotDECounts() + ggplot2::ggtitle("random intercept per patient"),
                   cao$plotDECounts(name = "de.fixed") + ggplot2::ggtitle("patient as a fixed factor"), ncol = 3)
```

<img src="scc_cacoa_files/figure-gfm/plot-de-counts-1.png" width="990" />

With the random intercept, more genes are found than without the pairing
in every cell type with DE genes (in `KC_Diff`, about 4,900 against
4,000). The patient as a fixed factor finds about as many in the
keratinocytes, at the price of 9 of the 15 residual degrees of freedom.

``` r
cao$plotVolcano(cell.types = "Fibroblast")
```

<img src="scc_cacoa_files/figure-gfm/plot-volcano-1.png" width="660" />

Gene-set enrichment: GSEA over the GO biological processes on the genes
ranked by their signed DE z-score:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="scc_cacoa_files/figure-gfm/plot-gsea-up-1.png" width="990" />

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="scc_cacoa_files/figure-gfm/plot-gsea-down-1.png" width="990" />

Up in the tumors: mitochondrial, ribosome-biogenesis and metabolic terms
in the keratinocytes, pilosebaceous cells and melanocytes, interferon
and innate-immune terms in the melanocytes, macrophages and dendritic
cells, and cell-cycle terms in the T cells. Down: epithelial
differentiation in the keratinocytes and adnexal cells, and cytoplasmic
translation in the immune cells. The top terms of the fibroblasts:

``` r
cao$plotEnrichment(cell.type = "Fibroblast", name = "GSEA", genes = "up", n = 15)
```

<img src="scc_cacoa_files/figure-gfm/plot-gsea-fibroblast-1.png" width="880" />

## Robustness

### Single samples

The fit diagnostics show, for each sample and cell type, how far the
sample lies from the model’s fit (left) and how much leaving it out
moves the estimate (right); the samples are ordered and colored by their
median UMI count. Patterns to look for: a row with many dark tiles (one
sample driving several results), a column (a cell type the model fits
poorly), or a gradient along the color (a technical covariate missing
from the model).

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "median.umi")
```

<img src="scc_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png" width="990" />

For the shifts, one sample stands out: the normal skin of patient P10
lies far from the other normal samples in the three keratinocyte states
and moves their shifts by about one standard error each; the
keratinocyte shifts are large enough to stay well away from zero without
it (the leave-one-out ranges in the sensitivity plot below). The
melanocyte shift rests mostly on one tumor, P2’s (the dark influence
tile), which the sensitivity check flags as “driven by one sample”.

``` r
cao$plotFitDiagnostics("composition", color.by = "median.umi")
```

<img src="scc_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png" width="990" />

For the composition, the strongest residual patterns sit at the ends of
the depth range: the deepest sample (P1’s tumor, few dendritic cells and
macrophages) and the shallowest (P3’s normal skin, few keratinocytes).
Depth may shape which cells pass the quality filters; the sensitivity
check below adds it to the model.

The sample distances left after the condition is removed, colored by the
technical summaries:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "median.umi", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "n.cells", shape.by = "condition"), ncol = 2)
```

<img src="scc_cacoa_files/figure-gfm/residual-maps-1.png" width="990" />

The technical summaries hardly structure the residual distances.

### Other models

Here we refit the shifts and the composition with the technical
summaries added to the paired model:

``` r
cao$checkSensitivity(covariate.sets = list(current = ~ condition + (1 | patient), "unpaired" = ~ condition,
                                           "patient as a factor" = ~ condition + patient,
                                           "plus n.cells" = ~ condition + n.cells + (1 | patient),
                                           "plus median.umi" = ~ condition + median.umi + (1 | patient)))
```

``` r
cao$plotSensitivity()
```

<img src="scc_cacoa_files/figure-gfm/plot-sensitivity-1.png" width="990" />

``` r
cao$checkSensitivity(analysis = "composition", covariate.sets = list(current = ~ condition + (1 | patient), "unpaired" = ~ condition,
                                                                     "plus n.cells" = ~ condition + n.cells + (1 | patient),
                                                                     "plus median.umi" = ~ condition + median.umi + (1 | patient)))
```

``` r
cao$plotSensitivity(analysis = "composition")
```

<img src="scc_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png" width="990" />

Adding the number of cells or the depth changes neither the shifts nor
the loadings much.

## Summary

- Tumor against normal skin is a strong contrast in almost every
  population, led by the keratinocyte states; the tumor-only populations
  show up in the composition and the cluster-free maps.
- The patient pairing is a large second source of variation. As a
  grouping term it sharpens the composition test (7 cell types against 2
  unpaired, 9 with a random intercept); for the expression shifts it
  leaves the estimates unchanged and raises the smallest attainable
  p-value; as a fitted factor it spends most of the degrees of freedom.
- In the DE, the random intercept per patient finds more genes than the
  unpaired model.
- The gene programs of the shift map separate the keratinocytes from the
  immune cells and replicate on held-out samples; interferon-induced and
  antigen-processing genes rise in the tumor myeloid cells.
