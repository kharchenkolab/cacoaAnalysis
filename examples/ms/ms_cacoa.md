Multiple sclerosis: lesion against control cortex (Schirmer et al. 2019)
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
- [The batches](#the-batches)
  - [Without sample 4_D9](#without-sample-4_d9)
  - [Lesion stage](#lesion-stage)
- [Robustness](#robustness)
  - [Single samples](#single-samples)
  - [Other models](#other-models)
- [Summary](#summary)
- [Session info](#session-info)

Schirmer et al. (2019, Nature) profiled nuclei (snRNA-seq) from cortical
lesions of multiple sclerosis (MS) patients and from control cortex. As
in the Cacoa preprint: 21 samples (12 MS, 9 control) and 46,340 nuclei
in 19 populations, with the study’s condition-specific labels merged
(the study split the upper-layer excitatory neurons and the
oligodendrocytes by condition, which would alias the cell types with the
diagnosis).

What this notebook shows beyond the quick start:

- **batches nested in the diagnosis**: the capture and sequencing
  batches are the strongest structure in the data, and most of them hold
  one diagnosis only; the notebook compares the diagnosis within batches
  and with a random intercept per batch, and shows that the batch
  structure inflates one result and hides another;
- a covariate that refines the tested one (`stage`) and cannot be
  adjusted for, but can be tested as two contrasts;
- a cluster-free finding the cell types miss: a reactive tail of the
  astrocytes;
- gene programs, differential expression and its functional
  interpretation, next to the expression shifts.

``` r
library(cacoa)
```

## Initialization

`prepare_ms_inputs.R` (next to this notebook) builds the input from the
preprint’s Conos object: the raw counts, the merged annotation, the cell
graph and UMAP of the Conos alignment, a Harmony graph and UMAP of the
same cells (not used here), and the sample table (the study’s
sample-level fields with the number of nuclei and the median UMI count
per sample).

``` r
d <- readRDS(params$inputs)
str(d[c("counts", "sample.per.cell", "cell.groups", "embedding", "graph")], max.level = 1)
```

    List of 5
     $ counts         :Formal class 'dgCMatrix' [package "Matrix"] with 6 slots
     $ sample.per.cell: Factor w/ 21 levels "1_A4","1_A9",..: 1 1 1 1 1 1 1 1 1 1 ...
      ..- attr(*, "names")= chr [1:46340] "AAACCTGAGAACTCGG-1_1_A4" "AAACCTGAGAGTAAGG-1_1_A4" "AAACCTGAGCTAGCCC-1_1_A4" "AAACCTGCAACGATCT-1_1_A4" ...
     $ cell.groups    : Factor w/ 19 levels "Astrocytes","B cells",..: 16 15 15 16 1 10 15 15 16 15 ...
      ..- attr(*, "names")= chr [1:46340] "AAACCTGAGAACTCGG-1_1_A4" "AAACCTGAGAGTAAGG-1_1_A4" "AAACCTGAGCTAGCCC-1_1_A4" "AAACCTGCAACGATCT-1_1_A4" ...
     $ embedding      : num [1:46340, 1:2] 24.6 21 21.1 30.1 49 ...
      ..- attr(*, "dimnames")=List of 2
     $ graph          :Formal class 'dgCMatrix' [package "Matrix"] with 6 slots

``` r
d$sample.meta
```

               diagnosis                stage age    sex         region Capbatch
    1_A4              MS Acute/Chronic active  35 female motor-premotor     CAP1
    1_A9              MS     Chronic inactive  55   male       temporal     CAP3
    2_B4         Control              Control  82   male motor-premotor     CAP1
    2_B9              MS     Chronic inactive  53   male       parietal     CAP3
    25G_P3C1     Control              Control  35   male       parietal     CAP5
    3_C4              MS Acute/Chronic active  50 female motor-premotor     CAP1
    371G_A3D3         MS Acute/Chronic active  40   male     prefrontal     CAP5
    4_A5         Control              Control  61 female     prefrontal     CAP1
    4_D9              MS     Chronic inactive  48 female       parietal     CAP3
    5_B5              MS Acute/Chronic active  51 female       temporal     CAP1
    5546_BA9     Control              Control  34 female     prefrontal     CAP7
    5609_BA9     Control              Control  54 female     prefrontal     CAP7
    5787_BA9     Control              Control  39   male     prefrontal     CAP7
    5981_BA9     Control              Control  44 female     prefrontal     CAP7
    6_C5         Control              Control  64   male motor-premotor     CAP1
    7_D5              MS Acute/Chronic active  42 female       temporal     CAP2
    7_G10             MS Acute/Chronic active  34 female       parietal     CAP4
    8_E5         Control              Control  68   male     prefrontal     CAP2
    8_H10             MS Acute/Chronic active  40   male     prefrontal     CAP4
    MS200_A303        MS     Chronic inactive  44 female     prefrontal     CAP6
    MS377_A2D2        MS Acute/Chronic active  50 female     prefrontal     CAP6
               Seqbatch RIN PMI n.cells median.umi
    1_A4           SEQ1 7.0   9    2905     1707.0
    1_A9           SEQ2 7.1  16    3362     1889.0
    2_B4           SEQ1 8.5  21    2644     1710.5
    2_B9           SEQ2 7.0  13    1647     3199.0
    25G_P3C1       SEQ3 6.8  22    2487     4510.0
    3_C4           SEQ1 8.9  22    2175     1835.0
    371G_A3D3      SEQ3 7.9  27    3178     2600.0
    4_A5           SEQ1 7.3  15    1174     2211.5
    4_D9           SEQ2 9.1  21     554     1650.0
    5_B5           SEQ1 9.0  10    2200     1962.5
    5546_BA9       SEQ5 8.3  27    1795     4639.0
    5609_BA9       SEQ5 8.5   6     363     3196.0
    5787_BA9       SEQ5 7.9  16    1247     5097.0
    5981_BA9       SEQ5 7.8  19    1355     4358.0
    6_C5           SEQ1 7.5  18    2892     2174.0
    7_D5           SEQ1 8.7  11    3171     2219.0
    7_G10          SEQ2 8.9  12    3133     2092.0
    8_E5           SEQ1 8.5  30    2728     3809.0
    8_H10          SEQ2 7.6  27    2660     1889.0
    MS200_A303     SEQ4 9.0  20    3524     2696.0
    MS377_A2D2     SEQ4 8.9  22    1146     2050.5

`stage` refines the diagnosis (control, acute or chronic active lesion,
chronic inactive lesion). `Capbatch` and `Seqbatch` are the capture and
sequencing batches; every sequencing batch is a union of capture
batches.

``` r
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = d$embedding, graph = d$graph, n.cores = params$n.cores, verbose = FALSE)
cao$setOptions(n.permutations = params$n.permutations, seed = 1)
```

``` r
cao$plotEmbedding(color.by = c("cell.groups", "diagnosis"), size = 0.2, alpha = 0.2, font.size = c(2, 3))
```

![](ms_cacoa_files/figure-gfm/embedding-1.png)<!-- -->

Oligodendrocytes (OL) and the upper-layer excitatory neurons (EN-L2-3)
are the largest populations. MS and control nuclei mix within most cell
types but occupy different parts of the OL and EN-L2-3 clouds, which is
why the study split them by condition.

## The model

### The design

The design check works on the sample table alone: the associations
between the covariates, the balance of each covariate over the two arms,
and the problems a model that adjusts for them would have.

``` r
print(cao$checkDesign(test = "diagnosis"))
```

    Design check: 21 samples, 11 covariates, test variable 'diagnosis'
      association with 'diagnosis': stage 0.97, median.umi 0.63, Seqbatch 0.57, Capbatch 0.47, age 0.34, n.cells 0.33, RIN 0.24, region 0.21, PMI 0.14, sex 0.00
      Error (1):
        - 'diagnosis' is fully determined by 'stage' (each stage contains one diagnosis): the diagnosis effect cannot be separated from stage -> do not adjust for 'stage', or test it instead
      Warning (7):
        - 'stage' is strongly associated with 'diagnosis' (0.97): adjusting for it estimates the diagnosis effect not explained by stage -> consider reporting both models (cao$checkSensitivity())
        - 4 of 9 'Control' samples have 'age' above the range of 'MS' (34-55): adjusted for 'age', the diagnosis effect there rests on a fitted trend of 'age' beyond the values observed in 'MS' -> compare with the samples in the common range of 'age' (cao$excludeSamples())
        - 'Seqbatch' is strongly associated with 'diagnosis' (0.57): adjusting for it estimates the diagnosis effect not explained by Seqbatch -> consider reporting both models (cao$checkSensitivity())
        - 7 of 12 'MS' samples have 'RIN' above the range of 'Control' (6.8-8.5): adjusted for 'RIN', the diagnosis effect there rests on a fitted trend of 'RIN' beyond the values observed in 'Control' -> compare with the samples in the common range of 'RIN' (cao$excludeSamples())
        - 6 of 12 'MS' samples have 'n.cells' above the range of 'Control' (363-2890): adjusted for 'n.cells', the diagnosis effect there rests on a fitted trend of 'n.cells' beyond the values observed in 'Control' -> compare with the samples in the common range of 'n.cells' (cao$excludeSamples())
        - 5 of 9 'Control' samples have 'median.umi' above the range of 'MS' (1650-3200): adjusted for 'median.umi', the diagnosis effect there rests on a fitted trend of 'median.umi' beyond the values observed in 'MS' -> compare with the samples in the common range of 'median.umi' (cao$excludeSamples())
        - 'median.umi' is strongly associated with 'diagnosis' (0.63): adjusting for it estimates the diagnosis effect not explained by median.umi -> consider reporting both models (cao$checkSensitivity())
      Note (35):
        - 'stage' and 'age' are associated (0.40) -> adjusting for both estimates each one's unique contribution only
        - 'age' and 'region' are associated (0.40) -> adjusting for both estimates each one's unique contribution only
        - 'stage' and 'Capbatch' are associated (0.59) -> adjusting for both estimates each one's unique contribution only
        - 'age' and 'Capbatch' are associated (0.63) -> adjusting for both estimates each one's unique contribution only
        - 'region' and 'Capbatch' are associated (0.42) -> adjusting for both estimates each one's unique contribution only
        - 'stage' and 'Seqbatch' are associated (0.45) -> adjusting for both estimates each one's unique contribution only
        - 'age' and 'Seqbatch' are associated (0.55) -> adjusting for both estimates each one's unique contribution only
        - 'region' and 'Seqbatch' are associated (0.41) -> adjusting for both estimates each one's unique contribution only
        - 'Capbatch' and 'Seqbatch' are associated (0.94) -> adjusting for both estimates each one's unique contribution only
        - 'sex' and 'RIN' are associated (0.53) -> adjusting for both estimates each one's unique contribution only
        - 'Capbatch' and 'RIN' are associated (0.54) -> adjusting for both estimates each one's unique contribution only
        - 'Seqbatch' and 'RIN' are associated (0.48) -> adjusting for both estimates each one's unique contribution only
        - 'sex' and 'PMI' are associated (0.38) -> adjusting for both estimates each one's unique contribution only
        - 'region' and 'PMI' are associated (0.46) -> adjusting for both estimates each one's unique contribution only
        - 'Capbatch' and 'PMI' are associated (0.42) -> adjusting for both estimates each one's unique contribution only
        - 'Seqbatch' and 'PMI' are associated (0.36) -> adjusting for both estimates each one's unique contribution only
        - 'stage' and 'n.cells' are associated (0.35) -> adjusting for both estimates each one's unique contribution only
        - 'sex' and 'n.cells' are associated (0.31) -> adjusting for both estimates each one's unique contribution only
        - 'region' and 'n.cells' are associated (0.43) -> adjusting for both estimates each one's unique contribution only
        - 'Capbatch' and 'n.cells' are associated (0.65) -> adjusting for both estimates each one's unique contribution only
        - 'Seqbatch' and 'n.cells' are associated (0.56) -> adjusting for both estimates each one's unique contribution only
        - 'stage' and 'median.umi' are associated (0.64) -> adjusting for both estimates each one's unique contribution only
        - 'region' and 'median.umi' are associated (0.55) -> adjusting for both estimates each one's unique contribution only
        - 'Capbatch' and 'median.umi' are associated (0.85) -> adjusting for both estimates each one's unique contribution only
        - 'Seqbatch' and 'median.umi' are associated (0.80) -> adjusting for both estimates each one's unique contribution only
        - 'age' differs between the levels of 'diagnosis' (association 0.34) -> adjust for 'age' and compare with the unadjusted result (cao$checkSensitivity())
        - 1 cell(s) of diagnosis x region hold a single sample -> estimates in those cells rest on one sample
        - 1 empty cell(s) in diagnosis x region -> the design is unbalanced; a marginal contrast cannot average over empty cells
        - 4 cell(s) of diagnosis x Capbatch hold a single sample -> estimates in those cells rest on one sample
        - 4 empty cell(s) in diagnosis x Capbatch -> the design is unbalanced; a marginal contrast cannot average over empty cells
        - 'Capbatch' differs between the levels of 'diagnosis' (association 0.47) -> adjust for 'Capbatch' and compare with the unadjusted result (cao$checkSensitivity())
        - 2 cell(s) of diagnosis x Seqbatch hold a single sample -> estimates in those cells rest on one sample
        - 3 empty cell(s) in diagnosis x Seqbatch -> the design is unbalanced; a marginal contrast cannot average over empty cells
        - 2 of 9 'Control' samples have 'PMI' outside the range of 'MS' (9-27): adjusted for 'PMI', the diagnosis effect there rests on a fitted trend of 'PMI' beyond the values observed in 'MS' -> compare with the samples in the common range of 'PMI' (cao$excludeSamples())
        - 'n.cells' differs between the levels of 'diagnosis' (association 0.33) -> adjust for 'n.cells' and compare with the unadjusted result (cao$checkSensitivity())

``` r
cao$plotDesign("associations")
```

![](ms_cacoa_files/figure-gfm/plot-design-assoc-1.png)<!-- -->

``` r
cao$plotDesign("balance")
```

![](ms_cacoa_files/figure-gfm/plot-design-balance-1.png)<!-- -->

The batches are the problem: capture batch CAP7 (sequencing batch SEQ5)
holds controls only, CAP3, CAP4 and CAP6 (SEQ2, SEQ4) MS samples only,
and only CAP1, CAP2 and CAP5 hold both arms (association with the
diagnosis 0.57 for the sequencing batch, 0.47 for the capture batch).
`stage` is the diagnosis refined (the check reports it as an error to
adjust for), and the median UMI count differs between the arms (0.63)
because it follows the batches (0.80-0.85). The controls are older on
average (4 of 9 above every MS sample) and more often from the
prefrontal cortex; sex, RNA integrity (RIN) and post-mortem interval
(PMI) are only weakly associated with the diagnosis, although 7 of the
12 MS samples have a higher RIN than any control.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample
expression distances of every cell type, alone (marginal) and adjusted
for the other screened covariates (partial).

``` r
print(cao$screenCovariates(covariates = c("diagnosis", "Capbatch", "Seqbatch", "region", "age", "sex", "RIN", "PMI", "n.cells", "median.umi")))
```

    Covariate screen: 10 covariates x 15 cell types, marginal + partial mode, permutation p-values (999 permutations)
      not screened (fewer than 6 samples): Phagocytes, Stromal cells
      partial mode fell back to marginal in 15 of 15 cell types (too few residual degrees of freedom for the full covariate set)
    Associated with expression in >= 3 cell types (partial, FDR 5%): Seqbatch (13 types, global p 0.001), Capbatch (11 types, global p 0.001), region (3 types, global p 0.056)
    Strongly tied to 'diagnosis' (possible over-adjustment): Seqbatch (0.57), median.umi (0.63)
    all cell types (marginal, partial fell back, FDR 5%): Capbatch (adj. R2 0.18), Seqbatch (adj. R2 0.17)
    composition (marginal, partial fell back, FDR 5%): Capbatch (adj. R2 0.43), Seqbatch (adj. R2 0.42), median.umi (adj. R2 0.17), diagnosis (adj. R2 0.15), region (adj. R2 0.14), n.cells (adj. R2 0.08)
    Suggested model: ~diagnosis + Capbatch + region   (not applied; see cao$setModel())

``` r
cao$plotCovariateScreen()
```

![](ms_cacoa_files/figure-gfm/plot-screen-1.png)<!-- -->

``` r
cao$plotCovariateSummary(mode = "marginal")
```

![](ms_cacoa_files/figure-gfm/plot-screen-summary-1.png)<!-- -->

The batches dominate: the capture and the sequencing batch are
associated with expression in 11 and 13 of the 15 screened cell types
and explain about 15 % of the between-sample variation in the median
cell type. The diagnosis passes in the oligodendrocytes and in the
composition column only (global p 0.049), the region in three cell types
and the composition; age, sex, RIN and PMI in none. With 21 samples and
ten covariates, several of them with many levels, the partial mode has
too few residual degrees of freedom and falls back to the marginal test
everywhere (the subtitle says so).

The variance partition splits the between-sample variation of each cell
type into the part only the diagnosis, only the capture batch or only
the age explains, and the shared part:

``` r
cao$plotVariancePartition(c("diagnosis", "Capbatch", "age"))
```

![](ms_cacoa_files/figure-gfm/plot-varpart-1.png)<!-- -->

The capture batch alone explains 5-23 % of each cell type’s variation
(most in OL), the diagnosis alone at most 3 %, the age alone almost
nothing; the shared part, which neither can claim, is as large as the
diagnosis’ own.

The sample maps show the same structure without a model: the samples in
two dimensions (MDS of their distances) for one cell type, for all cell
types together, and for the composition.

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(cell.type = "EN-L2-3", color.by = "Capbatch", shape.by = "diagnosis"),
  cao$plotSampleDistances(color.by = "diagnosis", shape.by = "Seqbatch"),
  cao$plotSampleDistances(space = "composition", color.by = "diagnosis", shape.by = "Seqbatch"),
  ncol = 3)
```

![](ms_cacoa_files/figure-gfm/plot-sample-maps-1.png)<!-- -->

In EN-L2-3 the capture batch explains twice as much as the diagnosis
(adj. R² 0.16 against 0.08). Over all cell types the sequencing batch
explains 0.17 against the diagnosis’ 0.04: the SEQ5 controls and the
SEQ2/SEQ4 MS samples share the left half of the map, the SEQ1 samples
the right. The composition follows the sequencing batch even more
closely (0.42; diagnosis 0.15).

Metadata separation asks the same question of every column of the sample
table at once, on the distances combined over all cell types (the
covariate screen’s “all cell types” row, each column alone):

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

![](ms_cacoa_files/figure-gfm/metadata-separation-1.png)<!-- -->

Only the two batches separate the samples significantly (adj. R² about
0.18); the stage, the region and the diagnosis follow at 0.04-0.06.

### Setting the model

The model contains the diagnosis only; the reference level is `Control`.
The batches are compared with it in a section of their own below, and
the other covariates in the robustness section.

``` r
cao$setModel(~ diagnosis, test = "diagnosis")
cao$model
```

    Model: ~diagnosis      dispersion: ~diagnosis
    Test: diagnosis: MS vs Control  (reference 'Control': matched a control-like name; to change: test = "diagnosis: Control vs MS")
           unadjusted; permutations: block (293,930 distinct); 21 of 21 samples can change their value; smallest p-value 0.001
           shift > 0: MS samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 21 used.   Issues: none

## Composition

### Cluster-based

The loadings of the cell-type proportions, relative to a reference set
of cell types that do not change among themselves:

``` r
cao$estimateComposition()
cao$plotComposition()
```

![](ms_cacoa_files/figure-gfm/composition-1.png)<!-- -->

The composition shows the lesion biology the study reports: the
excitatory neurons of layers 2-6 (EN-L2-3, EN-L4, EN-L5-6, EN-MIX) and
the PV, SV2C and VIP interneurons are depleted in MS (adjusted p
0.004-0.024; IN-SST 0.074), and the microglia, phagocytes, stromal cells
and T cells are enriched (0.004-0.024). The reference set is the seven
glial and vascular populations whose proportions do not change relative
to each other (OL, astrocytes, OPC, EN-PYR, `Glia-MIX`, endothelial and
B cells).

The contrast tree explains the change with as few balances as possible
(each node compares the geometric-mean proportions of its two sides
between the conditions), and the predicted proportions at the two
conditions do not depend on a reference:

``` r
cao$plotContrastTree()
```

![](ms_cacoa_files/figure-gfm/contrast-tree-1.png)<!-- -->

``` r
cao$plotCodaCellTypes(value = "predicted")
```

![](ms_cacoa_files/figure-gfm/predicted-proportions-1.png)<!-- -->

The root balance of the tree sets the neurons and the OPCs against the
other populations (log2 ratio 2.6, 65 % of the shift); below it the
immune populations against the other glia (1.9, 18 %) and the microglia
against the T, stromal and phagocytic cells (2.2, 7 %): three balances
explain 90 % of the change. In predicted proportions, EN-L2-3 and EN-L4
go from about 22 % and 12 % of the nuclei in controls to 6 % and 3.5 %
in MS, the oligodendrocytes from 9 % to 30 %, the microglia from 0.2 %
to 4.5 %.

The samples’ own proportions of the cell types that change most, with
the fitted proportion of each condition:

``` r
cao$plotCompositionSamples(n.top = 12)
```

![](ms_cacoa_files/figure-gfm/composition-samples-1.png)<!-- -->

The changes are carried by most samples of each arm. One MS sample
stands out: `4_D9` has no EN-L2-3 or EN-L4 nuclei (open circles at the
pseudocount) and the largest IN-SST share of all samples; the
composition without it is fitted below.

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

![](ms_cacoa_files/figure-gfm/density-1.png)<!-- -->

The map agrees with the composition and locates it: the upper-layer
excitatory neurons lose density (most of EN-L2-3 and EN-L4 is called),
the microglia and phagocytes gain it, and so does a tail at one end of
the astrocytes, while the rest of the astrocytes and the
oligodendrocytes gain only mildly. The interneurons are mildly depleted
but not called.

#### The reactive astrocytes

The preprint’s cluster-free figure singled out a tail of the astrocytes,
denser in MS and invisible at the level of the cell type: a
sub-population expressing GFAP, CD44 and TNC, markers of reactive
astrocytes. The density change on the astrocyte region of the embedding,
next to the markers (log expression):

``` r
ast <- names(cao$cell.groups)[cao$cell.groups == "Astrocytes"]
lims <- apply(cao$embedding[ast, ], 2, quantile, c(0.002, 0.998))
zoom <- list(ggplot2::xlim(lims[, 1]), ggplot2::ylim(lims[, 2]))
expr <- cao$getJointCountMatrix(raw = FALSE)
gg <- c(list(cao$plotDensityMap(panels = "effect", build.panel = FALSE, cell.groups = NULL)[[1]] + zoom),
        lapply(c("GFAP", "CD44", "TNC"), function(g) {
          v <- log1p(expr[, g] * 1e4); v <- pmin(v, quantile(v[ast], 0.99))   # log expression, capped at the astrocytes' 99th percentile
          cao$plotEmbedding(colors = v, title = g, size = 0.3, legend.title = "log expr.") + zoom
        }))
cowplot::plot_grid(plotlist = gg, ncol = 2)
```

![](ms_cacoa_files/figure-gfm/astro-tail-1.png)<!-- -->

The called tail is where GFAP, CD44 and TNC are expressed most: a
reactive state that the astrocytes as a whole do not show (the per-type
test of the astrocytes, below, is not significant).

## Expression shifts

### Cluster-based

For each cell type, the size of the shift comes from the distances
between the samples’ pseudobulk profiles (the normalized shift, with the
noise band of the relabelings and a jackknife interval); its
significance comes from gsd, which sums the per-gene changes against a
sampling-noise model. The margin counts the genes changed at a
gene-level FDR of 10 %.

``` r
print(cao$estimateExpressionShifts())
```

    Expression shifts: diagnosis: MS vs Control; unadjusted; 999 block permutations (smallest p 0.001-0.012); statistic gsd
       celltype  n n.mag shift padj.shift   var padj.var total padj.total
         EN-PYR 16    12  0.20      0.082  0.36    0.091  0.37      0.030
        EN-L2-3 20    20  0.18      0.051  0.08    0.460  0.21      0.045
             OL 21    20  0.15      0.051  0.24    0.091  0.25      0.030
          EN-L4 20    20  0.13      0.057  0.07    0.610  0.16      0.073
      Microglia 15    14  0.10      0.051  0.31    0.460  0.24      0.420
         IN-VIP 21    21  0.10      0.051  0.05    0.610  0.12      0.054
        EN-L5-6 20    20  0.09      0.054  0.04    0.610  0.11      0.073
     Astrocytes 21    21  0.08      0.054  0.08    0.610  0.11      0.054
         EN-MIX 21    20  0.07      0.051  0.08    0.460  0.10      0.073
       Glia-MIX 15     9  0.05      0.320  0.22    0.610  0.14      0.420
        IN-SV2C 21    21  0.05      0.220  0.01    0.850  0.05      0.110
          IN-PV 21    21  0.04      0.240  0.04    0.620  0.06      0.170
            OPC 21    21  0.04      0.054  0.06    0.610  0.06      0.097
         IN-SST 21    21  0.01      0.200  0.01    0.850  0.02      0.640
     Endo cells 11    10 -0.02      0.200 -0.03    0.850 -0.03      0.800
      0 of 15 cell types with a significant shift (BH 5%); global p: shift 0.044, var 0.067, total 0.029
      not tested: Phagocytes, Stromal cells, B cells, T cells
      (normalized effects; full tables in $results and $wide)

``` r
cao$plotExpressionShifts()
```

![](ms_cacoa_files/figure-gfm/plot-shifts-1.png)<!-- -->

No cell type passes 5 % here: EN-L2-3, OL, the microglia, IN-VIP and
EN-MIX sit at an adjusted p of 0.051, EN-L5-6, the astrocytes and OPC at
0.054, EN-L4 at 0.057. The shifts are small (at most 0.20, in EN-PYR,
then EN-L2-3 0.18 and OL 0.15), and the jackknife intervals of only
EN-PYR and OL exclude zero. The changed genes are concentrated in
EN-L2-3 (357 at a gene-level FDR of 10 %), OL (261), EN-L4 (194) and
IN-VIP (182). The section on the batches shows why the test misses by so
little.

The genes behind the shifts: the top genes of the gene-level test in six
cell types (by default the plot takes the significant ones, and none
passes 5 % here), dots for the genes changed at a gene-level FDR of 10 %
(size \|z\|, color the log2 fold change):

``` r
cao$plotExpressionShiftGenes(cell.types = c("EN-L2-3", "EN-L4", "IN-VIP", "OL", "Astrocytes", "Microglia"))
```

![](ms_cacoa_files/figure-gfm/shift-genes-1.png)<!-- -->

The heat-shock genes (`HSP90AA1`, `HSPA8`, `HSP90AB3P`) and ribosomal
genes are up in the neurons and the oligodendrocytes; the astrocytes
raise `AQP4` and `VCAN`, the microglia `MYO1E`.

The dispersion change (`effect = "var"`: the log2 ratio of the
within-condition spread, at equal cell numbers) asks whether one
condition is more heterogeneous:

``` r
cao$plotExpressionShifts(effect = "var")
```

![](ms_cacoa_files/figure-gfm/plot-var-1.png)<!-- -->

The MS samples tend to be more heterogeneous, but no dispersion change
is significant (EN-PYR and OL come closest, 0.09).

One cell type in detail: the samples on the first two MDS axes of its
distances, and each sample’s distance to its condition’s center.

``` r
cao$plotShiftDetail("EN-L2-3")
```

![](ms_cacoa_files/figure-gfm/plot-shift-detail-1.png)<!-- -->

In EN-L2-3 the pairs across the arms are farther apart than the pairs
within them, but the control arm is itself spread: the control
`5546_BA9` (capture batch CAP7) has the highest dispersion of all
samples.

### Cluster-free

The expression-shift map tests every neighborhood with the same per-gene
statistic: the shift magnitude, its z-score against the pooled null and
the adjusted z-score. `keep.genes = TRUE` keeps the per-gene evidence of
the map, for the gene programs below.

``` r
cao$estimateShiftMap(keep.genes = TRUE)
cao$plotShiftMap(font.size = c(2, 3))
```

![](ms_cacoa_files/figure-gfm/shift-map-1.png)<!-- -->

In the map the expression difference is diffuse: almost every region is
shifted, the microglia, the endothelial cells and parts of the
oligodendrocytes and of EN-L5-6 most. A diffuse component of this kind
is what a donor-level difference aligned with the diagnosis produces,
and the batches are such a difference here.

Per cell type, both maps are summarized by an exact group-level
permutation test of the type’s mean statistic (labels: the share of the
type’s cells called at FDR 5 %):

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

![](ms_cacoa_files/figure-gfm/map-summary-1.png)<!-- -->

The density summary calls nine types: the phagocytes, microglia, T, B
and endothelial cells up, EN-L2-3, EN-MIX, EN-L5-6 and EN-L4 down (54-91
% of their cells). The astrocytes are not significant as a type (21 % of
their cells, the tail). The expression-shift summary calls 16 of the 19
types; only IN-PV, IN-SST and EN-PYR are not.

#### Gene programs

Which genes change together, and where: the genes changed in the shift
map, clustered into programs by the correlation of their changes over
the cells. Each program has a score per cell (where it changes) and
member genes; programs are found and described on the same data, so they
are descriptive. The 1,000 genes changed in the most cells are clustered
(`n.top.genes`).

``` r
cao$estimateGenePrograms(source = "shift.map", n.top.genes = 1000)
```

``` r
cao$plotGeneProgramScores()
```

![](ms_cacoa_files/figure-gfm/gene-program-scores-1.png)<!-- -->

``` r
cao$plotGeneProgramGenes(program.id = 1)
```

![](ms_cacoa_files/figure-gfm/gene-program-genes-1.png)<!-- -->

The 15 programs hold 45-104 genes each. Most are up in MS (red) and
differ in where: program 1 covers the neurons and the oligodendrocytes,
program 3 the OPCs and the interneurons, program 12 is down in the
neurons and the OPCs. The genes most similar to program 1 are the
heat-shock genes (`HSPH1`, `HSPA1A`) and neuronal stress genes (`UCHL1`,
`BEX1`, `PEA15`): the neuronal stress response Schirmer et al. describe.

To test programs, the split-sample test finds them on a random half of
the samples and tests each one on the other half, by the shift map on
its genes alone:

``` r
split <- cao$testGeneProgramsSplit(n.programs = 8)
split$summary
```

      program n.genes n.cells.tested    called median.z group.p.min
    1       1     147          17582 0.8367649 2.159020       0.006
    2       2     173          17582 0.1846206 1.650958       0.014
    3       3     158          17582 0.0000000 1.684792       0.018
    4       4      97          17582 0.4746331 1.796386       0.008
    5       5     111          17582 0.0000000 1.177606       0.029
    6       6      96          17582 0.7137982 1.962224       0.006
    7       7      91          17582 0.7134569 1.876367       0.006
    8       8     127          17582 0.8243658 2.321408       0.006

Six of the eight programs found on one half of the samples are called
again on the other half (in 18-84 % of the tested cells, group p
0.006-0.014); two (programs 3 and 5) are not called in any cell of the
test half, although their group tests give p 0.018-0.029.

## Differential expression and its function

Differential expression asks which genes change, so that the change can
be interpreted; it is not a measure of how much a cell type changed. Its
counts follow the statistical power (the number of samples and cells),
which is why the shift plot above shows them only as a margin.
Pseudobulk limma-voom on the same model; positive fold changes are
higher in MS:

``` r
cao$estimateDEPerCellType(test = "limma-voom")
head(cao$test.results$de[["EN-L2-3"]]$res[, c("Gene", "log2FoldChange", "pvalue", "padj", "CellFrac")], 10)
```

                     Gene log2FoldChange       pvalue        padj   CellFrac
    COL11A1       COL11A1     -1.4004224 9.086041e-07 0.008456097 0.30380389
    STXBP5-AS1 STXBP5-AS1     -1.1688827 1.275814e-06 0.008456097 0.62333052
    APOD             APOD      1.6942958 2.081252e-06 0.008823984 0.10600169
    PTPN14         PTPN14     -0.8375936 3.694377e-06 0.008823984 0.27404903
    MOB3B           MOB3B     -0.8615749 3.886500e-06 0.008823984 0.43736264
    MIR3976HG   MIR3976HG     -1.8237598 3.993958e-06 0.008823984 0.16415892
    HDAC9           HDAC9     -0.7267438 5.194802e-06 0.009837471 0.89771767
    AC026167.1 AC026167.1     -1.1647915 8.163013e-06 0.013526113 0.08385461
    PTCHD4         PTCHD4     -1.3589114 1.196403e-05 0.017565748 0.21927303
    LINC01202   LINC01202     -1.5849975 1.325117e-05 0.017565748 0.19306847

``` r
cao$plotDECounts()
```

![](ms_cacoa_files/figure-gfm/plot-de-counts-1.png)<!-- -->

EN-L2-3 has the most DE genes (about 165 at FDR 5 %), then IN-VIP and
OL; EN-L4, with the fourth-largest shift and 194 genes changed by the
gene-level test, has none. The counts follow the power of each test, not
the size of the change.

``` r
cao$plotVolcano(cell.types = "EN-L2-3")
```

![](ms_cacoa_files/figure-gfm/plot-volcano-1.png)<!-- -->

Most of the top genes are lower in MS; among the higher ones `APOD` and
`PLP1`, an oligodendrocyte transcript whose higher level in MS neuronal
nuclei is a reminder that ambient RNA from the demyelinating lesion
enters the neuronal profiles.

Gene-set enrichment (GSEA over the GO biological processes) ranks the
genes of each cell type by their signed DE z-score. The collapsed plots
group the enriched terms into clusters named by their most frequent
words, one column per cell type, separately for the terms up and down in
MS:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative", "pathway"))
```

![](ms_cacoa_files/figure-gfm/plot-gsea-up-1.png)<!-- -->

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative", "pathway"))
```

![](ms_cacoa_files/figure-gfm/plot-gsea-down-1.png)<!-- -->

``` r
cao$plotEnrichment(cell.type = "EN-L2-3", name = "GSEA", genes = "up", n = 15)
```

![](ms_cacoa_files/figure-gfm/plot-gsea-enl23-1.png)<!-- -->

Up in MS, in nearly every neuronal and glial type: cytoplasmic
translation and ribosome biogenesis, oxidative phosphorylation and the
electron transport chain; in EN-L2-3 also protein folding (the
heat-shock genes above). Down, mostly in the excitatory neurons and
IN-VIP: ion transport, synaptic signaling, axon guidance and
extracellular-matrix organization, the synaptic-loss side of the same
picture.

## The batches

Two of the five sequencing batches hold MS samples only (SEQ2, SEQ4) and
one controls only (SEQ5):

``` r
table(d$sample.meta$diagnosis, d$sample.meta$Seqbatch)
```

             
              SEQ1 SEQ2 SEQ3 SEQ4 SEQ5
      Control    4    0    1    0    4
      MS         4    5    1    2    0

A comparison over all samples therefore mixes batch differences into the
MS effect. Two models restrict it. With the grouping term
`(1 | Seqbatch)` the diagnosis is relabeled only within batches, so the
samples of single-diagnosis batches keep their label in every
relabeling; with `random.baseline = TRUE` the composition model fits a
random intercept per batch instead, and keeps every sample’s
information.

``` r
cao$setModel(~ diagnosis + (1 | Seqbatch), test = "diagnosis")
print(cao$estimateExpressionShifts(name = "shifts.batch"))
```

    Expression shifts: diagnosis: MS vs Control; unadjusted; 280 block permutations (smallest p 0.0036-0.1; 2 cell types with no relabeling); statistic gsd
       celltype  n n.mag shift padj.shift  var padj.var total padj.total
         EN-PYR 16    12  0.20      0.170   NA       NA    NA         NA
        EN-L2-3 20    20  0.18      0.025 0.08     0.40  0.21      0.012
             OL 21    20  0.15      0.033 0.24     0.40  0.25      0.013
          EN-L4 20    20  0.13      0.025 0.07     0.43  0.16      0.012
      Microglia 15    14  0.10      0.050 0.31     0.43  0.24      0.540
         IN-VIP 21    21  0.10      0.025 0.05     0.48  0.12      0.013
        EN-L5-6 20    20  0.09      0.029 0.04     0.40  0.11      0.012
     Astrocytes 21    21  0.08      0.083 0.08     0.40  0.11      0.130
         EN-MIX 21    20  0.07      0.025 0.08     0.40  0.10      0.012
       Glia-MIX 15     9  0.05      0.460 0.22     0.90  0.14      0.600
        IN-SV2C 21    21  0.05      0.083 0.01     0.85  0.05      0.031
          IN-PV 21    21  0.04      0.029 0.04     0.43  0.06      0.023
            OPC 21    21  0.04      0.029 0.06     0.40  0.06      0.013
         IN-SST 21    21  0.01      0.033 0.01     0.83  0.02      0.540
     Endo cells NA    10 -0.02      1.000   NA       NA    NA         NA
      10 of 15 cell types with a significant shift (BH 5%); global p: shift 0.05, var 0.236, total 0.00714
      not tested: Phagocytes, Stromal cells, B cells, T cells
      (normalized effects; full tables in $results and $wide)

``` r
cao$estimateComposition(name = "coda.batch")
cao$estimateComposition(random.baseline = TRUE, name = "coda.batch.random")
cao$setModel(~ diagnosis, test = "diagnosis", verbose = FALSE)
```

The expression shifts over all samples and within batches:

``` r
cowplot::plot_grid(cao$plotExpressionShifts(), cao$plotExpressionShifts(name = "shifts.batch"),
                   labels = c("all samples", "within sequencing batches"), label_size = 12, hjust = 0, label_y = 1, scale = 0.93, ncol = 2)
```

![](ms_cacoa_files/figure-gfm/batch-shifts-1.png)<!-- -->

Within batches the same magnitudes become significant in 10 of the 15
types (EN-L2-3, OL, EN-L4, IN-VIP, EN-L5-6, EN-MIX, IN-PV, OPC, IN-SST
at adjusted p 0.025-0.033, the microglia at 0.05). The noise bands, the
shift under relabeling, are narrower within batches: relabeling across
batches moves the batch differences into the null distribution and
widens it.

The composition over all samples, within batches, and with a random
intercept per batch:

``` r
cowplot::plot_grid(cao$plotComposition(center = "none"), cao$plotComposition(name = "coda.batch", center = "none"),
                   cao$plotComposition(name = "coda.batch.random", center = "none"),
                   labels = c("all samples", "within batches", "random intercept per batch"), label_size = 12, hjust = 0, label_y = 1, scale = 0.93, ncol = 3)
```

![](ms_cacoa_files/figure-gfm/batch-composition-1.png)<!-- -->

For the composition it goes the other way: of the 11 cell types
significant over all samples, none remains within batches, and five with
a random intercept per batch (EN-L2-3, EN-L4, IN-PV, IN-SV2C and the
microglia, adjusted p 0.029-0.037).

The share of each cell type’s log-ratio variance that lies between the
batches, from the random-intercept fit:

``` r
round(cao$test.results$coda.batch.random$random$icc, 2)
```

       Astrocytes       B cells       EN-L2-3         EN-L4       EN-L5-6 
             0.32          0.00          0.00          0.00          0.00 
           EN-MIX        EN-PYR    Endo cells      Glia-MIX         IN-PV 
             0.41          0.87          0.91          0.13          0.18 
           IN-SST       IN-SV2C        IN-VIP     Microglia            OL 
             0.00          0.18          0.00          0.50          0.50 
              OPC    Phagocytes Stromal cells       T cells 
             0.59          0.09          0.06          0.24 

The between-batch share is zero for the upper-layer neurons, IN-SST and
IN-VIP (their loadings are those of the fixed-effect model) and large
for the endothelial cells, EN-PYR, OPC, OL and the microglia. The same
batch structure thus inflates one result and hides another, depending on
whether the batch differences end up in the estimate (the composition)
or in the null distribution (the expression shifts). The
random-intercept model, which keeps every sample but gives each batch
its own baseline, is the more credible composition estimate.

### Without sample 4_D9

One MS sample, `4_D9`, has no upper-layer excitatory neurons (EN-L2-3,
EN-L4) and the largest IN-SST share of all samples (see the composition
samples above). The composition without it:

``` r
cao$excludeSamples("4_D9")
cao$estimateComposition(name = "coda.no4D9")
cao$plotComposition(name = "coda.no4D9")
```

![](ms_cacoa_files/figure-gfm/composition-no-4D9-1.png)<!-- -->

``` r
cao$excludeSamples(NULL)
```

Without `4_D9` the neuronal losses become sharper, and IN-SST is
significant too (adjusted p 0.002): its non-significance above was the
effect of one sample.

### Lesion stage

`stage` splits the MS samples into acute or chronic active lesions and
chronic inactive lesions. Each stage against control, as two tests of
one model:

``` r
cao$setModel(~ stage, test = c("stage: Acute/Chronic active vs Control", "stage: Chronic inactive vs Control"))
cao$estimateExpressionShifts(name = "shifts.stage")
cowplot::plot_grid(cao$plotExpressionShifts(name = "shifts.stage", test = 1), cao$plotExpressionShifts(name = "shifts.stage", test = 2),
                   labels = c("active lesions", "chronic inactive lesions"), label_size = 12, hjust = 0, label_y = 1, scale = 0.93, ncol = 2)
```

![](ms_cacoa_files/figure-gfm/stage-shifts-1.png)<!-- -->

``` r
cao$setModel(~ diagnosis, test = "diagnosis", verbose = FALSE)
```

``` r
table(d$sample.meta$stage, d$sample.meta$Seqbatch)
```

                          
                           SEQ1 SEQ2 SEQ3 SEQ4 SEQ5
      Acute/Chronic active    4    2    1    1    0
      Chronic inactive        0    3    0    1    0
      Control                 4    0    1    0    4

The chronic inactive lesions differ from control more than the active
ones (shifts up to 0.45 in `Glia-MIX` and 0.37 in OL, against at most
0.15), but with four samples no shift is significant (OL comes closest,
0.063), and none of the active lesions either. All four chronic inactive
samples come from the MS-only batches SEQ2 and SEQ4: their comparison
with the controls is entirely a comparison between batches.

## Robustness

### Single samples

How much each sample moves each shift when it is left out (in jackknife
standard errors):

``` r
cao$plotSampleInfluence()
```

![](ms_cacoa_files/figure-gfm/plot-influence-1.png)<!-- -->

Leaving out the control `5546_BA9` raises the shift by about half a
standard error in nearly every cell type (a control that looks MS-like),
and `5981_BA9` does the same in the neurons; in the microglia, which few
controls carry, the controls `2_B4` and `25G_P3C1` move the shift most.
No single sample creates the effect, but a few set its size.

The sample distances left after the diagnosis is removed, colored by
covariates the model leaves out:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "Seqbatch", shape.by = "diagnosis"),
                   cao$plotSampleDistances(values = "residual", color.by = "region", shape.by = "diagnosis"),
                   cao$plotSampleDistances(values = "residual", color.by = "RIN", shape.by = "diagnosis"), ncol = 3)
```

![](ms_cacoa_files/figure-gfm/residual-maps-1.png)<!-- -->

Once the diagnosis is removed, the sequencing batch still explains 16 %
of the sample distances (p 0.001) and the region 7 % (p 0.018); the RNA
integrity explains nothing.

The fit diagnostics: each sample’s residual in each cell type (how far
it lies from its fitted position) and its influence (how much leaving it
out moves the estimate), for the shifts and for the composition:

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "Seqbatch")
```

![](ms_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png)<!-- -->

``` r
cao$plotFitDiagnostics("composition", color.by = "Seqbatch")
```

![](ms_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png)<!-- -->

The SEQ5 controls lie farthest from their fitted position in the
neurons, and `5546_BA9` has the largest influence on the shifts. In the
composition, `4_D9` has the three residuals beyond 3 (EN-L2-3, EN-L4,
IN-SST) and moves those loadings by more than a standard error; `8_H10`
has the fourth, in the B cells.

### Other models

The shifts refitted under alternative adjustment sets: each batch, the
region and the age.

``` r
print(cao$checkSensitivity(covariate.sets = list(current = ~ diagnosis, "plus Seqbatch" = ~ diagnosis + Seqbatch,
                                                 "plus Capbatch" = ~ diagnosis + Capbatch, "plus region" = ~ diagnosis + region,
                                                 "plus age" = ~ diagnosis + age)))
```

    Sensitivity of 'diagnosis: MS vs Control' (shift) across 5 models: current [~diagnosis]; plus Seqbatch [~diagnosis + Seqbatch]; plus Capbatch [~diagnosis + Capbatch]; plus region [~diagnosis + region]; plus age [~diagnosis + age]
      magnitude: distance model; significance: gsd (adjusted p < 0.05)
      EN-PYR     magnitude stable; significant in 1 of 3 models (only with: plus region)
      EN-L2-3    magnitude driven by sample 5546_BA9; significant in 2 of 5 models (only with: plus Seqbatch, plus region)
      OL         magnitude driven by sample 7_G10; significant in 2 of 5 models (only with: plus Seqbatch, plus region)
      EN-L4      magnitude driven by sample 5546_BA9; significant in 2 of 5 models (only with: plus Seqbatch, plus region)
      Microglia  magnitude near zero (within the relabeling band); significant in 1 of 5 models (only with: plus region)
      IN-VIP     magnitude driven by sample 5546_BA9; significant in 2 of 5 models (only with: plus Seqbatch, plus region)
      EN-L5-6    magnitude driven by sample 5546_BA9; not significant in any of 5 models
      Astrocytes magnitude driven by sample 5546_BA9; not significant in any of 5 models
      EN-MIX     magnitude near zero (within the relabeling band); significant in 1 of 5 models (only with: plus region)
      Glia-MIX   magnitude near zero (within the relabeling band); not significant in any of 5 models
      IN-SV2C    magnitude near zero (within the relabeling band); not significant in any of 5 models
      IN-PV      magnitude near zero (within the relabeling band); not significant in any of 5 models
      OPC        magnitude near zero (within the relabeling band); significant in 2 of 5 models (only with: plus Seqbatch, plus region)
      Endo cells magnitude near zero (within the relabeling band); significant in 1 of 3 models (only with: plus region)
      IN-SST     magnitude near zero (within the relabeling band); not significant in any of 5 models

``` r
cao$plotSensitivity()
```

![](ms_cacoa_files/figure-gfm/plot-sensitivity-1.png)<!-- -->

Adjusting for either batch makes the shifts larger, not smaller (EN-L2-3
from 0.18 to about 0.4, EN-L4 from 0.13 to 0.38, OL from 0.15 to
0.25-0.29), because the batch-adjusted contrast is estimated within the
mixed batches. With the sequencing batch in the model EN-L2-3, OL,
EN-L4, IN-VIP and OPC are significant; with the capture batch none (its
seven levels leave little to relabel); with the region nine types; with
the age none. The microglial shift turns slightly negative once a batch
is adjusted for, so for the microglia the batch structure, not the
diagnosis alone, may carry the difference. Six magnitude verdicts are
“driven by one sample” (the influence map above shows which samples move
them most); the other types lie within the noise band.

The same check for the composition:

``` r
print(cao$checkSensitivity(analysis = "composition", covariate.sets = list(current = ~ diagnosis, "plus Seqbatch" = ~ diagnosis + Seqbatch,
                                                                           "plus region" = ~ diagnosis + region, "plus age" = ~ diagnosis + age)))
```

    Sensitivity of 'diagnosis: MS vs Control' (loading) across 4 models: current [~diagnosis]; plus Seqbatch [~diagnosis + Seqbatch]; plus region [~diagnosis + region]; plus age [~diagnosis + age]
      magnitude: loading (log2, relative to the geometric mean); significance: permutation test (vs the geometric mean) (adjusted p < 0.05)
      Microglia     magnitude stable; significant in 3 of 4 models (not with: plus Seqbatch)
      EN-L4         magnitude driven by sample 4_D9; significant in 2 of 4 models (not with: plus Seqbatch, plus region)
      EN-L2-3       magnitude driven by sample 4_D9; significant in 3 of 4 models (not with: plus Seqbatch)
      Phagocytes    magnitude estimate changes by 64% (plus Seqbatch); significant in 3 of 4 models (not with: plus Seqbatch)
      Stromal cells magnitude stable; significant in 3 of 4 models (not with: plus Seqbatch)
      T cells       magnitude driven by sample 4_D9; significant in 2 of 4 models (not with: plus Seqbatch, plus region)
      EN-MIX        magnitude stable; significant in 3 of 4 models (not with: plus Seqbatch)
      EN-L5-6       magnitude stable; significant in 3 of 4 models (not with: plus Seqbatch)
      IN-PV         magnitude stable; significant in 3 of 4 models (not with: plus Seqbatch)
      IN-SV2C       magnitude stable; significant in 3 of 4 models (not with: plus Seqbatch)
      IN-VIP        magnitude stable; significant in 3 of 4 models (not with: plus Seqbatch)
      OL            magnitude near zero (within the relabeling band); not significant in any of 4 models
      IN-SST        magnitude driven by sample 4_D9; not significant in any of 4 models
      B cells       magnitude near zero (within the relabeling band); not significant in any of 4 models
      Endo cells    magnitude near zero (within the relabeling band); not significant in any of 4 models
      Astrocytes    magnitude near zero (within the relabeling band); not significant in any of 4 models
      EN-PYR        magnitude near zero (within the relabeling band); not significant in any of 4 models
      OPC           magnitude near zero (within the relabeling band); not significant in any of 4 models
      Glia-MIX      magnitude near zero (within the relabeling band); not significant in any of 4 models

``` r
cao$plotSensitivity(analysis = "composition")
```

![](ms_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png)<!-- -->

With the sequencing batch in the model no loading is significant, and
the immune loadings shrink (phagocytes by 64 %); the region- and
age-adjusted models keep most of the result. The neuronal and microglial
changes are stable in direction across all models.

## Summary

- MS cortex loses upper-layer excitatory neurons and PV, SV2C and VIP
  interneurons and gains microglia and other immune cells, as the study
  reports; the density map locates these changes and adds a reactive
  astrocyte tail that the cell types miss.
- In expression, the shifts are small and diffuse; over all samples no
  cell type passes 5 % (nine sit at 0.051-0.057), within sequencing
  batches ten do. The neurons and the glia up-regulate translation and
  oxidative phosphorylation, the neurons also the heat-shock genes (the
  first gene program), and down-regulate synaptic and ion-transport
  genes.
- The batches are the strongest structure in the data and are nested in
  the diagnosis, so they can be neither adjusted for cleanly nor ruled
  out: comparing within batches sharpens the expression result and
  removes the composition result, and a random intercept per batch keeps
  five composition changes. `stage` refines the diagnosis, and its
  chronic inactive arm is confounded with the batches.
- A few samples set the size of the effects: the control `5546_BA9` for
  the shifts, the MS sample `4_D9` (no upper-layer neurons) for the
  composition.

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
