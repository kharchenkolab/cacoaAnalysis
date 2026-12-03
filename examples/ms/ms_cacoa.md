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
- [Controlling for the sequencing
  batch](#controlling-for-the-sequencing-batch)
  - [Without sample 4_D9](#without-sample-4_d9)
  - [Lesion stage](#lesion-stage)
- [Robustness](#robustness)
  - [Single samples](#single-samples)
  - [Other models](#other-models)
- [Summary](#summary)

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
  one diagnosis only; we compare the test without batch control with two
  ways of controlling for the sequencing batch (permutation within
  batches, and a random intercept per batch), and show that the batch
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
graph and UMAP, and the sample table (the study’s sample-level fields,
with the number of nuclei and the median UMI count per sample).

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
cao$plotEmbedding(color.by = c("cell.groups", "diagnosis"), size = 0.2, alpha = 0.2)
```

<img src="ms_cacoa_files/figure-gfm/embedding-1.png" width="990" />

MS and control nuclei mix within most cell types but occupy different
parts of the oligodendrocytes (OL) and the upper-layer excitatory
neurons (EN-L2-3), which is why the study split these two by condition.

## The model

### The design

We first check, on the sample table alone, how the covariates relate to
the diagnosis and to each other:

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

<img src="ms_cacoa_files/figure-gfm/plot-design-assoc-1.png" width="770" />

``` r
cao$plotDesign("balance")
```

<img src="ms_cacoa_files/figure-gfm/plot-design-balance-1.png" width="990" />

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
expression distances of every cell type:

``` r
screen <- cao$screenCovariates(covariates = c("diagnosis", "Capbatch", "Seqbatch", "region", "age", "sex", "RIN", "PMI", "n.cells", "median.umi"))
```

``` r
cao$plotCovariateScreen()
```

<img src="ms_cacoa_files/figure-gfm/plot-screen-1.png" width="990" />

``` r
cao$plotCovariateSummary(mode = "marginal")
```

<img src="ms_cacoa_files/figure-gfm/plot-screen-summary-1.png" width="880" />

The batches dominate: the capture and the sequencing batch are
associated with expression in 11 and 13 of the 15 screened cell types
and explain about 15 % of the between-sample variation in the median
cell type. The diagnosis passes in the oligodendrocytes and in the
composition column only (global p 0.049), the region in three cell types
and the composition; age, sex, RIN and PMI in none. With 21 samples and
ten covariates the adjusted (partial) test has too few degrees of
freedom, so only the marginal one is shown.

The variance partition: the share of each cell type’s between-sample
variation explained only by the diagnosis, only by the capture batch,
only by age, and jointly:

``` r
cao$plotVariancePartition(c("diagnosis", "Capbatch", "age"))
```

<img src="ms_cacoa_files/figure-gfm/plot-varpart-1.png" width="990" />

The capture batch alone explains 5-23 % of each cell type’s variation
(most in OL), the diagnosis alone at most 3 %, the age alone almost
nothing; the shared part, which neither can claim, is as large as the
diagnosis’ own.

The sample maps place the samples by their expression distances (one
cell type, then all together) and by their composition:

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(cell.type = "EN-L2-3", color.by = "Capbatch", shape.by = "diagnosis"),
  cao$plotSampleDistances(color.by = "diagnosis", shape.by = "Seqbatch"),
  cao$plotSampleDistances(space = "composition", color.by = "diagnosis", shape.by = "Seqbatch"),
  ncol = 3)
```

<img src="ms_cacoa_files/figure-gfm/plot-sample-maps-1.png" width="990" />

In EN-L2-3 the capture batch explains twice as much as the diagnosis
(adj. R² 0.16 against 0.08). Over all cell types the sequencing batch
explains 0.17 against the diagnosis’ 0.04: the SEQ5 controls and the
SEQ2/SEQ4 MS samples share the left half of the map, the SEQ1 samples
the right. The composition follows the sequencing batch even more
closely (0.42; diagnosis 0.15).

Metadata separation, each column of the sample table on the distances
combined over all cell types:

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

<img src="ms_cacoa_files/figure-gfm/metadata-separation-1.png" width="770" />

Only the two batches separate the samples significantly (adj. R² about
0.18); the stage, the region and the diagnosis follow at 0.04-0.06.

### Setting the model

Here we test the effect of the *diagnosis*, with `Control` as the
reference. The batch models are compared with this one below.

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

We estimate the change in each cell type’s abundance relative to the
others:

``` r
cao$estimateComposition()
cao$plotComposition()
```

<img src="ms_cacoa_files/figure-gfm/composition-1.png" width="825" />

The composition shows the lesion biology the study reports: the
excitatory neurons of layers 2-6 (EN-L2-3, EN-L4, EN-L5-6, EN-MIX) and
the PV, SV2C and VIP interneurons are depleted in MS (adjusted p
0.004-0.024; IN-SST 0.074), and the microglia, phagocytes, stromal cells
and T cells are enriched (0.004-0.024). The reference set is the seven
glial and vascular populations whose proportions do not change relative
to each other (OL, astrocytes, OPC, EN-PYR, `Glia-MIX`, endothelial and
B cells).

The contrast tree summarizes the change with as few balances as
possible, and the predicted proportions do not depend on a reference:

``` r
cao$plotContrastTree()
```

<img src="ms_cacoa_files/figure-gfm/contrast-tree-1.png" width="990" />

``` r
cao$plotCodaCellTypes(value = "predicted")
```

<img src="ms_cacoa_files/figure-gfm/predicted-proportions-1.png" width="990" />

The root balance of the tree sets the neurons and the OPCs against the
other populations (log2 ratio 2.6, 65 % of the shift); below it the
immune populations against the other glia (1.9, 18 %) and the microglia
against the T, stromal and phagocytic cells (2.2, 7 %): three balances
explain 90 % of the change. In predicted proportions, EN-L2-3 and EN-L4
go from about 22 % and 12 % of the nuclei in controls to 6 % and 3.5 %
in MS, the oligodendrocytes from 9 % to 30 %, the microglia from 0.2 %
to 4.5 %.

The samples behind these estimates (women and men as different symbols):

``` r
cao$plotCompositionSamples(n.top = 12, shape.by = "sex")
```

<img src="ms_cacoa_files/figure-gfm/composition-samples-1.png" width="990" />

Most samples of each arm carry the changes. One MS sample stands out:
`4_D9` has no EN-L2-3 or EN-L4 nuclei (open symbols at the pseudocount)
and the largest IN-SST share; the composition without it is fitted
below.

### Cluster-free

The density map asks the composition question in diffusion neighborhoods
of the cell graph (outlined: significant regions):

``` r
cao$estimateDensityMap()
cao$plotDensityMap()
```

<img src="ms_cacoa_files/figure-gfm/density-1.png" width="990" />

The map agrees with the composition and locates it: the upper-layer
excitatory neurons lose density (most of EN-L2-3 and EN-L4 is
significant), the microglia and phagocytes gain it, and so does a tail
at one end of the astrocytes, while the rest of the astrocytes and the
oligodendrocytes gain only mildly. The interneurons are mildly depleted
but not significantly.

#### The reactive astrocytes

The preprint singled out a tail of the astrocytes, denser in MS and
invisible at the level of the cell type. We zoom in on the astrocytes
and compare the density change with the reactive-astrocyte markers GFAP,
CD44 and TNC:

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

<img src="ms_cacoa_files/figure-gfm/astro-tail-1.png" width="990" />

The significant tail is where GFAP, CD44 and TNC are expressed most: a
reactive state that the astrocytes as a whole do not show (the per-type
test of the astrocytes, below, is not significant).

## Expression shifts

### Cluster-based

We estimate how far each cell type’s expression moves between the
conditions (the normalized shift, with the range expected under
permutation of the sample labels and a jackknife interval), with its
significance from gsd; the margin counts the genes changed at a
gene-level FDR of 10 %:

``` r
cao$estimateExpressionShifts()
```

``` r
cao$plotExpressionShifts()
```

<img src="ms_cacoa_files/figure-gfm/plot-shifts-1.png" width="825" />

No cell type passes 5 % here: EN-L2-3, OL, the microglia, IN-VIP and
EN-MIX sit at an adjusted p of 0.051, EN-L5-6, the astrocytes and OPC at
0.054, EN-L4 at 0.057. The shifts are small (at most 0.20, in EN-PYR,
then EN-L2-3 0.18 and OL 0.15), and the jackknife intervals of only
EN-PYR and OL exclude zero. The changed genes are concentrated in
EN-L2-3 (357 at a gene-level FDR of 10 %), OL (261), EN-L4 (194) and
IN-VIP (182). The section on the batches shows why the test misses by so
little.

The genes behind the shifts of six cell types (none passes 5 %, so they
are named; size: \|z\|, color: log2 fold change):

``` r
cao$plotExpressionShiftGenes(cell.types = c("EN-L2-3", "EN-L4", "IN-VIP", "OL", "Astrocytes", "Microglia"))
```

<img src="ms_cacoa_files/figure-gfm/shift-genes-1.png" width="605" />

The heat-shock genes (`HSP90AA1`, `HSPA8`, `HSP90AB3P`) and ribosomal
genes are up in the neurons and the oligodendrocytes; the astrocytes
raise `AQP4` and `VCAN`, the microglia `MYO1E`.

The dispersion change asks whether the samples of one condition vary
more among themselves:

``` r
cao$plotExpressionShifts(effect = "var")
```

<img src="ms_cacoa_files/figure-gfm/plot-var-1.png" width="825" />

The MS samples tend to be more heterogeneous, but no dispersion change
is significant (EN-PYR and OL come closest, 0.09).

One cell type in detail:

``` r
cao$plotShiftDetail("EN-L2-3")
```

<img src="ms_cacoa_files/figure-gfm/plot-shift-detail-1.png" width="990" />

In EN-L2-3 the pairs across the arms are farther apart than the pairs
within them, but the control arm is itself spread: the control
`5546_BA9` (capture batch CAP7) has the highest dispersion of all
samples.

### Cluster-free

The expression-shift map tests every neighborhood with the same
statistic; `keep.genes = TRUE` keeps the per-gene evidence for the gene
programs below:

``` r
cao$estimateShiftMap(keep.genes = TRUE)
cao$plotShiftMap()
```

<img src="ms_cacoa_files/figure-gfm/shift-map-1.png" width="990" />

In the map the expression difference is diffuse: almost every region is
shifted, the microglia, the endothelial cells and parts of the
oligodendrocytes and of EN-L5-6 most. A diffuse component of this kind
is what a donor-level difference aligned with the diagnosis produces,
and the batches are such a difference here.

Per cell type, both maps are summarized by a group-level test (labels:
the share of the type’s cells significant at FDR 5 %):

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

<img src="ms_cacoa_files/figure-gfm/map-summary-1.png" width="990" />

The density summary finds nine types significant: the phagocytes,
microglia, T, B and endothelial cells up, EN-L2-3, EN-MIX, EN-L5-6 and
EN-L4 down (54-91 % of their cells). The astrocytes are not significant
as a type (21 % of their cells, the tail). The expression-shift summary
finds 16 of the 19 types significant; only IN-PV, IN-SST and EN-PYR are
not.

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
programs <- cao$estimateGenePrograms(source = "shift.map", n.top.genes = 1000)
```

``` r
cao$plotGeneProgramScores()
```

<img src="ms_cacoa_files/figure-gfm/gene-program-scores-1.png" width="990" />

Per program, its genes most correlated with the program’s score:

``` r
cao$getGenePrograms()
```

               n.genes localization
    Program 1       73        0.792
    Program 2      109        0.407
    Program 3      105        0.404
    Program 4       85        0.353
    Program 5      142        0.250
    Program 6      118        0.245
    Program 7      116        0.229
    Program 8       87        0.150
    Program 9       68        0.138
    Program 10      97        0.078
                                                               top.genes
    Program 1     GNAO1, CLDN11, LINC01411, SEC14L5, PPP2R2B, GABPB1-AS1
    Program 2                   LINC01106, CCNI, NDN, NDUFB2, CDKL5, SRI
    Program 3       LINC00407, CST3, CTD-2277K2.1, ZNF83, MAP3K12, NUCB2
    Program 4                    PTMAP5, BTG1, FTH1, IGSF10, ANKUB1, NCL
    Program 5             PTMAP2, TMEM258, COPE, SEPT7P6, PSMB4, NDUFAF3
    Program 6           APLP1, EDF1, WDR61, ATP6V1E1, GABARAPL2, FAM127A
    Program 7        PSMB6, NACA2, TCEAL8, RP11-12M9.3, TRMT10C, RPS7P10
    Program 8  RPL5P34, AC016739.2, RP11-475C16.1, RPL30, RPLP1, PLEKHA7
    Program 9              ITFG3, GLRX, RP11-262D11.2, SVIP, UFSP2, TPT1
    Program 10           TCEAL5, COX6A1P2, UBL5, COX6B1, TRMT112, ATP5G2

Program 1 is the one program lower in MS: in the oligodendrocytes, with
the myelin gene `CLDN11` (below). The others are higher in MS, again
mostly in the oligodendrocytes, each with another population: program 3
in the OPCs, program 4 in the astrocytes and the microglia (and lower in
the OPCs), programs 7 and 8 in the microglia, program 9 at one end of
the astrocytes.

The genes of program 1:

``` r
cao$plotGeneProgramGenes(program.id = 1)
```

<img src="ms_cacoa_files/figure-gfm/gene-program-genes-1.png" width="990" />

Programs found and described on the same data are descriptive. The
split-sample test finds programs on one half of the samples and tests
them on the other half:

``` r
split <- cao$testGeneProgramsSplit(n.programs = 8)
split$summary
```

      program n.genes n.cells.tested    called  median.z group.p.min
    1       1     109          24191 0.4701749 1.7185332       0.015
    2       2     105          24191 0.4402877 1.6977921       0.019
    3       3      78          24191 0.0000000 0.6122456       0.053
    4       4     115          24191 0.7345707 2.3326881       0.008
    5       5     176          24191 0.8392377 2.1648646       0.007
    6       6     144          24191 0.7263858 2.1740580       0.013
    7       7     144          24191 0.6220909 1.9312780       0.008
    8       8     129          24191 0.3840685 1.4799142       0.013

Seven of the eight programs found on one half of the samples are called
again on the other half (in 38-84 % of the tested cells, group-level
p-values 0.007-0.019); one (program 3) is not called in any cell, and
its group test gives p = 0.053.

## Differential expression and its function

Differential expression asks which genes change, so that the change can
be interpreted functionally. We run pseudobulk limma-voom on the same
model (positive: higher in MS):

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

<img src="ms_cacoa_files/figure-gfm/plot-de-counts-1.png" width="990" />

EN-L2-3 has the most DE genes (about 165 at FDR 5 %), then IN-VIP and
OL; EN-L4, with the fourth-largest shift and 194 genes changed by the
gene-level test, has none. The counts follow the power of each test, not
the size of the change.

``` r
cao$plotVolcano(cell.types = "EN-L2-3")
```

<img src="ms_cacoa_files/figure-gfm/plot-volcano-1.png" width="660" />

Most of the top genes are lower in MS; among the higher ones `APOD` and
`PLP1`, an oligodendrocyte transcript whose higher level in MS neuronal
nuclei is a reminder that ambient RNA from the demyelinating lesion
enters the neuronal profiles.

Gene-set enrichment (GSEA of the GO biological processes) ranks each
cell type’s genes by their signed DE z-score; the collapsed plots group
related terms:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative", "pathway"))
```

<img src="ms_cacoa_files/figure-gfm/plot-gsea-up-1.png" width="990" />

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative", "pathway"))
```

<img src="ms_cacoa_files/figure-gfm/plot-gsea-down-1.png" width="990" />

``` r
cao$plotEnrichment(cell.type = "EN-L2-3", name = "GSEA", genes = "up", n = 15)
```

<img src="ms_cacoa_files/figure-gfm/plot-gsea-enl23-1.png" width="990" />

Up in MS, in nearly every neuronal and glial type: cytoplasmic
translation and ribosome biogenesis, oxidative phosphorylation and the
electron transport chain; in EN-L2-3 also protein folding (the
heat-shock genes above). Down, mostly in the excitatory neurons and
IN-VIP: ion transport, synaptic signaling, axon guidance and
extracellular-matrix organization, the synaptic-loss side of the same
picture.

## Controlling for the sequencing batch

Two of the five sequencing batches hold MS samples only (SEQ2, SEQ4) and
one controls only (SEQ5):

``` r
table(d$sample.meta$diagnosis, d$sample.meta$Seqbatch)
```

             
              SEQ1 SEQ2 SEQ3 SEQ4 SEQ5
      Control    4    0    1    0    4
      MS         4    5    1    2    0

A comparison without batch control therefore mixes batch differences
into the MS effect. We control for the sequencing batch in two ways.
With the grouping term `(1 | Seqbatch)` the diagnosis labels are
permuted only within batches; with `random.baseline = TRUE` the
composition model instead fits a random intercept per batch, which keeps
the information of every sample. We refit the main analyses:

``` r
cao$setModel(~ diagnosis + (1 | Seqbatch), test = "diagnosis")
cao$estimateExpressionShifts(name = "shifts.batch")
cao$estimateComposition(name = "coda.batch")
cao$estimateComposition(random.baseline = TRUE, name = "coda.batch.random")
cao$estimateDensityMap(name = "density.batch")
cao$estimateShiftMap(name = "shift.map.batch")
cao$setModel(~ diagnosis, test = "diagnosis", verbose = FALSE)
```

The expression shifts without (left) and with (right) control for the
sequencing batch:

``` r
cao$plotExpressionShifts(name = c("expression.shifts", "shifts.batch"),
                         title = c("~ diagnosis", "~ diagnosis + (1 | Seqbatch)"))
```

<img src="ms_cacoa_files/figure-gfm/batch-shifts-1.png" width="990" />

With batch control the same magnitudes become significant in 10 of the
15 types (EN-L2-3, OL, EN-L4, IN-VIP, EN-L5-6, EN-MIX, IN-PV, OPC,
IN-SST at adjusted p 0.025-0.033, the microglia at 0.05). The null
ranges (grey) are narrower: permuting the labels across batches moves
the batch differences into the null distribution and widens it.

The composition without batch control, with permutation within batches,
and with a random intercept per batch:

``` r
cao$plotComposition(name = c("coda", "coda.batch", "coda.batch.random"),
                    title = c("~ diagnosis", "~ diagnosis + (1 | Seqbatch)", "random intercept per Seqbatch"), center = "none")
```

<img src="ms_cacoa_files/figure-gfm/batch-composition-1.png" width="990" />

For the composition it goes the other way: of the 11 cell types
significant without batch control, none remains with permutation within
batches, and five with a random intercept per batch (EN-L2-3, EN-L4,
IN-PV, IN-SV2C and the microglia, adjusted p 0.029-0.037).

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

The cluster-free maps (adjusted z-scores) without (left) and with
(right) control for the sequencing batch:

``` r
cowplot::plot_grid(cao$plotDensityMap(panels = "z.adj", titles = c(z.adj = "density: ~ diagnosis")),
                   cao$plotDensityMap(name = "density.batch", panels = "z.adj", cell.groups = NULL, titles = c(z.adj = "density: ~ diagnosis + (1 | Seqbatch)")),
                   cao$plotShiftMap(panels = "z.adj", titles = c(z.adj = "expression shift: ~ diagnosis")),
                   cao$plotShiftMap(name = "shift.map.batch", panels = "z.adj", cell.groups = NULL, titles = c(z.adj = "expression shift: ~ diagnosis + (1 | Seqbatch)")),
                   ncol = 2)
```

<img src="ms_cacoa_files/figure-gfm/batch-maps-1.png" width="990" />

With batch control the density map keeps the loss of the upper-layer
neurons and the gains of the microglia and the astrocyte tail, with
fewer significant cells; the expression-shift map becomes stronger in
nearly every population. The maps repeat the per-type result: the
batches hide expression differences and inflate composition differences.

### Without sample 4_D9

One MS sample, `4_D9`, has no upper-layer excitatory neurons and the
largest IN-SST share. The composition with (left) and without it
(right):

``` r
cao$excludeSamples("4_D9")
cao$estimateComposition(name = "coda.no4D9")
cao$excludeSamples(NULL)
cao$plotComposition(name = c("coda", "coda.no4D9"), title = c("all samples", "without 4_D9"))
```

<img src="ms_cacoa_files/figure-gfm/composition-no-4D9-1.png" width="990" />

Without `4_D9` the neuronal losses become sharper, and IN-SST is
significant too (adjusted p 0.002): its non-significance above was the
effect of one sample.

### Lesion stage

`stage` splits the MS samples into acute or chronic active lesions and
chronic inactive lesions. We test each stage against control, as two
tests of one model:

``` r
cao$setModel(~ stage, test = c("stage: Acute/Chronic active vs Control", "stage: Chronic inactive vs Control"))
cao$estimateExpressionShifts(name = "shifts.stage")
cao$plotExpressionShifts(name = c("shifts.stage", "shifts.stage"),
                         test = c(1, 2), title = c("active lesions", "chronic inactive lesions"))
```

<img src="ms_cacoa_files/figure-gfm/stage-shifts-1.png" width="990" />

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

<img src="ms_cacoa_files/figure-gfm/plot-influence-1.png" width="990" />

Leaving out the control `5546_BA9` raises the shift by about half a
standard error in nearly every cell type (a control that looks MS-like),
and `5981_BA9` does the same in the neurons; in the microglia, which few
controls carry, the controls `2_B4` and `25G_P3C1` move the shift most.
No single sample creates the effect, but a few set its size.

The sample distances that remain after the diagnosis is accounted for,
colored by covariates not in the model:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "Seqbatch", shape.by = "diagnosis"),
                   cao$plotSampleDistances(values = "residual", color.by = "region", shape.by = "diagnosis"),
                   cao$plotSampleDistances(values = "residual", color.by = "RIN", shape.by = "diagnosis"), ncol = 3)
```

<img src="ms_cacoa_files/figure-gfm/residual-maps-1.png" width="990" />

Once the diagnosis is removed, the sequencing batch still explains 16 %
of the sample distances (p 0.001) and the region 7 % (p 0.018); the RNA
integrity explains nothing.

The fit diagnostics show, for each sample and cell type, how far the
sample lies from its fitted position (left) and how much it moves the
estimate (right). Things to look for: a row that stands out in every
cell type (a sample unlike the rest of its group), rows that move
together (samples that share something the model does not include, such
as a batch), and one condition systematically further from its fit (a
more heterogeneous condition).

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "Seqbatch")
```

<img src="ms_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png" width="990" />

``` r
cao$plotFitDiagnostics("composition", color.by = "Seqbatch")
```

<img src="ms_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png" width="990" />

The SEQ5 controls lie off their fitted position in the same direction in
the neurons, a batch signature, and `5546_BA9` has the largest influence
on the shifts. In the composition, `4_D9` has the three residuals beyond
3 (EN-L2-3, EN-L4, IN-SST) and moves those loadings by more than a
standard error; `8_H10` has the fourth, in the B cells.

### Other models

We refit the shifts under alternative adjustment sets: each batch, the
region and age:

``` r
sens <- cao$checkSensitivity(covariate.sets = list(current = ~ diagnosis, "plus Seqbatch" = ~ diagnosis + Seqbatch,
                                                   "plus Capbatch" = ~ diagnosis + Capbatch, "plus region" = ~ diagnosis + region,
                                                   "plus age" = ~ diagnosis + age))
```

``` r
cao$plotSensitivity()
```

<img src="ms_cacoa_files/figure-gfm/plot-sensitivity-1.png" width="990" />

Adjusting for either batch makes the shifts larger, not smaller (EN-L2-3
from 0.18 to about 0.4, EN-L4 from 0.13 to 0.38, OL from 0.15 to
0.25-0.29), because the batch-adjusted contrast is estimated within the
mixed batches. With the sequencing batch in the model EN-L2-3, OL,
EN-L4, IN-VIP and OPC are significant; with the capture batch none (as a
fixed covariate its seven levels use six of the 21 samples’ degrees of
freedom); with the region nine types; with the age none. The microglial
shift turns slightly negative once a batch is adjusted for, so for the
microglia the batch structure, not the diagnosis alone, may carry the
difference. Six magnitude verdicts are “driven by one sample” (the
influence map above shows which samples move them most); the other types
lie within the noise band.

The same check for the composition:

``` r
csens <- cao$checkSensitivity(analysis = "composition", covariate.sets = list(current = ~ diagnosis, "plus Seqbatch" = ~ diagnosis + Seqbatch,
                                                                              "plus region" = ~ diagnosis + region, "plus age" = ~ diagnosis + age))
```

``` r
cao$plotSensitivity(analysis = "composition")
```

<img src="ms_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png" width="990" />

With the sequencing batch in the model no loading is significant, and
the immune loadings shrink (phagocytes by 64 %); the region- and
age-adjusted models keep most of the result. The neuronal and microglial
changes are stable in direction across all models.

## Summary

- MS cortex loses upper-layer excitatory neurons and PV, SV2C and VIP
  interneurons and gains microglia and other immune cells, as the study
  reports; the density map locates these changes and adds a reactive
  astrocyte tail that the cell types miss.
- In expression, the shifts are small and diffuse; without batch control
  no cell type passes 5 % (nine sit at 0.051-0.057), with the sequencing
  batch controlled for ten do. The neurons and the glia up-regulate
  translation and oxidative phosphorylation, the neurons also the
  heat-shock genes, and down-regulate synaptic and ion-transport genes.
- The batches are the strongest structure in the data and are nested in
  the diagnosis, so they can be neither adjusted for cleanly nor ruled
  out: permuting within batches sharpens the expression result and
  removes the composition result, and a random intercept per batch keeps
  five composition changes. `stage` refines the diagnosis, and its
  chronic inactive arm is confounded with the batches.
- A few samples set the size of the effects: the control `5546_BA9` for
  the shifts, the MS sample `4_D9` (no upper-layer neurons) for the
  composition.
