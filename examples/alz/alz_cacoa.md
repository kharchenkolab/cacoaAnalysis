Alzheimer’s disease: entorhinal cortex of patients and controls (Grubman
et al. 2019)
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
- [The 10x batches](#the-10x-batches)
- [Robustness](#robustness)
  - [Single samples](#single-samples)
  - [Other models](#other-models)
- [Summary](#summary)
- [Session info](#session-info)

Grubman et al. (2019, Nature Neuroscience) profiled nuclei from the
entorhinal cortex of 6 Alzheimer’s disease (AD) patients and 6 controls
(snRNA-seq, 10x). The data set is small and shallow: about 10,000
annotated nuclei, 500-1,200 UMIs per nucleus, dominated by
oligodendrocytes, with few neurons. The nuclei of two patients of the
same condition were pooled in each 10x run and demultiplexed afterwards,
so the six **batches are nested in the condition**: no batch holds both
AD and control nuclei.

What this notebook shows beyond the quick start:

- a **batch nested in the condition**: it cannot be adjusted for, and
  the notebook shows what treating the batch as the unit of the test
  (`(1 | batch)`) does to the p-values;
- technical covariates (the mitochondrial fraction, the UMI counts) that
  differ between the arms, and what adjusting for them does;
- gene programs of the expression-shift map, as in the Cacoa preprint;
- differential expression and its functional interpretation, next to the
  expression shifts.

``` r
library(cacoa)
```

## Initialization

`prepare_alz_inputs.R` (next to this notebook) builds the input from the
Conos object of the preprint: the raw counts, the annotation of the
study, the cell graph and embedding, a Harmony graph of the same nuclei
(not used here), and the sample table: per patient the condition, the
sex, the 10x batch and four technical summaries of its nuclei (number,
median UMI and gene counts, median mitochondrial percentage).

``` r
d <- readRDS(params$inputs)
d$sample.meta
```

        condition    sex   batch n.cells median.umi median.genes median.pct.mt
    AD1        AD   Male AD1_AD2    1554      542.0        434.0    0.91095427
    AD2        AD   Male AD1_AD2    1426      688.5        528.0    0.91932894
    AD3        AD Female AD3_AD4    1243     1038.0        716.0    0.11876485
    AD4        AD Female AD3_AD4    1342     1036.0        716.0    0.12051876
    AD5        AD   Male AD5_AD6     484      732.5        537.5    0.83787901
    AD6        AD   Male AD5_AD6     439      675.0        492.0    0.92348285
    Ct1   Control Female Ct1_Ct2     750      623.5        453.0    0.29629695
    Ct2   Control Female Ct1_Ct2     305      598.0        449.0    0.43988270
    Ct3   Control   Male Ct3_Ct4    1964     1234.5        824.0    0.05624299
    Ct4   Control   Male Ct3_Ct4    1006     1151.5        757.5    0.14702287
    Ct5   Control   Male Ct5_Ct6    1191     1063.0        753.0    0.09940358
    Ct6   Control   Male Ct5_Ct6    1066      851.0        605.0    0.31298981

``` r
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = d$embedding, graph = d$graph, n.cores = params$n.cores, verbose = FALSE)
cao$setOptions(n.permutations = params$n.permutations, seed = 1)
cao$sample.groups.palette <- c(Control = "#4575b4", AD = "#d73027")
```

``` r
cao$plotEmbedding(color.by = c("cell.groups", "condition"), size = 0.3, alpha = 0.3, font.size = 3)
```

![](alz_cacoa_files/figure-gfm/embedding-1.png)<!-- -->

The oligodendrocytes show a condition structure on the embedding (the
lower part mostly AD, the center mostly control), and the AD nuclei of
the OPCs sit on one side of their cluster; the other cell types mix.

## The model

### The design

`batch` has six levels for twelve samples, so the design check sets it
aside unless it is named:

``` r
print(cao$checkDesign(test = "condition", covariates = c("batch", "sex", "n.cells", "median.umi", "median.genes", "median.pct.mt")))
```

    Design check: 12 samples, 7 covariates, test variable 'condition'
      association with 'condition': batch 0.77, median.pct.mt 0.60, median.umi 0.29, median.genes 0.26, n.cells 0.04, sex 0.00
      Error (1):
        - 'condition' is fully determined by 'batch' (each batch contains one condition): the condition effect cannot be separated from batch -> do not adjust for 'batch', or test it instead
      Warning (6):
        - 'batch' is strongly associated with 'condition' (0.77): adjusting for it estimates the condition effect not explained by batch -> consider reporting both models (cao$checkSensitivity())
        - 2 of 6 'Control' samples have 'n.cells' outside the range of 'AD' (439-1550): adjusted for 'n.cells', the condition effect there rests on a fitted trend of 'n.cells' beyond the values observed in 'AD' -> compare with the samples in the common range of 'n.cells' (cao$excludeSamples())
        - 3 of 6 'Control' samples have 'median.umi' above the range of 'AD' (542-1040): adjusted for 'median.umi', the condition effect there rests on a fitted trend of 'median.umi' beyond the values observed in 'AD' -> compare with the samples in the common range of 'median.umi' (cao$excludeSamples())
        - 3 of 6 'Control' samples have 'median.genes' above the range of 'AD' (434-716): adjusted for 'median.genes', the condition effect there rests on a fitted trend of 'median.genes' beyond the values observed in 'AD' -> compare with the samples in the common range of 'median.genes' (cao$excludeSamples())
        - 4 of 6 'AD' samples have 'median.pct.mt' above the range of 'Control' (0.0562-0.44): adjusted for 'median.pct.mt', the condition effect there rests on a fitted trend of 'median.pct.mt' beyond the values observed in 'Control' -> compare with the samples in the common range of 'median.pct.mt' (cao$excludeSamples())
        - 'median.pct.mt' is strongly associated with 'condition' (0.60): adjusting for it estimates the condition effect not explained by median.pct.mt -> consider reporting both models (cao$checkSensitivity())
      Note (13):
        - 'batch' and 'sex' are associated (0.77) -> adjusting for both estimates each one's unique contribution only
        - 'batch' and 'n.cells' are associated (0.89) -> adjusting for both estimates each one's unique contribution only
        - 'batch' and 'median.umi' are associated (0.97) -> adjusting for both estimates each one's unique contribution only
        - 'n.cells' and 'median.umi' are associated (0.34) -> adjusting for both estimates each one's unique contribution only
        - 'batch' and 'median.genes' are associated (0.96) -> adjusting for both estimates each one's unique contribution only
        - 'n.cells' and 'median.genes' are associated (0.35) -> adjusting for both estimates each one's unique contribution only
        - 'median.umi' and 'median.genes' are associated (1.00) -> adjusting for both estimates each one's unique contribution only
        - 'batch' and 'median.pct.mt' are associated (0.99) -> adjusting for both estimates each one's unique contribution only
        - 'sex' and 'median.pct.mt' are associated (0.38) -> adjusting for both estimates each one's unique contribution only
        - 'n.cells' and 'median.pct.mt' are associated (0.36) -> adjusting for both estimates each one's unique contribution only
        - 'median.umi' and 'median.pct.mt' are associated (0.78) -> adjusting for both estimates each one's unique contribution only
        - 'median.genes' and 'median.pct.mt' are associated (0.77) -> adjusting for both estimates each one's unique contribution only
        - 'batch' is high-cardinality -> not suitable as a covariate

``` r
cao$plotDesign("associations")
```

![](alz_cacoa_files/figure-gfm/plot-design-assoc-1.png)<!-- -->

``` r
cao$plotDesign("balance")
```

![](alz_cacoa_files/figure-gfm/plot-design-balance-1.png)<!-- -->

Each batch holds one condition, so a batch effect cannot be told from
the disease effect: a model `~ condition + batch` cannot be built. The
technical summaries are nearly batch-level quantities and so are tied to
the condition too; the mitochondrial fraction differs most between the
arms. Sex is balanced (two women per arm), but the two AD women share
one batch.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample
expression distances of every cell type, alone (marginal) and adjusted
for the other screened covariates (partial):

``` r
cao$screenCovariates()
```

``` r
cao$plotCovariateScreen()
```

![](alz_cacoa_files/figure-gfm/plot-screen-1.png)<!-- -->

``` r
cao$plotCovariateSummary(mode = "marginal")
```

![](alz_cacoa_files/figure-gfm/plot-screen-summary-1.png)<!-- -->

Alone (rings), the condition is associated with the expression distances
of the four glial types (OPCs, astrocytes, oligodendrocytes, microglia),
the mitochondrial fraction with all five tested types, and the UMI and
gene counts with the oligodendrocytes and neurons. Adjusted for each
other (filled dots), with twelve samples, no covariate is significant in
OPCs, astrocytes or oligodendrocytes: the condition and the batch-level
technical summaries cannot be told apart. In microglia and neurons (10
and 11 samples) the partial test falls back to the marginal one, as the
subtitle says. Across cell types (the `global` column) the mitochondrial
fraction (0.001), the condition (0.022) and the UMI and gene counts
(0.016, 0.029) all stand out. `endo` (72 nuclei) has too few samples to
be screened.

The variance partition: the part of the between-sample variation only
the condition, only the mitochondrial fraction or only the sex explains,
and the shared part:

``` r
cao$plotVariancePartition(c("condition", "median.pct.mt", "sex"))
```

![](alz_cacoa_files/figure-gfm/plot-varpart-1.png)<!-- -->

The condition and the mitochondrial fraction each have a unique share,
largest in the oligodendrocytes and astrocytes for the condition and in
the oligodendrocytes and neurons for the mitochondrial fraction; the sex
explains little.

The sample maps: the samples in two dimensions (MDS of their distances),
over all cell types and for the composition, the batch as the shape:

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(color.by = "condition", shape.by = "batch"),
  cao$plotSampleDistances(color.by = "median.pct.mt", shape.by = "sex"),
  cao$plotSampleDistances(space = "composition", color.by = "condition", shape.by = "batch"),
  ncol = 3)
```

![](alz_cacoa_files/figure-gfm/plot-sample-maps-1.png)<!-- -->

The first axis separates the four AD samples with a high mitochondrial
fraction (`AD1_AD2`, `AD5_AD6`) from the controls; the female AD batch
`AD3_AD4`, technically like the controls, lies apart on the second axis.
The two samples of a batch are neighbors, and the batch explains more of
the distances than the condition (adjusted R² 0.51 against 0.21), and of
the composition even more (0.60 against 0.12, p 0.066): in this design,
sample and batch effects cannot be told apart.

Metadata separation, every column of the sample table on the distances
combined over all cell types:

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

![](alz_cacoa_files/figure-gfm/metadata-separation-1.png)<!-- -->

### Setting the model

The model contains the condition only; the reference level is `Control`.

``` r
cao$setModel(~ condition, test = "condition")
cao$model
```

    Model: ~condition      dispersion: ~condition
    Test: condition: AD vs Control  (reference 'Control': first level of the factor as set; to change: test = "condition: Control vs AD")
           unadjusted; permutations: block (924 distinct); 12 of 12 samples can change their value; smallest p-value 0.0022
           shift > 0: AD samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 12 used.   Issues: none

With 6 + 6 samples there are 924 relabelings, all enumerated. The
statistics of the expression-shift and composition tests do not change
when AD and Control are swapped, so each relabeling is tied with its
mirror image and the smallest p-value these tests can reach is 2/924 =
0.0022.

## Composition

### Cluster-based

``` r
cao$estimateComposition()
cao$plotComposition()
```

![](alz_cacoa_files/figure-gfm/composition-1.png)<!-- -->

Read against the reference set (astrocytes, endothelial cells, microglia
and neurons, whose proportions do not change among themselves), AD
samples have more oligodendrocytes and fewer OPCs (adjusted p 0.026 for
both); the astrocyte loading is negative but not significant (0.16). The
contrast tree explains the change with as few balances as possible: the
root, OPCs, astrocytes and endothelial cells against neurons, microglia
and oligodendrocytes, carries 70 % of it.

``` r
cao$plotContrastTree()
```

![](alz_cacoa_files/figure-gfm/contrast-tree-1.png)<!-- -->

``` r
cao$plotCodaCellTypes(value = "predicted")
```

![](alz_cacoa_files/figure-gfm/predicted-proportions-1.png)<!-- -->

The predicted proportions do not depend on a reference: oligodendrocytes
make up 46 % of the nuclei in the controls and 78 % in AD, astrocytes 27
% and 9 %, OPCs 17 % and 4 %.

### Cluster-free

The density map asks the composition question in diffusion neighborhoods
of the cell graph:

``` r
cao$estimateDensityMap()
cao$plotDensityMap()
```

![](alz_cacoa_files/figure-gfm/density-1.png)<!-- -->

With 12 samples the map follows the type boundaries: the OPCs and
astrocytes are depleted in AD and the oligodendrocytes denser, while the
neurons, microglia and endothelial cells are not called (the per-type
summary below gives the shares).

## Expression shifts

### Cluster-based

The size of each cell type’s shift comes from the distances between the
samples’ pseudobulk profiles (the normalized shift, with the noise band
of the relabelings and a jackknife interval); its significance comes
from gsd, which sums the per-gene changes against a sampling-noise
model. The margin counts the genes changed at a gene-level FDR of 10 %.

``` r
cao$estimateExpressionShifts()
```

``` r
cao$plotExpressionShifts()
```

![](alz_cacoa_files/figure-gfm/plot-shifts-1.png)<!-- -->

Five of the six cell types shift significantly (adjusted p
0.0065-0.018). The astrocytes, oligodendrocytes and OPCs shift most
(normalized shift 0.45-0.71), the microglia and neurons less (0.26 and
0.16; the neuron shift lies within the noise band of the relabelings
although the gene-level test calls it). `endo` is tested in the samples
with at least 5 nuclei and is not significant; too few samples have the
10 nuclei the magnitudes need, so it has no size. This matches the
paper’s emphasis on the glia.

The genes behind the shifts of the cell types that change most (dots:
changed at a gene-level FDR of 10 %, size \|z\|, color the log2 fold
change):

``` r
cao$plotExpressionShiftGenes()
```

![](alz_cacoa_files/figure-gfm/shift-genes-1.png)<!-- -->

Among them the reactive-astrocyte markers `GFAP`, `NEAT1` and `ITGB4`
(up in astrocytes), the glucocorticoid-responsive `FKBP5` (up in all
four glial types) and the microglial `CX3CR1` (down).

The dispersion change (`effect = "var"`: the log2 ratio of the
within-condition spread, at equal numbers of nuclei per sample):

``` r
cao$plotExpressionShifts(effect = "var")
```

![](alz_cacoa_files/figure-gfm/plot-var-1.png)<!-- -->

Only the oligodendrocytes are significantly more heterogeneous in AD
(adjusted p 0.011). The astrocytes and OPCs carry a dagger: their
numbers of nuclei are tied to the condition (the controls contribute
many more of them), which makes the dispersion test anticonservative,
and even so they are not significant. Where the oligodendrocyte
heterogeneity comes from:

``` r
cao$plotShiftDetail("oligo", label.samples = TRUE)
```

![](alz_cacoa_files/figure-gfm/plot-shift-detail-1.png)<!-- -->

The AD samples form two groups, `AD3`/`AD4` (the female batch with
control-like technical metrics) and the other four, so the distances
within AD span a wide range: the dispersion effect is the batch
structure.

### Cluster-free

The expression-shift map tests every neighborhood with the same per-gene
statistic. `keep.genes = TRUE` keeps the per-gene evidence of the map,
for the gene programs below.

``` r
cao$estimateShiftMap(keep.genes = TRUE)
cao$plotShiftMap()
```

![](alz_cacoa_files/figure-gfm/shift-map-1.png)<!-- -->

The OPCs and astrocytes are shifted most, the oligodendrocytes least.
Per cell type, both maps are summarized by an exact group-level
permutation test of the type’s mean statistic (labels: the share of the
type’s nuclei called at FDR 5 %):

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

![](alz_cacoa_files/figure-gfm/map-summary-1.png)<!-- -->

The density change is significant in the OPCs (100 % of the nuclei
called), astrocytes (99 %) and oligodendrocytes (85 %). The expression
shift is significant in all six types, the endothelial cells included,
which the per-type test could not resolve.

#### Gene programs

Which genes change together, and where: the genes changed in the shift
map, clustered into programs by the correlation of their changes over
the nuclei. Each program has a score per nucleus and member genes;
programs found and described on the same data are descriptive. The 1,000
genes changed in the most nuclei are clustered (`n.top.genes`).

``` r
cao$estimateGenePrograms(source = "shift.map", n.top.genes = 1000)
```

``` r
cao$plotGeneProgramScores()
```

![](alz_cacoa_files/figure-gfm/gene-program-scores-1.png)<!-- -->

Most programs are specific to one or a few cell types and run in either
direction (program 8, for example, falls in the astrocytes and OPCs;
program 10 rises in the same two). Program 1 is shared: it rises in
every cell type. Its top genes, by the similarity of their profile to
the program’s score:

``` r
cao$plotGeneProgramGenes(program.id = 1)
```

![](alz_cacoa_files/figure-gfm/gene-program-genes-1.png)<!-- -->

They are heat-shock and chaperone genes (`HSPA1A`, `HSP90AA1`, `DNAJB1`,
`HSPB1`): a protein-folding stress response raised in AD nuclei of every
type, the same signal as the shared protein-folding term of the
enrichment below.

The split-sample test finds programs on a random half of the samples and
tests each one on the other half:

``` r
split <- cao$testGeneProgramsSplit(n.programs = 8)
split$summary
```

      program n.genes n.cells.tested    called median.z group.p.min
    1       1     103           3981 1.0000000 2.811697       0.096
    2       2     103           3981 0.9560412 2.346587       0.096
    3       3     106           3981 0.8103492 2.426345       0.096
    4       4     158           3981 0.4207486 2.415888       0.096
    5       5     145           3981 0.9437327 2.323436       0.096
    6       6      89           3981 0.6191912 2.061541       0.096
    7       7     160           3981 1.0000000 2.691574       0.096
    8       8     136           3981 0.9319267 2.499805       0.096

On the test half each program is called in 42-100 % of the tested nuclei
(`called`), but the group-level test of three against three samples has
only 20 relabelings, so its p-value cannot go below 0.1 (`group.p.min`).

## Differential expression and its function

Differential expression asks which genes change, so that the change can
be interpreted; it is not a measure of how much a cell type changed.
Pseudobulk limma-voom on the same model; positive fold changes are
higher in AD. Because the nuclei are shallow, genes are kept when
detected in at least 1 % of the nuclei of a cell type (the default 5 %
leaves a few hundred genes).

``` r
cao$estimateDEPerCellType(test = "limma-voom", min.cell.count = 5, min.cell.frac = 0.01)
head(cao$test.results$de[["astro"]]$res[, c("Gene", "log2FoldChange", "pvalue", "padj", "CellFrac")], 10)
```

                         Gene log2FoldChange       pvalue         padj   CellFrac
    RP11-403A3.3 RP11-403A3.3       4.834744 1.810152e-09 1.832417e-05 0.02745098
    NRXN1               NRXN1      -2.257948 1.027157e-08 5.198956e-05 0.88774510
    NKAIN3             NKAIN3      -2.161236 1.601868e-08 5.405236e-05 0.78431373
    GFAP                 GFAP       1.969105 2.740665e-08 6.935937e-05 0.51568627
    ARHGAP24         ARHGAP24      -2.674634 4.458218e-08 7.555995e-05 0.38480392
    SLC6A1-AS1     SLC6A1-AS1      -4.160069 4.478511e-08 7.555995e-05 0.37401961
    RNF219-AS1     RNF219-AS1      -2.090388 1.679959e-07 2.080333e-04 0.79607843
    C1orf61           C1orf61      -1.798495 1.898459e-07 2.080333e-04 0.68137255
    ARHGEF3           ARHGEF3       2.074158 1.970664e-07 2.080333e-04 0.08921569
    RP11-275H4.1 RP11-275H4.1      -4.088468 2.117625e-07 2.080333e-04 0.14215686

``` r
cao$plotDECounts()
```

![](alz_cacoa_files/figure-gfm/plot-de-counts-1.png)<!-- -->

The astrocytes have the most DE genes (about 350), then the OPCs (about
240) and the oligodendrocytes (about 180), with few in the microglia and
neurons; unlike the shift sizes, the OPCs come before the
oligodendrocytes.

``` r
cao$plotVolcano(cell.types = "astro")
```

![](alz_cacoa_files/figure-gfm/plot-volcano-1.png)<!-- -->

Up in AD astrocytes: `GFAP`, `NEAT1`, `ITGB4`; most of the labeled genes
are down (`NRXN1`, `NKAIN3`, `SLC6A1-AS1`, `GRM3`).

Gene-set enrichment (GSEA over the GO biological processes) ranks the
genes of each cell type by their signed DE z-score. The collapsed
heatmaps group the enriched terms into clusters named by their most
frequent words, one column per cell type:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 20, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](alz_cacoa_files/figure-gfm/plot-gsea-up-1.png)<!-- -->

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 15, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](alz_cacoa_files/figure-gfm/plot-gsea-down-1.png)<!-- -->

Protein folding is up in the OPCs, neurons, microglia and astrocytes;
the other up-regulated terms are cell-type specific: immune and defense
responses in the astrocytes (with the reactive markers above), DNA
metabolism, chromatin and the response to stress in the
oligodendrocytes, ERAD and the response to nutrients in the microglia.
The down-regulated terms are mostly synaptic, adhesion and projection
programs of the OPCs, neurons and oligodendrocytes. The top terms of one
cell type:

``` r
cao$plotEnrichment(cell.type = "astro", name = "GSEA", genes = "up", n = 15)
```

![](alz_cacoa_files/figure-gfm/plot-gsea-astro-1.png)<!-- -->

## The 10x batches

The main model treats the 12 samples as 12 independent observations of
the condition. The grouping term `(1 | batch)` treats the batch as the
unit instead: the condition is then exchanged between whole batches. The
estimates do not change (the grouping term is not fitted); the number of
independent units does.

``` r
cao$setModel(~ condition + (1 | batch), test = "condition")
cao$estimateExpressionShifts(name = "shifts.batch")
cao$estimateComposition(name = "coda.batch")
```

The expression shifts with the samples as units (top) and the batches as
units (bottom):

``` r
cowplot::plot_grid(cao$plotExpressionShifts(), cao$plotExpressionShifts(name = "shifts.batch"), ncol = 1)
```

![](alz_cacoa_files/figure-gfm/batch-compare-1.png)<!-- -->

``` r
cowplot::plot_grid(cao$plotComposition(center = "none") + ggplot2::ggtitle("samples as units"),
                   cao$plotComposition(name = "coda.batch", center = "none") + ggplot2::ggtitle("batches as units"), ncol = 2)
```

![](alz_cacoa_files/figure-gfm/batch-compare-composition-1.png)<!-- -->

Six batches, three of each condition, give 20 arrangements; with the
mirror-image ties the smallest attainable p-value is 0.1. The four glial
types reach it, but after the adjustment across cell types nothing is
significant (expression shifts: adjusted p 0.15 or more, against
0.0065-0.018 with the samples as units; composition: 0.3 or more,
against 0.026).

Is the batch a unit? The residual map tests whether the batch explains
the sample distances left after the condition is removed:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "batch", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "median.pct.mt", shape.by = "condition"), ncol = 2)
```

![](alz_cacoa_files/figure-gfm/batch-residuals-1.png)<!-- -->

It does: the batch explains 32 % of the residual variation (p 0.003),
and the two samples of `AD1_AD2` and of `AD3_AD4` lie on top of each
other. The two patients of a batch are more alike than two patients of
the same condition from different batches, so the 12 samples are not 12
independent observations; the mitochondrial fraction, which differs
between the batches, explains 14 % (p 0.008). The data cannot separate
AD from batch-to-batch variation as firmly as the per-sample test
suggests, and the batch-level test has too few arrangements to be
significant. The rest of the notebook keeps the per-sample model; its
p-values should be read with this in mind.

``` r
cao$setModel(~ condition, test = "condition", verbose = FALSE)
```

## Robustness

### Single samples

How much each sample moves each shift when it is left out (in jackknife
standard errors):

``` r
cao$plotSampleInfluence()
```

![](alz_cacoa_files/figure-gfm/plot-influence-1.png)<!-- -->

Leaving out `AD3` or `AD4` increases the shift in every cell type (they
pull the AD mean toward the controls), as does leaving out `Ct2`; the
largest single change is `Ct6` in the microglia. All changes stay below
one jackknife standard error, so no single sample drives the result.

The fit diagnostics: each sample’s residual in each cell type and its
influence on the estimate, for the shifts and the composition:

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "batch")
```

![](alz_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png)<!-- -->

``` r
cao$plotFitDiagnostics("composition", color.by = "batch")
```

![](alz_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png)<!-- -->

### Other models

The shifts refitted with the technical summaries added one at a time and
together:

``` r
cao$checkSensitivity(covariate.sets = list(current = ~ condition, "plus median.pct.mt" = ~ condition + median.pct.mt,
                                           "plus median.umi" = ~ condition + median.umi, "plus median.genes" = ~ condition + median.genes,
                                           "all three" = ~ condition + median.pct.mt + median.umi + median.genes))
```

``` r
cao$plotSensitivity()
```

![](alz_cacoa_files/figure-gfm/plot-sensitivity-1.png)<!-- -->

The astrocytes, oligodendrocytes, OPCs and microglia are significant in
all five models. Adding the mitochondrial fraction, or all three
summaries, makes the normalized shifts larger (astrocytes from 0.71 to
about 1.0 and 1.3, oligodendrocytes from 0.66 to about 1.1 and 1.2):
removing the technical structure shrinks the within-arm spread that
normalizes them. The small neuron shift, within the noise band, loses
significance when the mitochondrial fraction is added. The location
shift of the glia is therefore not a simple quality artifact, even
though the screen could not attribute it uniquely to the condition.

The same check for the composition:

``` r
cao$checkSensitivity(analysis = "composition", covariate.sets = list(current = ~ condition, "plus median.pct.mt" = ~ condition + median.pct.mt,
                                                                     "plus median.umi" = ~ condition + median.umi))
```

``` r
cao$plotSensitivity(analysis = "composition")
```

![](alz_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png)<!-- -->

The OPC and oligodendrocyte loadings keep their size and significance
under both adjustments. The oligodendrocyte loading is flagged as driven
by one sample (`AD5`, whose leave-one-out refit stands out), but it
stays large and positive.

## Summary

- AD against control shifts the expression of the glia most: astrocytes,
  oligodendrocytes and OPCs, then the microglia; the neuron shift is
  marginal. The composition moves toward oligodendrocytes and away from
  OPCs (and, not significantly, from astrocytes); the density map finds
  the same changes without the annotation.
- The AD oligodendrocytes are more heterogeneous than the control ones,
  and the heterogeneity is the batch structure (`AD3_AD4` against the
  other two AD batches).
- A heat-shock and chaperone program rises in AD nuclei of every type,
  in the gene programs of the shift map and in the protein-folding terms
  of the enrichment; the astrocytes add a reactive and immune signature
  (`GFAP`).
- The batch is nested in the condition and the technical summaries are
  batch-level quantities tied to the condition. Adjusting for the
  summaries does not remove the glial shifts, but with the batch as the
  unit nothing is significant: a batch effect confounded with the
  disease cannot be excluded from these data.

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
