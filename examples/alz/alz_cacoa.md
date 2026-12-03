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
- [Controlling for the batch](#controlling-for-the-batch)
- [Robustness](#robustness)
  - [Single samples](#single-samples)
  - [Other models](#other-models)
- [Summary](#summary)

Grubman et al. (2019, Nature Neuroscience) profiled nuclei from the
entorhinal cortex of 6 Alzheimer’s disease (AD) patients and 6 controls
(snRNA-seq, 10x). The data set is small and shallow: about 10,000
annotated nuclei, 500-1,200 UMIs per nucleus, dominated by
oligodendrocytes, with few neurons. The nuclei of two patients of the
same condition were pooled in each 10x run and demultiplexed afterwards,
so the six **batches are nested in the condition**: no batch holds both
AD and control nuclei.

What this notebook shows beyond the quick start:

- a **batch nested in the condition**: it cannot enter the model as a
  covariate; we compare the test without batch control with one that
  controls for the batch by permuting the condition between whole
  batches (`(1 | batch)`);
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
Conos object of the preprint: the raw counts, the study’s annotation,
the cell graph and embedding, and the sample table (per patient:
condition, sex, 10x batch, and four technical summaries of its nuclei).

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

<img src="alz_cacoa_files/figure-gfm/embedding-1.png" width="990" />

The oligodendrocytes separate by condition on the embedding, and the AD
nuclei of the OPCs sit on one side of their cluster.

## The model

### The design

We first check how the covariates relate to the condition and to each
other (`batch` has six levels for twelve samples, so it is named
explicitly):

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

<img src="alz_cacoa_files/figure-gfm/plot-design-assoc-1.png" width="715" />

``` r
cao$plotDesign("balance")
```

<img src="alz_cacoa_files/figure-gfm/plot-design-balance-1.png" width="990" />

Each batch holds one condition, so a batch effect cannot be separated
from the disease effect, and `~ condition + batch` cannot be fit. The
technical summaries are nearly batch-level quantities and are therefore
tied to the condition as well; the mitochondrial fraction differs most.
Sex is balanced, but the two AD women share one batch.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample
expression distances of every cell type, alone (rings) and adjusted for
the other covariates (dots):

``` r
screen <- cao$screenCovariates()
```

``` r
cao$plotCovariateScreen()
```

<img src="alz_cacoa_files/figure-gfm/plot-screen-1.png" width="990" />

``` r
cao$plotCovariateSummary(mode = "marginal")
```

<img src="alz_cacoa_files/figure-gfm/plot-screen-summary-1.png" width="880" />

Alone, the condition is associated with the four glial types, the
mitochondrial fraction with all five tested types. Adjusted for each
other, no covariate is significant in the OPCs, astrocytes or
oligodendrocytes: with twelve samples the condition and the batch-level
technical summaries cannot be told apart.

The variance partition: the share of the between-sample variation
explained only by the condition, only by the mitochondrial fraction,
only by sex, and jointly:

``` r
cao$plotVariancePartition(c("condition", "median.pct.mt", "sex"))
```

<img src="alz_cacoa_files/figure-gfm/plot-varpart-1.png" width="990" />

The condition and the mitochondrial fraction each have a unique share;
sex explains little.

The sample maps place the samples by their expression distances over all
cell types and by their composition:

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(color.by = "condition", shape.by = "batch"),
  cao$plotSampleDistances(color.by = "median.pct.mt", shape.by = "sex"),
  cao$plotSampleDistances(space = "composition", color.by = "condition", shape.by = "batch"),
  ncol = 3)
```

<img src="alz_cacoa_files/figure-gfm/plot-sample-maps-1.png" width="990" />

The two samples of a batch are neighbors. The batch explains more of the
distances than the condition (adjusted R² 0.51 against 0.21), and of the
composition even more (0.60 against 0.12): in this design, sample and
batch effects cannot be told apart.

Metadata separation, each column of the sample table on the distances
combined over all cell types:

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

<img src="alz_cacoa_files/figure-gfm/metadata-separation-1.png" width="770" />

### Setting the model

Here we test the effect of the *condition*, with `Control` as the
reference:

``` r
cao$setModel(~ condition, test = "condition")
cao$model
```

    Model: ~condition      dispersion: ~condition
    Test: condition: AD vs Control  (reference 'Control': first level of the factor as set; to change: test = "condition: Control vs AD")
           unadjusted; permutations: block (924 distinct); 12 of 12 samples can change their value; smallest p-value 0.0022
           shift > 0: AD samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 12 used.   Issues: none

With 6 + 6 samples, all 924 permutations of the condition labels are
enumerated. Because the shift and composition statistics are unchanged
when the two labels are swapped, the smallest attainable p-value is
2/924 = 0.0022.

## Composition

### Cluster-based

We estimate the change in each cell type’s abundance relative to the
others:

``` r
cao$estimateComposition()
cao$plotComposition()
```

<img src="alz_cacoa_files/figure-gfm/composition-1.png" width="825" />

AD samples have more oligodendrocytes and fewer OPCs (adjusted p 0.026
for both); the astrocyte loading is negative but not significant. The
contrast tree summarizes the change with as few balances as possible:

``` r
cao$plotContrastTree()
```

<img src="alz_cacoa_files/figure-gfm/contrast-tree-1.png" width="770" />

``` r
cao$plotCodaCellTypes(value = "predicted")
```

<img src="alz_cacoa_files/figure-gfm/predicted-proportions-1.png" width="770" />

The predicted proportions do not depend on a reference: oligodendrocytes
make up 46 % of the nuclei in the controls and 78 % in AD, astrocytes 27
% and 9 %, OPCs 17 % and 4 %. The samples behind these estimates, women
and men as different symbols:

``` r
cao$plotCompositionSamples(n.top = 6, shape.by = "sex")
```

<img src="alz_cacoa_files/figure-gfm/composition-samples-1.png" width="990" />

### Cluster-free

The density map asks the composition question in diffusion neighborhoods
of the cell graph:

``` r
cao$estimateDensityMap()
cao$plotDensityMap()
```

<img src="alz_cacoa_files/figure-gfm/density-1.png" width="990" />

The map follows the type boundaries: the OPCs and astrocytes are
depleted in AD and the oligodendrocytes enriched.

## Expression shifts

### Cluster-based

We estimate how far each cell type’s expression moves between the
conditions (the normalized shift, with the range expected under
permutation and a jackknife interval), with its significance from gsd;
the margin counts the genes changed at a gene-level FDR of 10 %:

``` r
cao$estimateExpressionShifts()
```

``` r
cao$plotExpressionShifts()
```

<img src="alz_cacoa_files/figure-gfm/plot-shifts-1.png" width="825" />

Five of the six cell types shift significantly (adjusted p
0.0065-0.018), the astrocytes, oligodendrocytes and OPCs most. The
neuron shift lies within the permutation range, although the gene-level
test finds it significant. `endo` has too few samples for a size. This
matches the paper’s emphasis on the glia.

The genes behind the largest shifts (size: \|z\|, color: log2 fold
change):

``` r
cao$plotExpressionShiftGenes()
```

<img src="alz_cacoa_files/figure-gfm/shift-genes-1.png" width="605" />

Among them are the reactive-astrocyte markers `GFAP`, `NEAT1` and
`ITGB4`, the glucocorticoid-responsive `FKBP5` (up in all four glial
types) and the microglial `CX3CR1` (down).

The dispersion change asks whether the samples of one condition vary
more among themselves:

``` r
cao$plotExpressionShifts(effect = "var")
```

<img src="alz_cacoa_files/figure-gfm/plot-var-1.png" width="825" />

Only the oligodendrocytes are significantly more heterogeneous in AD
(adjusted p 0.011). The detail shows where this comes from:

``` r
cao$plotShiftDetail("oligo", label.samples = TRUE)
```

<img src="alz_cacoa_files/figure-gfm/plot-shift-detail-1.png" width="990" />

The AD samples form two groups, `AD3`/`AD4` (one batch, technically like
the controls) and the other four: the dispersion effect is the batch
structure.

### Cluster-free

The expression-shift map tests every neighborhood with the same
statistic; `keep.genes = TRUE` keeps the per-gene evidence for the gene
programs below:

``` r
cao$estimateShiftMap(keep.genes = TRUE)
cao$plotShiftMap()
```

<img src="alz_cacoa_files/figure-gfm/shift-map-1.png" width="990" />

The OPCs and astrocytes shift most. Per cell type, both maps are
summarized by a group-level test (labels: the share of the type’s nuclei
significant at FDR 5 %):

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

<img src="alz_cacoa_files/figure-gfm/map-summary-1.png" width="990" />

The density change is significant in the OPCs, astrocytes and
oligodendrocytes; the expression shift in all six types, including the
endothelial cells that the per-type test could not resolve.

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

<img src="alz_cacoa_files/figure-gfm/gene-program-scores-1.png" width="990" />

Per program, its genes most correlated with the program’s score:

``` r
cao$getGenePrograms()
```

               n.genes localization
    Program 1       69        0.818
    Program 2       59        0.772
    Program 3      114        0.759
    Program 4      152        0.573
    Program 5      149        0.507
    Program 6       99        0.457
    Program 7       91        0.307
    Program 8       88        0.300
    Program 9       59        0.259
    Program 10     120        0.149
                                                            top.genes
    Program 1                  LIFR, SMOC1, ZMYND8, ZFPM2, HES5, AGO4
    Program 2                 FAT3, PTN, PCDH7, CTNND2, NCKAP5, RBM33
    Program 3                  NKAIN3, BCL2, ESRRG, NRXN1, APC, GPM6A
    Program 4            IL1RAPL1, CREB5, ANK3, TMEFF2, CTNNA3, PDE1C
    Program 5           MIR219A2, SLC24A2, PDE1A, PPP1R14A, AK5, ST18
    Program 6      RP11-116O11.1, LUZP2, OPCML, AGAP1, XYLT1, C1orf21
    Program 7       HSPA1A, KAZN, CSMD1, KCNMB4, MICU3, CTD-2341M24.1
    Program 8             LRRC3B, CHD9, SLC4A4, SLC1A2, TNIK, SPARCL1
    Program 9  RP13-143G15.4, MT-ATP6, MT-CO3, MT-CO2, MT-CYB, MT-ND4
    Program 10               CCK, ZNF281, EIF4A2, EEPD1, FGF14, GRIK2

Most programs follow one or two cell types, often in opposite
directions. Program 1 is higher in the AD OPCs and lower in the AD
astrocytes (`LIFR`, `SMOC1`, below). Programs 3 and 7 are higher in the
oligodendrocytes (program 7 with the heat-shock gene `HSPA1A`), programs
4 and 5 lower there, program 5 with genes of mature oligodendrocytes
(`ST18`, `SLC24A2`, `MIR219A2`). Program 8 is lower in the astrocytes,
with their glutamate transporter and bicarbonate cotransporter genes
(`SLC1A2`, `SLC4A4`) and `SPARCL1`. Program 9 holds the mitochondrial
transcripts (`MT-CO2`, `MT-CYB`), higher in the neurons and the
microglia; in nuclei these often reflect the preparation rather than the
biology.

The genes of program 1:

``` r
cao$plotGeneProgramGenes(program.id = 1)
```

<img src="alz_cacoa_files/figure-gfm/gene-program-genes-1.png" width="990" />

Programs found and described on the same data are descriptive. The
split-sample test finds programs on one half of the samples and tests
them on the other half:

``` r
split <- cao$testGeneProgramsSplit(n.programs = 8)
split$summary
```

      program n.genes n.cells.tested       called  median.z group.p.min
    1       1     186           4415 0.0000000000 1.4689795       0.096
    2       2     289           4415 0.0000000000 1.3218345       0.096
    3       3      51           4415 0.0000000000 1.0898064       0.190
    4       4     109           4415 0.0985277463 1.7350714       0.096
    5       5      55           4415 0.0000000000 0.4356451       0.190
    6       6      72           4415 0.0000000000 1.0788031       0.190
    7       7     188           4415 0.0006795017 1.8526384       0.096
    8       8      50           4415 0.0006795017 1.7336847       0.096

With three against three samples in the test half, the group-level
p-value cannot go much below 0.1 (0.096 here), and cell by cell the
programs are hardly called (in at most 10 % of the nuclei). Another
split of these twelve samples calls most programs in nearly all nuclei:
with so few samples per half, the test says little either way.

## Differential expression and its function

Differential expression asks which genes change, so that the change can
be interpreted functionally. We run pseudobulk limma-voom on the same
model, keeping genes detected in at least 1 % of a cell type’s nuclei
(the nuclei are shallow):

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

<img src="alz_cacoa_files/figure-gfm/plot-de-counts-1.png" width="880" />

The astrocytes have the most DE genes (about 350), then the OPCs and
oligodendrocytes. The counts follow statistical power, not the size of
the shift: the OPCs come before the oligodendrocytes here.

``` r
cao$plotVolcano(cell.types = "astro")
```

<img src="alz_cacoa_files/figure-gfm/plot-volcano-1.png" width="715" />

Gene-set enrichment (GSEA of the GO biological processes) ranks each
cell type’s genes by their signed DE z-score; the collapsed plots group
related terms:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 20, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="alz_cacoa_files/figure-gfm/plot-gsea-up-1.png" width="990" />

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 15, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="alz_cacoa_files/figure-gfm/plot-gsea-down-1.png" width="990" />

Protein folding is up in the OPCs, neurons, microglia and astrocytes;
immune and defense responses in the astrocytes. The down-regulated terms
are mostly synaptic, adhesion and projection programs. The top terms of
the astrocytes:

``` r
cao$plotEnrichment(cell.type = "astro", name = "GSEA", genes = "up", n = 15)
```

<img src="alz_cacoa_files/figure-gfm/plot-gsea-astro-1.png" width="990" />

## Controlling for the batch

Each 10x run pooled two patients of the same condition, so the batches
are nested within the condition, and samples from one batch share its
technical effects. The model above treats the 12 samples as independent
replicates. Here we control for the batch with the grouping term
`(1 | batch)`: the condition labels are permuted between whole batches
rather than between samples, so the test compares three AD batches with
three control batches. The effect estimates are unchanged; the number of
independent observations drops from 12 to 6.

``` r
cao$setModel(~ condition + (1 | batch), test = "condition")
cao$estimateComposition(name = "coda.batch")
cao$estimateExpressionShifts(name = "shifts.batch")
cao$estimateDensityMap(name = "density.batch")
cao$estimateShiftMap(name = "shift.map.batch")
```

Composition and expression shifts without (left) and with (right)
control for the batch:

``` r
cao$plotComposition(name = c("coda", "coda.batch"), title = c("~ condition", "~ condition + (1 | batch)"))
```

<img src="alz_cacoa_files/figure-gfm/batch-compare-composition-1.png" width="990" />

``` r
cao$plotExpressionShifts(name = c("expression.shifts", "shifts.batch"),
                         title = c("~ condition", "~ condition + (1 | batch)"))
```

<img src="alz_cacoa_files/figure-gfm/batch-compare-shifts-1.png" width="990" />

The cluster-free maps (adjusted z-scores) without (left) and with
(right) control for the batch:

``` r
cowplot::plot_grid(cao$plotDensityMap(panels = "z.adj", titles = c(z.adj = "density: ~ condition")),
                   cao$plotDensityMap(name = "density.batch", panels = "z.adj", cell.groups = NULL, titles = c(z.adj = "density: ~ condition + (1 | batch)")),
                   cao$plotShiftMap(panels = "z.adj", titles = c(z.adj = "expression shift: ~ condition")),
                   cao$plotShiftMap(name = "shift.map.batch", panels = "z.adj", cell.groups = NULL, titles = c(z.adj = "expression shift: ~ condition + (1 | batch)")),
                   ncol = 2)
```

<img src="alz_cacoa_files/figure-gfm/batch-compare-maps-1.png" width="990" />

With six batches, three per condition, there are only 20 permutations,
and each gives the same statistic as its mirror image (the two labels
swapped), so no p-value can fall below 0.1. The loadings and shifts are
unchanged, but after correction across cell types none remains
significant, and the maps detect no significant region: with batch-level
replication, this design has too little power to detect the changes.

Is controlling for the batch warranted? The residual sample map shows
whether the batch explains the variation between samples not accounted
for by the condition:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "batch", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "median.pct.mt", shape.by = "condition"), ncol = 2)
```

<img src="alz_cacoa_files/figure-gfm/batch-residuals-1.png" width="990" />

It is: the batch explains 32 % of the residual variation (p 0.003), and
the two samples of `AD1_AD2` and of `AD3_AD4` overlap. Patients
processed in the same batch are more similar than patients of the same
condition processed in different batches, so the 12 samples are not 12
independent observations. The p-values of the model without batch
control are therefore optimistic, while the batch-controlled test is
underpowered. We continue with the model without batch control and
interpret its p-values with this caveat.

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

<img src="alz_cacoa_files/figure-gfm/plot-influence-1.png" width="880" />

Leaving out `AD3` or `AD4` increases the shift in every cell type: they
pull the AD mean toward the controls. All changes stay below one
standard error, so no single sample drives the result.

The fit diagnostics show, for each sample and cell type, how far the
sample lies from its fitted position (left) and how much it moves the
estimate (right). Things to look for: a row that stands out in every
cell type (a sample unlike the rest of its group), rows that move
together (samples that share something the model does not include), and
one condition systematically further from its fit (a condition that is
more heterogeneous).

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "batch")
```

<img src="alz_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png" width="990" />

Here the two samples of each batch move together: `AD3` and `AD4` lie
furthest from the AD fit in the oligodendrocytes and have the largest
positive influence, `AD1` and `AD2` the largest negative one. The AD
samples are on the whole further from their fit than the controls, the
heterogeneity seen in the dispersion test.

``` r
cao$plotFitDiagnostics("composition", color.by = "batch")
```

<img src="alz_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png" width="990" />

In the composition, the residuals again come in batch pairs
(`AD3`/`AD4`, `AD5`/`AD6`), and `AD5` alone carries the oligodendrocyte
loading.

### Other models

We refit the shifts with the technical summaries added one at a time and
together:

``` r
sens <- cao$checkSensitivity(covariate.sets = list(current = ~ condition, "plus median.pct.mt" = ~ condition + median.pct.mt,
                                                   "plus median.umi" = ~ condition + median.umi, "plus median.genes" = ~ condition + median.genes,
                                                   "all three" = ~ condition + median.pct.mt + median.umi + median.genes))
```

``` r
cao$plotSensitivity()
```

<img src="alz_cacoa_files/figure-gfm/plot-sensitivity-1.png" width="990" />

The four glial types are significant in all five models, and adding the
mitochondrial fraction makes their shifts larger, not smaller: removing
the technical structure shrinks the within-condition spread that
normalizes them. The small neuron shift loses significance. The glial
shifts are therefore not a simple quality artifact.

The same check for the composition:

``` r
csens <- cao$checkSensitivity(analysis = "composition", covariate.sets = list(current = ~ condition, "plus median.pct.mt" = ~ condition + median.pct.mt,
                                                                              "plus median.umi" = ~ condition + median.umi))
```

``` r
cao$plotSensitivity(analysis = "composition")
```

<img src="alz_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png" width="990" />

The OPC and oligodendrocyte loadings keep their size and significance
under both adjustments; the oligodendrocyte loading is flagged as driven
by one sample (`AD5`, as in the diagnostics), but stays large and
positive.

## Summary

- AD shifts the expression of the glia most: astrocytes,
  oligodendrocytes and OPCs, then the microglia. The composition moves
  toward oligodendrocytes and away from OPCs; the density map finds the
  same without the annotation.
- The gene programs follow one or two glial types each, often in
  opposite directions (OPCs against astrocytes); the AD astrocytes
  express less of their glutamate transporter (`SLC1A2`) and add a
  reactive and immune signature.
- The batch is nested in the condition. Adjusting for the technical
  summaries does not remove the glial shifts, but with control for the
  batch nothing is significant: a batch effect confounded with the
  disease cannot be excluded from these data.
