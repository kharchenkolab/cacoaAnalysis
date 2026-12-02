Pulmonary fibrosis at two centers: site, sex and age (Natri et al. 2024)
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
- [Adding age](#adding-age)
  - [Age among the controls](#age-among-the-controls)
- [IPF against the other interstitial lung
  diseases](#ipf-against-the-other-interstitial-lung-diseases)
- [Robustness](#robustness)
  - [Single lungs](#single-lungs)
  - [Other models](#other-models)
- [Summary](#summary)
- [Session info](#session-info)

Natri et al. (2024, Nature Genetics) profiled lungs of pulmonary
fibrosis (PF) patients and of control donors by scRNA-seq at two
centers, the Translational Genomics Research Institute (`TGen`) and
Vanderbilt University, the centers of the Habermann et al. (2020) data
of the pf notebook. The data come from GEO (GSE227136) with the authors’
annotation (26 populations), one library per lung and at most 2,000
cells per lung: about 188,000 cells of 111 lungs (65 PF, 46 control).
The PF lungs are idiopathic pulmonary fibrosis (`IPF`, 38) or other
interstitial lung diseases (`Other_ILD`, 27).

What this notebook shows beyond the quick start:

- a **grouping term** for a balanced center: `(1 | cohort)` restricts
  the relabelings to lungs of the same center;
- a covariate with **missing values** (sex): the model uses the lungs
  where it is recorded;
- a covariate that is strongly associated with the condition but can
  still be adjusted for (age), and how to check that the adjustment does
  not rest on the lungs outside the common age range;
- a comparison **within the patients** (IPF against the other
  interstitial lung diseases) with the controls kept in the model;
- differential expression and its functional interpretation, next to the
  expression shifts.

``` r
library(cacoa)
```

## Initialization

`prepare_natri_inputs.R` (next to this notebook) builds the input: the
raw counts, the authors’ annotation, the kNN graph and UMAP of a Harmony
embedding of the cells, and the sample table (the study’s metadata per
lung, with the number of cells and the median UMI count per lung).

``` r
d <- readRDS(params$inputs)
str(d[c("counts", "sample.per.cell", "cell.groups", "embedding", "graph")], max.level = 1)
```

    List of 5
     $ counts         :Formal class 'dgCMatrix' [package "Matrix"] with 6 slots
     $ sample.per.cell: Factor w/ 111 levels "THD0001","THD0002",..: 1 2 1 1 1 1 1 1 1 1 ...
      ..- attr(*, "names")= chr [1:187756] "F01157_AGAGCGAAGGTCATCT-1_4" "F01174_CGTCCATCATACGCCG-1_4" "F01157_TTAGGCATCAGAGGTG-1_4" "F01157_TATTACCAGTGTGGCA-1_4" ...
     $ cell.groups    : Factor w/ 26 levels "Arteriole","AT1",..: 16 16 16 16 16 16 16 16 16 8 ...
      ..- attr(*, "names")= chr [1:187756] "F01157_AGAGCGAAGGTCATCT-1_4" "F01174_CGTCCATCATACGCCG-1_4" "F01157_TTAGGCATCAGAGGTG-1_4" "F01157_TATTACCAGTGTGGCA-1_4" ...
     $ embedding      : num [1:187756, 1:2] 9.07 8.79 9.18 8.61 8.8 ...
      ..- attr(*, "dimnames")=List of 2
     $ graph          :Formal class 'dgCMatrix' [package "Matrix"] with 6 slots

``` r
summary(d$sample.meta)
```

       condition       subtype          cohort     sex          age       
     Control:46   Control  :46   TGen      :46   F   :28   Min.   :17.00  
     PF     :65   IPF      :38   Vanderbilt:65   M   :75   1st Qu.:50.00  
                  Other_ILD:27                   NA's: 8   Median :59.00  
                                                           Mean   :56.06  
                                                           3rd Qu.:65.00  
                                                           Max.   :74.00  
                                                           NA's   :14     
       smoking              ethnicity     n.cells       median.umi   
     Former:21   African_American:11   Min.   : 324   Min.   : 2767  
     N     :35   American_Indian : 1   1st Qu.:1466   1st Qu.: 4018  
     Y     :30   European        :75   Median :2000   Median : 4827  
     NA's  :25   Hispanic        : 3   Mean   :1691   Mean   : 5321  
                 Other           : 1   3rd Qu.:2000   3rd Qu.: 6206  
                 South_Asian     : 1   Max.   :2000   Max.   :11615  
                 NA's            :19                                 

Sex is missing for 8 lungs and age for 14; a model that contains them
uses the lungs with complete values (the model report says how many are
dropped).

``` r
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = d$embedding, graph = d$graph, n.cores = params$n.cores, verbose = FALSE)
cao$setOptions(n.permutations = params$n.permutations, seed = 1)
```

``` r
cao$plotEmbedding(color.by = c("cell.groups", "condition"), size = 0.1, alpha = 0.1, font.size = c(2, 3))
```

![](natri_cacoa_files/figure-gfm/embedding-1.png)<!-- -->

The embedding separates the epithelial (left), immune (right),
endothelial and stromal (bottom) compartments. The condition is mixed
within most populations; AT2 cells come mostly from control lungs, the
secretory, basal and `KRT5-KRT17+` cells mostly from PF lungs.

## The model

### The design

``` r
print(cao$checkDesign(test = "condition"))
```

    Design check: 111 samples, 9 covariates, test variable 'condition'
      association with 'condition': subtype 1.00, age 0.63, n.cells 0.23, median.umi 0.02, cohort 0.00, sex 0.00, smoking 0.00, ethnicity 0.00
      Error (1):
        - 'condition' is fully determined by 'subtype' (each subtype contains one condition): the condition effect cannot be separated from subtype -> do not adjust for 'subtype', or test it instead
      Warning (3):
        - 'subtype' is strongly associated with 'condition' (1.00): adjusting for it estimates the condition effect not explained by subtype -> consider reporting both models (cao$checkSensitivity())
        - 16 of 37 'Control' samples have 'age' below the range of 'PF' (43-74): adjusted for 'age', the condition effect there rests on a fitted trend of 'age' beyond the values observed in 'PF' -> compare with the samples in the common range of 'age' (cao$excludeSamples())
        - 'age' is strongly associated with 'condition' (0.63): adjusting for it estimates the condition effect not explained by age -> consider reporting both models (cao$checkSensitivity())
      Note (4):
        - 'subtype' and 'age' are associated (0.64) -> adjusting for both estimates each one's unique contribution only
        - 'cohort' and 'smoking' are associated (0.44) -> adjusting for both estimates each one's unique contribution only
        - 4 cell(s) of condition x ethnicity hold a single sample -> estimates in those cells rest on one sample
        - 3 empty cell(s) in condition x ethnicity -> the design is unbalanced; a marginal contrast cannot average over empty cells

``` r
cao$plotDesign("associations")
```

![](natri_cacoa_files/figure-gfm/plot-design-assoc-1.png)<!-- -->

``` r
cao$plotDesign("balance")
```

![](natri_cacoa_files/figure-gfm/plot-design-balance-1.png)<!-- -->

The subtype refines the condition, so it cannot be a covariate of this
contrast (the check’s error). Age is associated with the condition
(0.63), and 16 of the 37 controls with a recorded age are younger than
the youngest PF lung (43): adjusting for age would compare them with the
patients through a fitted age trend; the check points to the comparison
on the common age range, which the section [Adding age](#adding-age)
makes. The centers have the same share of PF lungs (association 0.00),
so the center cannot confound the contrast; it can still add variation.
Of the other columns, the center is associated most with smoking (0.44).

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample
expression distances of every cell type, alone (marginal) and adjusted
for the other screened covariates (partial).

``` r
cao$screenCovariates(covariates = c("condition", "cohort", "sex", "age", "smoking", "ethnicity", "n.cells", "median.umi"), verbose = TRUE)
```

    Building pseudobulk profiles per cell type...

    Computing sample distances (cor, per cell type the genes detected in >= 5 % of its cells)...

    Covariate screen: 8 covariates x 23 cell types, marginal + partial mode, permutation p-values (999 permutations)
      not screened (fewer than 6 samples): Inflamed, MyoFB
      partial mode fell back to marginal in 4 of 23 cell types (too few residual degrees of freedom for the full covariate set)
    Associated with expression in >= 3 cell types (partial, FDR 5%): cohort (13 types, global p 0.001), condition (9 types, global p 0.001)
    Marginal only (not separable from the other covariates): age, smoking, n.cells, median.umi
    Strongly tied to 'condition' (possible over-adjustment): age (0.63)
    all cell types (partial, FDR 5%): cohort (adj. R2 0.04), condition (adj. R2 0.02), n.cells (adj. R2 0.01)
    composition (partial, FDR 5%): condition (adj. R2 0.05), cohort (adj. R2 0.03)
    Suggested model: ~condition + cohort   (not applied; see cao$setModel())
    Note: constant within a cell type (not tested there): ethnicity in Myeloid

``` r
cao$plotCovariateScreen()
```

![](natri_cacoa_files/figure-gfm/plot-screen-1.png)<!-- -->

``` r
cao$plotCovariateSummary(mode = "marginal")
```

![](natri_cacoa_files/figure-gfm/plot-screen-summary-1.png)<!-- -->

The center is the strongest covariate (associated with expression in 19
of 23 cell types), ahead of the condition (17); smoking and age follow
(10 each), sex and ancestry explain nothing. Adjusted for the others
(the partial screen above), the center and the condition keep their
associations, while age and smoking keep few: their marginal
associations go with the condition and the center.

The variance partition splits the between-lung variation of each cell
type into the parts only the condition, the center, sex or age explains,
and the shared part:

``` r
cao$plotVariancePartition(c("condition", "cohort", "sex", "age"))
```

![](natri_cacoa_files/figure-gfm/plot-varpart-1.png)<!-- -->

In most cell types the center explains more than the condition (in the
basal and ciliated cells about 10 % against 1 %); the condition explains
most in the venous endothelial cells, AT2 cells and macrophages (5-7 %).
Sex and age explain little on their own.

The sample maps place the lungs by the distances between their profiles:
of the AT2 cells, of all cell types together, and of the composition.

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(cell.type = "AT2", color.by = "cohort", shape.by = "condition"),
  cao$plotSampleDistances(color.by = "age", shape.by = "condition"),
  cao$plotSampleDistances(space = "composition", color.by = "cohort", shape.by = "condition"), ncol = 3)
```

![](natri_cacoa_files/figure-gfm/plot-sample-maps-1.png)<!-- -->

In the AT2 cells the lungs separate by both condition and center (9 % of
the distances each); over all cell types the condition (6 %) and age (3
%) order the lungs along the same direction, the association of age and
disease seen from the data side. The composition separates by condition
(9 %) more than by center (6 %).

Metadata separation asks the same question of every column of the sample
table at once, on the distances combined over all cell types (the
covariate screen’s “all cell types” row, each column alone):

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

![](natri_cacoa_files/figure-gfm/metadata-separation-1.png)<!-- -->

The center, the subtype and the condition separate the lungs most; sex
and ancestry do not separate them at all.

### Setting the model

The center enters as a grouping term: it is not fitted, but the
condition is relabeled only within centers. Sex is a covariate, which
drops the lungs without it.

``` r
cao$setModel(~ condition + sex + (1 | cohort), test = "condition")
cao$model
```

    Model: ~condition + sex + (1 | cohort)      dispersion: ~condition
           grouping term (1 | cohort): not fitted; the tested variable is exchanged within its levels
    Test: condition: PF vs Control  (reference 'Control': matched a control-like name; to change: test = "condition: Control vs PF")
           adjusted for sex; permutations: block within 4 strata (> 10 million distinct); 103 of 103 samples can change their value; smallest p-value 0.001
           shift > 0: PF samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 103 used, 8 dropped (THD0026, TILD102, TILD113, TILD116, VUHD108, VUHD109, VUHD111, VUHD114).   Issues: 1 warning
      warning: 8 sample(s) dropped for missing covariate values: THD0026, TILD102, TILD113, TILD116, VUHD108, VUHD109, VUHD111, VUHD114 -> complete the metadata or remove the covariate

The model uses 103 of the 111 lungs; the relabelings exchange the
condition within the four strata of center and sex.

## Composition

### Cluster-based

``` r
cao$estimateComposition()
cao$plotComposition()
```

![](natri_cacoa_files/figure-gfm/composition-1.png)<!-- -->

Thirteen cell types change: the AT1 and AT2 cells are lost (about -3
log2 units), the capillary, lymphatic and arteriole endothelium and the
monocytes decline, and the basal, secretory and `KRT5-KRT17+` cells
expand, with smaller expansions of the activated myofibroblasts,
mesothelial, ciliated and dendritic cells. The contrast tree explains
the change by successive balances: the first (59 % of the change)
separates the AT1 and AT2 cells and the populations that decline with
them from the rest, a second (15 %) isolates the expansion of the
secretory, basal and `KRT5-KRT17+` cells.

``` r
cao$plotContrastTree()
```

![](natri_cacoa_files/figure-gfm/contrast-tree-1.png)<!-- -->

``` r
cao$plotCodaCellTypes(value = "predicted")
```

![](natri_cacoa_files/figure-gfm/predicted-proportions-1.png)<!-- -->

The predicted proportions translate the loadings into fractions of the
lung’s cells: AT2 cells from about 21 % to 4 %, secretory cells from 4 %
to 16 %, monocytes from 47 % to 35 %.

The lungs’ own proportions of the cell types that change most (open
circles: lungs without the cell type):

``` r
cao$plotCompositionSamples(n.top = 8)
```

![](natri_cacoa_files/figure-gfm/composition-samples-1.png)<!-- -->

AT1 and AT2 cells fall five- to seven-fold, basal cells rise twelve-fold
and `KRT5-KRT17+` cells four-fold, each as a shift of a broad
distribution. Many lungs of either condition have no `KRT5-KRT17+`
cells, and most controls few basal cells; the model handles absent cell
types with a pseudocount.

### Cluster-free

The density map asks the composition question without the annotation, in
diffusion neighborhoods of the cell graph: the change of the density
(log2 fold change), its z-score against the pooled null and the adjusted
z-score.

``` r
cao$estimateDensityMap(verbose = TRUE)
```

    estimateDensityMap(): no cell densities named 'cell.density' yet; running estimateCellDensity(method = 'graph') first

    kNN neighborhoods of at least 1110 cells (10.0 per sample)

    diffusion neighborhoods at 1 %, 3 %, 5 % of the cells (auto: one scale is chosen)

    scale 0.01: heat kernel beta 35.7

    scale 0.03: heat kernel beta 55

    scale 0.05: heat kernel beta 84.9

    120870 of 187756 cells at FDR 10 % (scale 1 % chosen)

``` r
cao$plotDensityMap()
```

![](natri_cacoa_files/figure-gfm/density-1.png)<!-- -->

The AT2 and AT1 cells lose density and the secretory, basal, ciliated
and mesothelial cells gain it. Within the immune compartment, part of
the macrophages loses density while a region at the dendritic cells and
the proliferating cells gains it: changes within populations that the
composition, which counts whole populations, does not show. The map
summary below compares both views per cell type.

## Expression shifts

### Cluster-based

For each cell type, the size of the shift comes from the distances
between the lungs’ pseudobulk profiles; its significance from gsd. The
margin counts the genes changed at a gene-level FDR of 10 %.

``` r
cao$estimateExpressionShifts(verbose = TRUE)
```

    Building pseudobulk profiles per cell type...

    Testing 26 cell type(s), 1 test(s) with gsd (15617 genes, per type those in >= 5 % of its cells), 999 permutations...

    Building pseudobulk profiles per cell type...

    Testing 25 cell type(s), 1 test(s), 999 permutations (auto)...

    Skipped 1 cell type/test combination(s): too few samples with enough cells

    Note: Mesothelial: only 165 distinct permutations: the smallest attainable p-value is 0.00606

    Note: MyoFB - Activated: only 10 distinct permutations: the smallest attainable p-value is 0.1

    Note: Pericyte: only 56 distinct permutations: the smallest attainable p-value is 0.0179

    Note: PLIN2+ FB: only 36 distinct permutations: the smallest attainable p-value is 0.0278

    22 of 25 cell types with a significant shift at FDR 5% (global p = 0.001).

``` r
cao$plotExpressionShifts()
```

![](natri_cacoa_files/figure-gfm/plot-shifts-1.png)<!-- -->

22 of the 25 tested populations shift. The largest normalized shifts are
those of the venous endothelial cells (0.31), macrophages (0.25) and AT2
cells (0.22); more than 1,900 genes change in each of the venous cells,
macrophages, AT2, monocytes, secretory and dendritic cells. The
pericyte, basal and `PLIN2+ FB` estimates have wide intervals and noise
bands: few control lungs have enough of these cells. The `KRT5-KRT17+`,
`MyoFB` and `Inflamed` populations are tested by gsd but have too few
lungs for the distance model’s magnitude (`size n/a`).

The genes behind the shifts of the cell types that change most (dots:
changed at a gene-level FDR of 10 %, size \|z\|, color the log2 fold
change):

``` r
cao$plotExpressionShiftGenes()
```

![](natri_cacoa_files/figure-gfm/shift-genes-1.png)<!-- -->

The dispersion change (`effect = "var"`) asks whether the PF lungs
differ more from each other than the controls:

``` r
cao$plotExpressionShifts(effect = "var")
```

![](natri_cacoa_files/figure-gfm/plot-var-1.png)<!-- -->

They do in the venous endothelial cells, macrophages, secretory and AT2
cells, and less clearly in the T cells, myeloid cells and arterioles:
the PF lungs are more heterogeneous in the populations that change most.
The AT2 cells in detail: the PF and control lungs separate on the
adjusted distances, pairs of a PF and a control lung are the most
different, and the PF lungs are more dispersed and more uniformly so:

``` r
cao$plotShiftDetail("AT2")
```

![](natri_cacoa_files/figure-gfm/plot-shift-detail-1.png)<!-- -->

### Cluster-free

The expression-shift map tests every neighborhood with the same per-gene
statistic: the shift magnitude, its z-score against the pooled null and
the adjusted z-score.

``` r
cao$estimateShiftMap(verbose = TRUE)
```

    14017 genes (per neighborhood: those detected in >= 5 % of its cells)

    diffusion neighborhoods at 1 %, 3 %, 5 % of the cells (auto: one scale is chosen), at least 1110 cells each (10.0 per sample)

    scale 0.01: heat kernel beta 35.7, 371 centers, neighborhoods of 1881 cells (median, 1111 smallest)

    scale 0.03: heat kernel beta 55, 127 centers, neighborhoods of 4351 cells (median, 1269 smallest)

    scale 0.05: heat kernel beta 84.9, 69 centers, neighborhoods of 7040 cells (median, 2135 smallest)

    172599 of 187756 cells keep adjusted z >= 1.28 (scale 1 % chosen)

``` r
cao$plotShiftMap(font.size = c(2, 3))
```

![](natri_cacoa_files/figure-gfm/shift-map-1.png)<!-- -->

The disease shifts expression throughout the lung: the monocytes,
macrophages and dendritic cells most strongly, then the endothelium, the
AT2 and secretory cells and the stroma.

Per cell type, both maps summarized by an exact group-level permutation
test of the type’s mean statistic:

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

![](natri_cacoa_files/figure-gfm/map-summary-1.png)<!-- -->

Every population is shifted on the expression map. The density summaries
agree with most of the composition: the secretory, basal, `KRT5-KRT17+`,
ciliated, dendritic, mesothelial and activated myofibroblast cells gain
density, the AT1 and AT2 cells lose it. They differ in two respects: the
PNEC cells, unchanged in the composition, gain density, and the decline
of the capillary, arteriole, lymphatic and monocyte populations is not
significant on the density map.

## Differential expression and its function

Differential expression asks which genes change, so that the change can
be interpreted; its counts follow the statistical power, which is why
the shift plot shows them only as a margin. Pseudobulk limma-voom on the
same model; the grouping term enters as a random intercept per center
(one correlation between the lungs of a center per cell type):

``` r
cao$estimateDEPerCellType(test = "limma-voom")
head(cao$test.results$de[["AT2"]]$res[, c("Gene", "log2FoldChange", "pvalue", "padj", "CellFrac")], 10)
```

             Gene log2FoldChange       pvalue         padj   CellFrac
    GAS6     GAS6       2.485710 8.835214e-22 7.654829e-18 0.09654527
    DCXR     DCXR      -1.359156 6.257746e-20 2.710856e-16 0.81164063
    CRIP2   CRIP2       2.708525 5.388483e-18 1.401557e-14 0.13971712
    CD24     CD24       3.053917 6.470718e-18 1.401557e-14 0.13365532
    GRK3     GRK3       1.887459 9.283736e-18 1.608686e-14 0.08752649
    PDLIM4 PDLIM4       3.720620 1.439873e-17 1.902528e-14 0.05381696
    LBH       LBH       2.411355 1.755946e-17 1.902528e-14 0.06037159
    FN1       FN1       2.355318 1.756720e-17 1.902528e-14 0.11556848
    RAB31   RAB31       1.395985 1.833822e-16 1.765359e-13 0.23212262
    TIMP1   TIMP1       2.290585 2.837254e-16 2.458197e-13 0.19407619

``` r
cao$plotDECounts()
```

![](natri_cacoa_files/figure-gfm/plot-de-counts-1.png)<!-- -->

``` r
cao$plotVolcano(cell.types = "AT2")
```

![](natri_cacoa_files/figure-gfm/plot-volcano-1.png)<!-- -->

The most genes change in the AT2 cells (about 3,000), the venous
endothelial cells, macrophages and monocytes (2,100-2,500), the
populations with the largest shifts; in the B cells, lymphoid cells,
pericytes and activated myofibroblasts, measured in fewer lungs, none.
In the AT2 cells GAS6, CD24, CRIP2, PDLIM4, FN1 and TIMP1 are among the
strongest increases, DCXR and FABP5 among the decreases; SOX4 and
SCGB3A1 are up too, markers of the transitional epithelial states of
fibrotic lungs.

Gene-set enrichment (GSEA over the GO biological processes) on the genes
of each cell type ranked by their signed DE z-score; the collapsed
heatmaps group the enriched terms into clusters named by their most
frequent words:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](natri_cacoa_files/figure-gfm/plot-gsea-up-1.png)<!-- -->

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](natri_cacoa_files/figure-gfm/plot-gsea-down-1.png)<!-- -->

``` r
cao$plotEnrichment(cell.type = "AT2", name = "GSEA", genes = "up", n = 15)
```

![](natri_cacoa_files/figure-gfm/plot-gsea-at2-1.png)<!-- -->

The terms up in PF are dominated by adhesion, migration and
morphogenesis, enriched in nearly every population and most strongly in
the AT2 and proliferating cells (the AT2 cells’ top terms above); immune
activation is up in the proliferating, AT2, AT1 and B cells, ribosome
biogenesis in the venous and mesothelial cells. The terms down in PF are
translation, mitochondrial gene expression and metabolism, most strongly
in the AT2, secretory, fibroblast and activated myofibroblast cells.

## Adding age

The controls are younger than the patients. Four models are compared on
the lungs with a recorded sex and age: without and with age on all of
them, and without and with age on the lungs at least as old as the
youngest PF lung, where patients and controls cover the same ages.

``` r
meta <- d$sample.meta
tapply(meta$age, meta$condition, summary)
```

    $Control
       Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
      17.00   35.00   47.00   45.73   57.00   71.00       9 

    $PF
       Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
      43.00   57.75   64.00   62.43   68.00   74.00       5 

``` r
complete <- rownames(meta)[!is.na(meta$age) & !is.na(meta$sex)]
common <- complete[meta[complete, "age"] >= min(meta$age[meta$condition == "PF"], na.rm = TRUE)]
c(complete = length(complete), common.age.range = length(common))
```

            complete common.age.range 
                  97               81 

``` r
ranges <- list(all = complete, common = common)
for (r in names(ranges)) for (with.age in c(FALSE, TRUE)) {
  nm <- paste0(r, if (with.age) ".age" else "")
  cao$excludeSamples(setdiff(rownames(meta), ranges[[r]]))
  cao$setModel(if (with.age) ~ condition + sex + age + (1 | cohort) else ~ condition + sex + (1 | cohort), test = "condition", verbose = FALSE)
  cao$estimateComposition(name = paste0("coda.", nm))
  cao$estimateExpressionShifts(name = paste0("shifts.", nm))
}
cao$excludeSamples(NULL)
cao$setModel(~ condition + sex + (1 | cohort), test = "condition", verbose = FALSE)
```

The composition loadings (log2) and their adjusted p-values in the four
models, and the number of significant cell types:

``` r
models <- c("all", "all.age", "common", "common.age")
loadings <- function(m) { t <- codaLoadingsTable(cao$test.results[[paste0("coda.", m)]]); t[match(levels(d$cell.groups), t$celltype), ] }
L <- sapply(models, function(m) loadings(m)$loading); P <- sapply(models, function(m) loadings(m)$padj)
rownames(L) <- rownames(P) <- levels(d$cell.groups)
o <- order(P[, "all"])
knitr::kable(cbind(L[o, ], P[o, ]), digits = c(rep(2, 4), rep(4, 4)),
             col.names = c(paste("loading", models), paste("padj", models)))
```

|  | loading all | loading all.age | loading common | loading common.age | padj all | padj all.age | padj common | padj common.age |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| AT1 | -3.23 | -3.12 | -3.25 | -3.25 | 0.0005 | 0.0009 | 0.0007 | 0.0013 |
| AT2 | -2.85 | -2.87 | -2.93 | -2.87 | 0.0005 | 0.0009 | 0.0007 | 0.0013 |
| Basal | 3.15 | 2.85 | 2.89 | 2.82 | 0.0005 | 0.0009 | 0.0007 | 0.0017 |
| KRT5-KRT17+ | 1.64 | 1.88 | 1.84 | 1.91 | 0.0005 | 0.0033 | 0.0007 | 0.0019 |
| Secretory | 1.52 | 1.14 | 1.27 | 1.04 | 0.0005 | 0.0637 | 0.0217 | 0.1047 |
| Capillary | -1.58 | -1.33 | -1.60 | -1.42 | 0.0045 | 0.1033 | 0.0230 | 0.1047 |
| Dendritic cells | 1.06 | 0.57 | 0.89 | 0.64 | 0.0045 | 0.5063 | 0.1490 | 0.4052 |
| Lymphatic | -1.08 | -0.96 | -1.07 | -0.98 | 0.0107 | 0.1033 | 0.0497 | 0.1314 |
| Arteriole | -0.92 | -1.16 | -1.18 | -1.13 | 0.0168 | 0.0452 | 0.0104 | 0.0489 |
| Mesothelial | 1.14 | 1.18 | 0.93 | 1.08 | 0.0200 | 0.1007 | 0.1811 | 0.1463 |
| MyoFB - Activated | 1.07 | 1.23 | 1.11 | 1.19 | 0.0260 | 0.1030 | 0.0988 | 0.1268 |
| Ciliated | 1.11 | 0.77 | 0.90 | 0.71 | 0.0360 | 0.3191 | 0.2346 | 0.4052 |
| Monocyte | -0.63 | -1.06 | -0.59 | -0.84 | 0.0732 | 0.1033 | 0.3463 | 0.2492 |
| MyoFB | -0.61 | -0.50 | -0.49 | -0.38 | 0.0732 | 0.2759 | 0.2978 | 0.4465 |
| Venous | 0.70 | 0.64 | 0.77 | 0.69 | 0.1203 | 0.2759 | 0.2308 | 0.2715 |
| Lymphoid | -0.98 | -0.33 | -0.47 | -0.50 | 0.1656 | 0.8174 | 0.6580 | 0.7243 |
| Myeloid | -0.69 | -1.01 | -1.05 | -1.00 | 0.1656 | 0.2330 | 0.1928 | 0.2553 |
| Pericyte | 0.63 | 1.06 | 0.71 | 1.08 | 0.2146 | 0.1137 | 0.3032 | 0.1463 |
| PLIN2+ FB | 0.59 | 0.92 | 0.46 | 0.81 | 0.2146 | 0.1524 | 0.5476 | 0.2492 |
| Fibroblast | 0.36 | 0.21 | 0.18 | 0.22 | 0.4380 | 0.8058 | 0.7476 | 0.7809 |
| Inflamed | -0.25 | -0.05 | -0.22 | 0.03 | 0.4831 | 0.9047 | 0.6580 | 0.9870 |
| Macrophage | 0.20 | -0.19 | 0.38 | 0.00 | 0.7957 | 0.8341 | 0.6580 | 0.9976 |
| Bcells | -0.09 | 0.18 | 0.03 | 0.18 | 0.8697 | 0.8174 | 0.9645 | 0.8310 |
| PNEC | -0.06 | -0.18 | 0.02 | -0.15 | 0.8697 | 0.7419 | 0.9645 | 0.7878 |
| Proliferating | -0.05 | -0.64 | -0.17 | -0.60 | 0.8697 | 0.1852 | 0.7238 | 0.2492 |
| T cells | -0.13 | 0.78 | 0.65 | 0.71 | 0.8697 | 0.5459 | 0.5739 | 0.5766 |

``` r
colSums(P < 0.05, na.rm = TRUE)
```

           all    all.age     common common.age 
            12          5          8          5 

The expression shifts (normalized shift and adjusted p) in the four
models:

``` r
shifts <- function(m) { r <- cao$test.results[[paste0("shifts.", m)]]$results; r <- r[r$effect == "shift", ]; r[match(levels(d$cell.groups), r$celltype), ] }
S <- sapply(models, function(m) shifts(m)$estimate.norm); Q <- sapply(models, function(m) shifts(m)$padj)
rownames(S) <- rownames(Q) <- levels(d$cell.groups)
o <- order(Q[, "all"])
knitr::kable(cbind(S[o, ], Q[o, ]), digits = c(rep(3, 4), rep(4, 4)),
             col.names = c(paste("shift", models), paste("padj", models)))
```

|  | shift all | shift all.age | shift common | shift common.age | padj all | padj all.age | padj common | padj common.age |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Arteriole | 0.131 | 0.132 | 0.092 | 0.108 | 0.0013 | 0.0023 | 0.0020 | 0.0027 |
| AT1 | 0.102 | 0.120 | 0.102 | 0.117 | 0.0013 | 0.0023 | 0.0034 | 0.0063 |
| AT2 | 0.217 | 0.210 | 0.174 | 0.192 | 0.0013 | 0.0023 | 0.0020 | 0.0027 |
| Basal | 0.068 | 0.028 | NA | NA | 0.0013 | 0.0023 | 0.0020 | 0.0027 |
| Bcells | 0.049 | 0.164 | 0.115 | 0.128 | 0.0013 | 0.0183 | 0.0059 | 0.0103 |
| Capillary | 0.096 | 0.077 | 0.069 | 0.067 | 0.0013 | 0.0023 | 0.0034 | 0.0055 |
| Ciliated | 0.037 | 0.044 | 0.034 | 0.040 | 0.0013 | 0.0023 | 0.0020 | 0.0027 |
| Dendritic cells | 0.126 | 0.123 | 0.120 | 0.106 | 0.0013 | 0.0023 | 0.0020 | 0.0040 |
| Fibroblast | 0.129 | 0.107 | 0.089 | 0.090 | 0.0013 | 0.0023 | 0.0020 | 0.0040 |
| KRT5-KRT17+ | NA | NA | NA | NA | 0.0013 | 0.0143 | NA | NA |
| Lymphatic | 0.068 | 0.047 | 0.029 | 0.031 | 0.0013 | 0.2000 | 0.2057 | 0.3227 |
| Macrophage | 0.233 | 0.256 | 0.269 | 0.249 | 0.0013 | 0.0023 | 0.0020 | 0.0027 |
| Mesothelial | 0.107 | 0.211 | 0.173 | 0.206 | 0.0013 | 0.0941 | 0.0151 | 0.0372 |
| Monocyte | 0.134 | 0.118 | 0.124 | 0.111 | 0.0013 | 0.0042 | 0.0020 | 0.0027 |
| Pericyte | 0.196 | 0.204 | 0.170 | 0.179 | 0.0013 | 0.0203 | 0.0047 | 0.0063 |
| Proliferating | 0.108 | 0.092 | 0.110 | 0.082 | 0.0013 | 0.0135 | 0.0020 | 0.0040 |
| Secretory | 0.135 | 0.116 | 0.111 | 0.118 | 0.0013 | 0.0023 | 0.0020 | 0.0027 |
| T cells | 0.038 | 0.024 | 0.028 | 0.027 | 0.0013 | 0.4167 | 0.2818 | 0.2893 |
| Venous | 0.306 | 0.261 | 0.224 | 0.220 | 0.0013 | 0.0023 | 0.0020 | 0.0027 |
| PLIN2+ FB | 0.056 | 0.065 | NA | NA | 0.0400 | 0.1514 | 0.0625 | 0.0844 |
| Myeloid | 0.054 | 0.069 | 0.079 | 0.068 | 0.0548 | 0.2602 | 0.0625 | 0.2756 |
| Lymphoid | 0.017 | 0.004 | -0.001 | 0.003 | 0.0761 | 0.2602 | 0.5760 | 0.4440 |
| MyoFB | NA | NA | NA | NA | 0.0959 | 0.2457 | 0.1114 | 0.1750 |
| MyoFB - Activated | 0.099 | 0.248 | NA | NA | 0.2250 | 0.5930 | NA | NA |
| Inflamed | NA | NA | NA | NA | 0.5906 | 0.3103 | NA | NA |
| PNEC | NA | NA | NA | NA | NA | NA | NA | NA |

``` r
colSums(Q < 0.05, na.rm = TRUE)
```

           all    all.age     common common.age 
            20         16         16         16 

The four models answer two questions. First, what adding age does on all
lungs: the significant composition changes drop from 12 to 5 (AT1, AT2,
basal, `KRT5-KRT17+` and arteriole cells) and the expression shifts from
20 to 16 populations. The strongest changes keep their size (AT1 -3.2
against -3.1 log2 units), but several loadings move (dendritic cells 1.1
to 0.57, monocytes -0.63 to -1.1, T cells -0.13 to +0.78, proliferating
cells -0.05 to -0.64), and all estimates are less precise, since age
takes part of the condition’s variation.

Second, whether the adjusted result rests on the young controls, whose
comparison with the patients relies on the fitted age trend alone. It
does not: on the 81 lungs of the common age range the adjusted loadings
are close to those on all lungs and the same five cell types are
significant. Two kinds of change can be told apart:

- results that change when the young controls are left out, with or
  without age, and agree on the common range with the age-adjusted
  result: the T-cell loading (-0.13 on all lungs without age, +0.65 to
  +0.78 in the three other models) and the expression shifts of the
  lymphatic endothelial cells and T cells (significant only on all lungs
  without age): these came from the young controls;
- loadings that are similar on both ranges without age and move when age
  is added, on both ranges alike (dendritic cells 1.1 and 0.89, then
  0.57 and 0.64; monocytes -0.63 and -0.59, then -1.1 and -0.84;
  proliferating cells -0.05 and -0.17, then -0.64 and -0.60): within the
  common range the patients are still older, and the age trend estimated
  there produces these moves.

The age-adjusted result is therefore supported by the lungs whose ages
overlap. For the composition changes that lose significance with age
(secretory, capillary, lymphatic, mesothelial, activated myofibroblast,
dendritic and ciliated cells) the cohort cannot tell disease from age.

### Age among the controls

Do the controls alone show the age trends that the adjustment removes?
The age effect per decade among the controls, and what it would predict
for the age difference between the groups:

``` r
controls <- intersect(complete, rownames(meta)[meta$condition == "Control"])
cao$excludeSamples(setdiff(rownames(meta), controls))
cao$setModel(~ age + sex + (1 | cohort), test = "age", numeric.step = 10, verbose = FALSE)
cao$estimateComposition(name = "coda.controls.age")
gap <- diff(tapply(meta[complete, "age"], meta[complete, "condition"], mean)) / 10   # PF minus control mean age, in decades
lc <- loadings("controls.age")
knitr::kable(data.frame(per.decade = lc$loading, padj = lc$padj, predicted.from.age.gap = lc$loading * gap,
                        PF.without.age = L[, "all"], PF.with.age = L[, "all.age"], row.names = rownames(L))[order(lc$padj), ], digits = 2)
```

|  | per.decade | padj | predicted.from.age.gap | PF.without.age | PF.with.age |
|:---|---:|---:|---:|---:|---:|
| Arteriole | 0.20 | 0.94 | 0.33 | -0.92 | -1.16 |
| AT1 | -0.06 | 0.94 | -0.11 | -3.23 | -3.12 |
| Basal | 0.22 | 0.94 | 0.37 | 3.15 | 2.85 |
| Bcells | -0.20 | 0.94 | -0.33 | -0.09 | 0.18 |
| Capillary | 0.12 | 0.94 | 0.20 | -1.58 | -1.33 |
| Ciliated | 0.07 | 0.94 | 0.12 | 1.11 | 0.77 |
| Dendritic cells | 0.11 | 0.94 | 0.18 | 1.06 | 0.57 |
| Fibroblast | 0.21 | 0.94 | 0.34 | 0.36 | 0.21 |
| KRT5-KRT17+ | -0.21 | 0.94 | -0.35 | 1.64 | 1.88 |
| Lymphoid | -0.24 | 0.94 | -0.40 | -0.98 | -0.33 |
| Macrophage | -0.11 | 0.94 | -0.19 | 0.20 | -0.19 |
| Mesothelial | 0.09 | 0.94 | 0.15 | 1.14 | 1.18 |
| Monocyte | 0.07 | 0.94 | 0.12 | -0.63 | -1.06 |
| Myeloid | 0.15 | 0.94 | 0.25 | -0.69 | -1.01 |
| MyoFB | -0.06 | 0.94 | -0.10 | -0.61 | -0.50 |
| MyoFB - Activated | -0.15 | 0.94 | -0.24 | 1.07 | 1.23 |
| PLIN2+ FB | -0.05 | 0.94 | -0.08 | 0.59 | 0.92 |
| PNEC | -0.18 | 0.94 | -0.30 | -0.06 | -0.18 |
| Proliferating | 0.17 | 0.94 | 0.28 | -0.05 | -0.64 |
| Secretory | 0.06 | 0.94 | 0.11 | 1.52 | 1.14 |
| T cells | -0.37 | 0.94 | -0.62 | -0.13 | 0.78 |
| Venous | 0.13 | 0.94 | 0.22 | 0.70 | 0.64 |
| AT2 | 0.03 | 0.95 | 0.04 | -2.85 | -2.87 |
| Inflamed | 0.01 | 0.95 | 0.02 | -0.25 | -0.05 |
| Lymphatic | -0.03 | 0.95 | -0.05 | -1.08 | -0.96 |
| Pericyte | 0.02 | 0.95 | 0.03 | 0.63 | 1.06 |

``` r
cao$excludeSamples(NULL)
cao$setModel(~ condition + sex + (1 | cohort), test = "condition", verbose = FALSE)
```

Among the 37 controls alone no cell type changes significantly with age
(adjusted p 0.94 or more): so few lungs cannot establish the trends.
They point, however, in the direction that explains how the adjustment
moves the PF loadings: the T cells decline by 0.37 log2 units per decade
among the controls, which over the 17-year age difference between the
groups predicts -0.62, and the adjustment moves their PF loading from
-0.13 to +0.78; the dendritic and proliferating cells rise with age
among the controls, and the adjustment lowers their PF loadings. The
monocytes rise only slightly among the controls (0.12 over the age
difference), much less than the adjustment moves their PF loading (-0.63
to -1.1).

## IPF against the other interstitial lung diseases

Among the PF lungs, IPF against the other interstitial lung diseases.
The controls stay in the model as a third level of the subtype, but only
the PF lungs change their label.

``` r
cao$setModel(~ subtype + sex + (1 | cohort), test = "subtype: IPF vs Other_ILD")
cao$model
```

    Model: ~subtype + sex + (1 | cohort)      dispersion: ~subtype
           grouping term (1 | cohort): not fitted; the tested variable is exchanged within its levels
    Test: subtype: IPF vs Other_ILD  (reference 'Other_ILD': as requested)
           adjusted for sex; permutations: block within 4 strata (> 10 million distinct); 62 of 103 samples can change their value; smallest p-value 0.001
           shift > 0: IPF samples differ from Other_ILD samples in a common direction, beyond within-group variability
    Samples: 103 used, 8 dropped (THD0026, TILD102, TILD113, TILD116, VUHD108, VUHD109, VUHD111, VUHD114).   Issues: 1 warning
      warning: 8 sample(s) dropped for missing covariate values: THD0026, TILD102, TILD113, TILD116, VUHD108, VUHD109, VUHD111, VUHD114 -> complete the metadata or remove the covariate

``` r
cao$estimateComposition(name = "coda.subtype")
cao$plotComposition(name = "coda.subtype")
```

![](natri_cacoa_files/figure-gfm/subtype-composition-1.png)<!-- -->

``` r
cao$estimateExpressionShifts(name = "shifts.subtype")
cao$plotExpressionShifts(name = "shifts.subtype")
```

![](natri_cacoa_files/figure-gfm/subtype-shifts-1.png)<!-- -->

``` r
cao$setModel(~ condition + sex + (1 | cohort), test = "condition", verbose = FALSE)
```

Three cell types differ in composition, at the edge of significance: the
PNEC and myeloid cells are higher and the AT1 cells lower in IPF
(adjusted p 0.02-0.04). No population shifts in expression (smallest
adjusted p 0.09, macrophages and B cells). The other interstitial lung
diseases are a mixture of diagnoses; with 36 against 26 lungs in the
model, and fewer in most cell types, these data detect at most small
differences from IPF and cannot exclude moderate ones.

## Robustness

### Single lungs

How much each lung moves each shift when it is left out (in jackknife
standard errors):

``` r
cao$plotSampleInfluence()
```

![](natri_cacoa_files/figure-gfm/plot-influence-1.png)<!-- -->

No lung moves a shift by more than about one standard error, except in
the sparsely measured populations (basal, myeloid, `PLIN2+ FB`,
activated myofibroblasts, pericytes), where a few lungs carry much of
the estimate.

The fit diagnostics: each lung’s residual in each cell type and its
influence on the estimate, for the shifts and the composition:

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "cohort")
```

![](natri_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png)<!-- -->

``` r
cao$plotFitDiagnostics("composition", color.by = "cohort")
```

![](natri_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png)<!-- -->

A few lungs lie beyond three residuals in single cell types, but no lung
changes a composition loading by a standard error: the composition
result does not rest on single lungs.

The sample distances left after the model’s fixed part (condition and
sex) is removed, colored by covariates the model leaves out:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "cohort", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "smoking", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "age", shape.by = "condition"), ncol = 3)
```

![](natri_cacoa_files/figure-gfm/residual-maps-1.png)<!-- -->

The center still structures the residuals (8 %): as a grouping term it
is not fitted, but the relabelings stay within centers, so its
differences do not enter the comparison. Smoking explains 2 %, partly
the center’s (most lungs without a recorded status are from TGen). Age
explains nothing of the residuals (p 0.97): within the conditions it is
not associated with the remaining differences; whether part of the
condition effect is an age effect is the question of [Adding
age](#adding-age).

### Other models

The shifts refitted without sex, without the grouping term and with the
median UMI count:

``` r
sets <- list(current = ~ condition + sex + (1 | cohort), "minus sex" = ~ condition + (1 | cohort),
             "minus (1 | cohort)" = ~ condition + sex, "plus median.umi" = ~ condition + sex + median.umi + (1 | cohort))
cao$checkSensitivity(covariate.sets = sets, verbose = TRUE)
```

    checkSensitivity(): magnitudes from the distance model, significance from gsd (as the stored result; 999 permutations per model)

    Sensitivity of 'condition: PF vs Control' (shift) across 4 models: current [~condition + sex + (1 | cohort)]; minus sex [~condition + (1 | cohort)]; minus (1 | cohort) [~condition + sex]; plus median.umi [~condition + sex + median.umi + (1 | cohort)]
      magnitude: distance model; significance: gsd (adjusted p < 0.05)
      Venous            magnitude stable; significant in all 4 models
      Macrophage        magnitude stable; significant in all 4 models
      AT2               magnitude stable; significant in all 4 models
      Monocyte          magnitude stable; significant in all 4 models
      Secretory         magnitude stable; significant in all 4 models
      Fibroblast        magnitude stable; significant in all 4 models
      Arteriole         magnitude stable; significant in all 4 models
      Dendritic cells   magnitude stable; significant in all 4 models
      Proliferating     magnitude stable; significant in all 4 models
      AT1               magnitude stable; significant in all 4 models
      Capillary         magnitude stable; significant in all 4 models
      Lymphatic         magnitude stable; significant in all 4 models
      T cells           magnitude stable; significant in all 4 models
      Ciliated          magnitude stable; significant in all 4 models
      Pericyte          magnitude near zero (within the relabeling band); significant in all 4 models
      Mesothelial       magnitude near zero (within the relabeling band); significant in all 4 models
      MyoFB - Activated magnitude near zero (within the relabeling band); not significant in any of 4 models
      Basal             magnitude near zero (within the relabeling band); significant in all 4 models
      Myeloid           magnitude driven by sample VUHD071; significant in all 4 models
      PLIN2+ FB         magnitude near zero (within the relabeling band); significant in all 4 models
      Bcells            magnitude near zero (within the relabeling band); significant in all 4 models
      Lymphoid          magnitude driven by sample VUHD072; significant in all 4 models

``` r
cao$plotSensitivity()
```

![](natri_cacoa_files/figure-gfm/plot-sensitivity-1.png)<!-- -->

Every population keeps its result in all four models; the myeloid and
lymphoid shifts are carried mostly by one lung.

The same check for the composition:

``` r
cao$checkSensitivity(analysis = "composition", covariate.sets = sets, verbose = TRUE)
```

    checkSensitivity(): composition loadings refitted under alternative covariate sets and with each sample left out

    Sensitivity of 'condition: PF vs Control' (loading) across 4 models: current [~condition + sex + (1 | cohort)]; minus sex [~condition + (1 | cohort)]; minus (1 | cohort) [~condition + sex]; plus median.umi [~condition + sex + median.umi + (1 | cohort)]
      magnitude: loading (log2, relative to the geometric mean); significance: permutation test (vs the geometric mean) (adjusted p < 0.05)
      Basal             magnitude stable; significant in all 4 models
      AT1               magnitude stable; significant in all 4 models
      AT2               magnitude stable; significant in all 4 models
      Capillary         magnitude stable; significant in all 4 models
      Secretory         magnitude stable; significant in all 4 models
      KRT5-KRT17+       magnitude stable; significant in all 4 models
      Lymphatic         magnitude stable; significant in all 4 models
      MyoFB - Activated magnitude stable; significant in all 4 models
      Mesothelial       magnitude stable; significant in all 4 models
      Arteriole         magnitude stable; significant in all 4 models
      Dendritic cells   magnitude stable; significant in all 4 models
      Lymphoid          magnitude stable; not significant in any of 4 models
      Ciliated          magnitude stable; significant in 3 of 4 models (not with: minus sex)
      Monocyte          magnitude stable; significant in 3 of 4 models (not with: minus (1 | cohort))
      Myeloid           magnitude near zero (within the relabeling band); not significant in any of 4 models
      Pericyte          magnitude near zero (within the relabeling band); not significant in any of 4 models
      Venous            magnitude near zero (within the relabeling band); not significant in any of 4 models
      MyoFB             magnitude near zero (within the relabeling band); not significant in any of 4 models
      PLIN2+ FB         magnitude near zero (within the relabeling band); not significant in any of 4 models
      Fibroblast        magnitude near zero (within the relabeling band); not significant in any of 4 models
      Inflamed          magnitude near zero (within the relabeling band); not significant in any of 4 models
      Bcells            magnitude near zero (within the relabeling band); not significant in any of 4 models
      Macrophage        magnitude near zero (within the relabeling band); not significant in any of 4 models
      T cells           magnitude near zero (within the relabeling band); not significant in any of 4 models
      PNEC              magnitude near zero (within the relabeling band); not significant in any of 4 models
      Proliferating     magnitude near zero (within the relabeling band); not significant in any of 4 models

``` r
cao$plotSensitivity(analysis = "composition")
```

![](natri_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png)<!-- -->

The composition is as stable: eleven cell types are significant in all
four models; the ciliated cells lose significance without sex (on all
111 lungs), the monocytes without the grouping term. Neither the center
nor sex is behind the result.

## Summary

- PF against control, relabeled within centers and adjusted for sex:
  loss of the AT1 and AT2 cells and of endothelium, expansion of the
  basal, `KRT5-KRT17+` and secretory cells, and expression shifts in 22
  of 25 populations, the venous endothelial cells, macrophages and AT2
  cells most.
- The center is the strongest covariate in the data but balanced between
  the arms; the grouping term and the sensitivity analysis show that it
  changes nothing of the result.
- Age is strongly associated with the disease, and 16 controls are
  younger than any patient. Adjusting for age keeps the size of the
  strongest changes but reduces the significant composition changes from
  12 to 5 and the expression shifts from 20 to 16; the lungs of the
  common age range give the same adjusted result, and some unadjusted
  results (the T-cell loading, the T-cell and lymphatic shifts) came
  from the youngest controls.
- IPF and the other interstitial lung diseases differ at most slightly:
  three cell types in composition at the edge of significance, no
  expression shift.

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
     [11] pbmcapply_1.5.1             png_0.1-9                  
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
