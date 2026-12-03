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

- a **grouping term** for a balanced center: with `(1 | cohort)` the
  condition labels are permuted only among lungs of the same center;
- a covariate with **missing values** (sex): the model uses the lungs
  where it is recorded;
- a covariate strongly associated with the condition (age): the results
  with and without it, side by side, and a check that the adjustment
  does not rest on the lungs outside the common age range;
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

Sex is missing for 8 lungs and age for 14; a model with them uses the
lungs with complete values.

``` r
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = d$embedding, graph = d$graph, n.cores = params$n.cores, verbose = FALSE)
cao$setOptions(n.permutations = params$n.permutations, seed = 1)
```

``` r
cao$plotEmbedding(color.by = c("cell.groups", "condition"), size = 0.1, alpha = 0.1)
```

<img src="natri_cacoa_files/figure-gfm/embedding-1.png" width="990" />

AT2 cells come mostly from control lungs; secretory, basal and
`KRT5-KRT17+` cells mostly from PF lungs.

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

<img src="natri_cacoa_files/figure-gfm/plot-design-assoc-1.png" width="770" />

``` r
cao$plotDesign("balance")
```

<img src="natri_cacoa_files/figure-gfm/plot-design-balance-1.png" width="990" />

The subtype refines the condition and cannot be its covariate. Age is
associated with the condition (0.63): 16 of the 37 controls with a
recorded age are younger than the youngest PF lung. The two centers have
the same share of PF lungs, so the center cannot confound the contrast,
though it can add variation.

### What the covariates explain

The covariate screen tests each covariate against the sample-to-sample
expression distances of every cell type, alone (marginal) and next to
the other covariates (partial):

``` r
cao$screenCovariates(covariates = c("condition", "cohort", "sex", "age", "smoking", "ethnicity", "n.cells", "median.umi"))
```

``` r
cao$plotCovariateScreen()
```

<img src="natri_cacoa_files/figure-gfm/plot-screen-1.png" width="990" />

``` r
cao$plotCovariateSummary(mode = "marginal")
```

<img src="natri_cacoa_files/figure-gfm/plot-screen-summary-1.png" width="880" />

The center is the strongest covariate, ahead of the condition; smoking
and age follow, sex and ancestry explain nothing. Next to the other
covariates, age and smoking keep few associations: theirs go with the
condition and the center.

The variance partition: the share of the between-lung variation that
only the condition, the center, sex or age explains:

``` r
cao$plotVariancePartition(c("condition", "cohort", "sex", "age"))
```

<img src="natri_cacoa_files/figure-gfm/plot-varpart-1.png" width="990" />

In most cell types the center explains more than the condition; the
condition explains most in the venous endothelial cells, AT2 cells and
macrophages.

The sample maps: the lungs placed by the distances between their AT2
profiles, all cell types together, and the composition.

``` r
cowplot::plot_grid(
  cao$plotSampleDistances(cell.type = "AT2", color.by = "cohort", shape.by = "condition"),
  cao$plotSampleDistances(color.by = "age", shape.by = "condition"),
  cao$plotSampleDistances(space = "composition", color.by = "cohort", shape.by = "condition"), ncol = 3)
```

<img src="natri_cacoa_files/figure-gfm/plot-sample-maps-1.png" width="990" />

The AT2 profiles separate the lungs by both condition and center; over
all cell types, condition and age order the lungs along the same
direction.

Metadata separation, every column of the sample table on the distances
combined over all cell types:

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

<img src="natri_cacoa_files/figure-gfm/metadata-separation-1.png" width="770" />

### Setting the model

The center enters as a grouping term: rather than a fitted covariate, it
restricts the permutations of the condition labels to lungs of the same
center, so differences between the centers cannot enter the test. Sex is
a covariate.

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

The model uses the 103 lungs with a recorded sex.

## Composition

### Cluster-based

``` r
cao$estimateComposition()
cao$plotComposition()
```

<img src="natri_cacoa_files/figure-gfm/composition-1.png" width="825" />

Thirteen cell types change: AT1 and AT2 cells are lost, the capillary,
lymphatic and arteriole endothelium and the monocytes decline, and the
basal, secretory and `KRT5-KRT17+` cells expand.

``` r
cao$plotContrastTree()
```

<img src="natri_cacoa_files/figure-gfm/contrast-tree-1.png" width="990" />

The first balance of the contrast tree (most of the change) separates
the alveolar epithelium and the populations that decline with it from
the rest; a second isolates the expansion of the airway-type epithelium.

``` r
cao$plotCodaCellTypes(value = "predicted")
```

<img src="natri_cacoa_files/figure-gfm/predicted-proportions-1.png" width="990" />

The lungs’ own proportions of the cell types that change most (open
symbols: lungs without the cell type):

``` r
cao$plotCompositionSamples(n.top = 8, shape.by = "sex")
```

<img src="natri_cacoa_files/figure-gfm/composition-samples-1.png" width="990" />

Each change is a shift of a broad distribution. Many lungs of either
condition have no `KRT5-KRT17+` cells, and most controls few basal
cells; the model treats absent cell types with a pseudocount.

### Cluster-free

The density map asks the composition question without the annotation, in
diffusion neighborhoods of the cell graph:

``` r
cao$estimateDensityMap()
cao$plotDensityMap()
```

<img src="natri_cacoa_files/figure-gfm/density-1.png" width="990" />

AT1 and AT2 cells lose density; secretory, basal, ciliated and
mesothelial cells gain it. Within the immune compartment part of the
macrophages loses density while the dendritic and proliferating cells
gain it: changes within populations that the cluster-based composition
does not see.

## Expression shifts

### Cluster-based

The size of each cell type’s shift from the distances between the lungs’
pseudobulk profiles, its significance from gsd; the margin counts the
genes changed at a gene-level FDR of 10 %.

``` r
cao$estimateExpressionShifts()
cao$plotExpressionShifts()
```

<img src="natri_cacoa_files/figure-gfm/plot-shifts-1.png" width="825" />

22 of 25 populations shift, the venous endothelial cells, macrophages
and AT2 cells most. The pericyte, basal and `PLIN2+ FB` estimates are
wide: few control lungs have enough of these cells.

The genes behind the shifts of the cell types that change most:

``` r
cao$plotExpressionShiftGenes()
```

<img src="natri_cacoa_files/figure-gfm/shift-genes-1.png" width="605" />

The dispersion change (`effect = "var"`): are the PF lungs more
different from each other than the controls?

``` r
cao$plotExpressionShifts(effect = "var")
```

<img src="natri_cacoa_files/figure-gfm/plot-var-1.png" width="825" />

They are, in the populations that change most (venous endothelium,
macrophages, secretory and AT2 cells). The AT2 cells in detail:

``` r
cao$plotShiftDetail("AT2")
```

<img src="natri_cacoa_files/figure-gfm/plot-shift-detail-1.png" width="990" />

### Cluster-free

The expression-shift map tests every neighborhood with the same per-gene
statistic:

``` r
cao$estimateShiftMap()
cao$plotShiftMap()
```

<img src="natri_cacoa_files/figure-gfm/shift-map-1.png" width="990" />

The disease shifts expression throughout the lung, most in the
monocytes, macrophages and dendritic cells.

Both maps per cell type, by a group-level permutation test of the type’s
mean statistic:

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

<img src="natri_cacoa_files/figure-gfm/map-summary-1.png" width="990" />

Every population shifts on the expression map. The density summary
agrees with most of the composition; the decline of the capillary,
arteriole, lymphatic and monocyte populations is not significant on the
map.

## Differential expression and its function

Differential expression asks which genes change, so that the change can
be interpreted; its counts follow the statistical power, which is why
the shift plot shows them only as a margin. Pseudobulk limma-voom on the
same model, with a random intercept per center; the ten strongest genes
of the AT2 cells:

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

<img src="natri_cacoa_files/figure-gfm/plot-de-counts-1.png" width="990" />

``` r
cao$plotVolcano(cell.types = "AT2")
```

<img src="natri_cacoa_files/figure-gfm/plot-volcano-1.png" width="660" />

The most genes change in the AT2 cells, the venous endothelial cells,
macrophages and monocytes, the populations with the largest shifts.
Among the AT2 increases are SOX4 and SCGB3A1, markers of the
transitional epithelial states of fibrotic lungs.

Gene-set enrichment (GSEA over the GO biological processes) on the genes
of each cell type ranked by their signed DE z-score, the enriched terms
grouped into clusters:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="natri_cacoa_files/figure-gfm/plot-gsea-up-1.png" width="990" />

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="natri_cacoa_files/figure-gfm/plot-gsea-down-1.png" width="990" />

``` r
cao$plotEnrichment(cell.type = "AT2", name = "GSEA", genes = "up", n = 15)
```

<img src="natri_cacoa_files/figure-gfm/plot-gsea-at2-1.png" width="990" />

Up in PF: adhesion, migration and morphogenesis in nearly every
population, most in the AT2 and proliferating cells. Down: translation,
mitochondrial gene expression and metabolism, most in the AT2, secretory
and fibroblast populations.

## Adding age

The controls are younger than the patients. Here we compare the model
without age to the model with age, on the 97 lungs with a recorded sex
and age, and then repeat the comparison on the lungs within the common
age range.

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

We fit the composition and the expression shifts of the four models (all
lungs and the common age range, without and with age), and the two
cluster-free maps for all lungs without and with age:

``` r
models <- list(plain = ~ condition + sex + (1 | cohort), age = ~ condition + sex + age + (1 | cohort))
ranges <- list(all = complete, common = common)
for (r in names(ranges)) for (m in names(models)) {
  nm <- paste(r, m, sep = ".")
  cao$excludeSamples(setdiff(rownames(meta), ranges[[r]]))
  cao$setModel(models[[m]], test = "condition", verbose = FALSE)
  cao$estimateComposition(name = paste0("coda.", nm))
  cao$estimateExpressionShifts(name = paste0("shifts.", nm))
  if (r == "all") { cao$estimateDensityMap(name = paste0("density.", nm)); cao$estimateShiftMap(name = paste0("map.", nm)) }
}
cao$excludeSamples(NULL)
cao$setModel(~ condition + sex + (1 | cohort), test = "condition", verbose = FALSE)
```

The composition on all 97 lungs, without (left) and with (right)
adjustment for age:

``` r
cao$plotComposition(name = c("coda.all.plain", "coda.all.age"),
                    title = c("~ condition + sex + (1 | cohort)", "~ condition + sex + age + (1 | cohort)"))
```

<img src="natri_cacoa_files/figure-gfm/age-composition-1.png" width="990" />

The expression shifts, without (left) and with (right) adjustment for
age:

``` r
cao$plotExpressionShifts(name = c("shifts.all.plain", "shifts.all.age"),
                         title = c("~ condition + sex + (1 | cohort)", "~ condition + sex + age + (1 | cohort)"))
```

<img src="natri_cacoa_files/figure-gfm/age-shifts-1.png" width="990" />

The cluster-free maps (adjusted z-scores) without (left) and with
(right) adjustment for age: density (top) and expression shifts
(bottom):

``` r
cowplot::plot_grid(cao$plotDensityMap(name = "density.all.plain", panels = "z.adj", titles = c(z.adj = "density, unadjusted for age")),
                   cao$plotDensityMap(name = "density.all.age", panels = "z.adj", cell.groups = NULL, titles = c(z.adj = "density, adjusted for age")),
                   cao$plotShiftMap(name = "map.all.plain", panels = "z.adj", titles = c(z.adj = "expression shift, unadjusted for age")),
                   cao$plotShiftMap(name = "map.all.age", panels = "z.adj", cell.groups = NULL, titles = c(z.adj = "expression shift, adjusted for age")), ncol = 2)
```

<img src="natri_cacoa_files/figure-gfm/age-maps-1.png" width="990" />

Adjusting for age leaves the strongest changes (AT1, AT2, basal and
`KRT5-KRT17+` cells, the arterioles) at about the same size but widens
every interval, because age absorbs part of the variation associated
with the condition. Of the 12 significant cell types in the composition,
5 remain: the secretory, ciliated, mesothelial, dendritic, capillary,
lymphatic and activated myofibroblast changes lose significance, and the
T-cell loading moves from about zero to positive. Of the 20 significant
expression shifts, 16 remain (the T cells, lymphatic, mesothelial and
`PLIN2+ FB` cells lose significance). On the maps the ciliated and
macrophage regions of the density map are no longer significant, and
neither are the T and lymphoid cells on the expression-shift map.

Does the adjusted result rest on the young controls, compared with the
patients only through the fitted age trend? The number of significant
cell types in the four models:

``` r
nsig <- function(prefix) sapply(paste(rep(names(ranges), each = 2), names(models), sep = "."), function(nm) {
  r <- cao$test.results[[paste0(prefix, nm)]]
  if (prefix == "coda.") sum(codaLoadingsTable(r)$padj < 0.05, na.rm = TRUE) else sum(r$results$padj[r$results$effect == "shift"] < 0.05, na.rm = TRUE)
})
rbind(composition = nsig("coda."), expression.shifts = nsig("shifts."))
```

                      all.plain all.age common.plain common.age
    composition              12       5            8          5
    expression.shifts        20      16           16         16

The cell types whose composition result differs between the four models
(log2 loadings, adjusted p):

``` r
mn <- paste(rep(names(ranges), each = 2), names(models), sep = ".")
tab <- lapply(mn, function(nm) { t <- codaLoadingsTable(cao$test.results[[paste0("coda.", nm)]]); t[match(levels(d$cell.groups), t$celltype), ] })
L <- sapply(tab, `[[`, "loading"); P <- sapply(tab, `[[`, "padj"); dimnames(L) <- dimnames(P) <- list(levels(d$cell.groups), mn)
differ <- apply(P < 0.05, 1, function(x) length(unique(x[!is.na(x)])) > 1)
knitr::kable(cbind(L[differ, ], P[differ, ]), digits = c(rep(2, 4), rep(3, 4)), col.names = c(paste("loading", mn), paste("padj", mn)))
```

|  | loading all.plain | loading all.age | loading common.plain | loading common.age | padj all.plain | padj all.age | padj common.plain | padj common.age |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Capillary | -1.58 | -1.33 | -1.60 | -1.42 | 0.004 | 0.103 | 0.023 | 0.105 |
| Ciliated | 1.11 | 0.77 | 0.90 | 0.71 | 0.036 | 0.319 | 0.235 | 0.405 |
| Dendritic cells | 1.06 | 0.57 | 0.89 | 0.64 | 0.004 | 0.506 | 0.149 | 0.405 |
| Lymphatic | -1.08 | -0.96 | -1.07 | -0.98 | 0.011 | 0.103 | 0.050 | 0.131 |
| Mesothelial | 1.14 | 1.18 | 0.93 | 1.08 | 0.020 | 0.101 | 0.181 | 0.146 |
| MyoFB - Activated | 1.07 | 1.23 | 1.11 | 1.19 | 0.026 | 0.103 | 0.099 | 0.127 |
| Secretory | 1.52 | 1.14 | 1.27 | 1.04 | 0.001 | 0.064 | 0.022 | 0.105 |

On the common age range the adjusted result is the same as on all lungs
(5 cell types), so the adjustment does not rest on the young controls.
Without age, the common range already loses the ciliated, dendritic,
mesothelial and activated myofibroblast changes: these came from the
young controls. The capillary and secretory changes hold on the common
range without age and fade only with it: here these data cannot tell
disease from age.

### Age among the controls

Do the controls alone show the age trends that the adjustment removes?
We fit age per decade among the 37 controls and compare it with what it
predicts over the age difference between the groups (the eight cell
types with the strongest trend):

``` r
controls <- intersect(complete, rownames(meta)[meta$condition == "Control"])
cao$excludeSamples(setdiff(rownames(meta), controls))
cao$setModel(~ age + sex + (1 | cohort), test = "age", numeric.step = 10, verbose = FALSE)
cao$estimateComposition(name = "coda.controls.age")
gap <- diff(tapply(meta[complete, "age"], meta[complete, "condition"], mean)) / 10   # PF minus control mean age, in decades
lc <- codaLoadingsTable(cao$test.results$coda.controls.age); lc <- lc[match(levels(d$cell.groups), lc$celltype), ]
tc <- data.frame(per.decade = lc$loading, padj = lc$padj, predicted.from.age.gap = lc$loading * gap,
                 PF.without.age = L[, "all.plain"], PF.with.age = L[, "all.age"], row.names = levels(d$cell.groups))
knitr::kable(head(tc[order(-abs(tc$per.decade)), ], 8), digits = 2)
```

|             | per.decade | padj | predicted.from.age.gap | PF.without.age | PF.with.age |
|:------------|-----------:|-----:|-----------------------:|---------------:|------------:|
| T cells     |      -0.37 | 0.94 |                  -0.62 |          -0.13 |        0.78 |
| Lymphoid    |      -0.24 | 0.94 |                  -0.40 |          -0.98 |       -0.33 |
| Basal       |       0.22 | 0.94 |                   0.37 |           3.15 |        2.85 |
| KRT5-KRT17+ |      -0.21 | 0.94 |                  -0.35 |           1.64 |        1.88 |
| Fibroblast  |       0.21 | 0.94 |                   0.34 |           0.36 |        0.21 |
| Arteriole   |       0.20 | 0.94 |                   0.33 |          -0.92 |       -1.16 |
| Bcells      |      -0.20 | 0.94 |                  -0.33 |          -0.09 |        0.18 |
| PNEC        |      -0.18 | 0.94 |                  -0.30 |          -0.06 |       -0.18 |

``` r
cao$excludeSamples(NULL)
cao$setModel(~ condition + sex + (1 | cohort), test = "condition", verbose = FALSE)
```

No cell type changes significantly with age among so few lungs, but the
strongest trends point the way the adjustment moves the PF loadings: the
T and lymphoid cells decline with age among the controls, and the
adjustment raises their PF loadings; the arterioles rise with age, and
the adjustment lowers theirs.

## IPF against the other interstitial lung diseases

Here we compare IPF with the other interstitial lung diseases. The
controls stay in the model as a third level of the subtype, but the
permutations exchange the subtype labels only among the PF lungs.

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
cao$estimateExpressionShifts(name = "shifts.subtype")
cowplot::plot_grid(cao$plotComposition(name = "coda.subtype", title = "composition"),
                   cao$plotExpressionShifts(name = "shifts.subtype", title = "expression shifts"), ncol = 2)
```

<img src="natri_cacoa_files/figure-gfm/subtype-1.png" width="990" />

``` r
cao$setModel(~ condition + sex + (1 | cohort), test = "condition", verbose = FALSE)
```

Three cell types differ in composition at the edge of significance (the
PNEC and myeloid cells higher, the AT1 cells lower in IPF), and no
population shifts in expression. The other interstitial lung diseases
are a mixture of diagnoses; with 36 against 26 lungs (those with a
recorded sex) these data detect at most small differences.

## Robustness

### Single lungs

How much each lung moves each shift when it is left out, in jackknife
standard errors. A dark cell marks a lung that carries much of a cell
type’s estimate:

``` r
cao$plotSampleInfluence()
```

<img src="natri_cacoa_files/figure-gfm/plot-influence-1.png" width="990" />

No lung moves a shift by more than about one standard error, except in
the sparsely measured populations (basal, myeloid, `PLIN2+ FB`,
activated myofibroblasts, pericytes), where a few lungs carry much of
the estimate.

The fit diagnostics show each lung’s distance from the model’s fit
(left) and its influence on the estimate (right), per cell type. What to
look for: a column where the lungs of one condition are systematically
redder means that condition fits worse, that is, it is more dispersed
(the `var` effect above); a row that is red across many cell types marks
a lung that is unusual as a whole; a block of rows marks a covariate not
in the model. Here the rows are ordered by condition:

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "condition")
```

<img src="natri_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png" width="990" />

The PF lungs are redder than the controls in the macrophage, AT2,
secretory and venous columns: they lie further from their fitted
position, the dispersion effect seen above. The strongest influences are
those of single control lungs in sparsely measured populations (basal,
myeloid, `PLIN2+ FB`).

For the composition, with the rows ordered by center, which is not a
fitted covariate:

``` r
cao$plotFitDiagnostics("composition", color.by = "cohort")
```

<img src="natri_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png" width="990" />

No block of rows marks a center, a few lungs lie beyond three residuals
in single cell types, and no lung moves a loading by a standard error:
the composition result does not rest on single lungs.

The sample distances that remain after the fixed part of the model
(condition and sex) is accounted for, colored by covariates not in the
model:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "cohort", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "smoking", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "age", shape.by = "condition"), ncol = 3)
```

<img src="natri_cacoa_files/figure-gfm/residual-maps-1.png" width="990" />

The center still structures the residuals: as a grouping term it is not
fitted, but the permutations stay within centers, so its differences do
not enter the comparison. Age explains nothing of the residuals.

### Other models

The shifts and the composition refitted without sex, without the
grouping term and with the median UMI count:

``` r
sets <- list(current = ~ condition + sex + (1 | cohort), "minus sex" = ~ condition + (1 | cohort),
             "minus (1 | cohort)" = ~ condition + sex, "plus median.umi" = ~ condition + sex + median.umi + (1 | cohort))
cao$checkSensitivity(covariate.sets = sets, verbose = FALSE)
cao$checkSensitivity(analysis = "composition", covariate.sets = sets, verbose = FALSE)
```

``` r
cao$plotSensitivity()
```

<img src="natri_cacoa_files/figure-gfm/plot-sensitivity-1.png" width="990" />

``` r
cao$plotSensitivity(analysis = "composition")
```

<img src="natri_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png" width="990" />

Every population keeps its expression result in all four models, and the
composition is as stable: neither the center nor sex is behind the
result.

## Summary

- PF against control, with permutations within centers and adjustment
  for sex: loss of the AT1 and AT2 cells and of endothelium, expansion
  of the basal, `KRT5-KRT17+` and secretory cells, and expression shifts
  in 22 of 25 populations.
- The center is the strongest covariate in the data but balanced between
  the arms, and changes nothing of the result.
- Adjusting for age keeps the strongest changes but makes fewer
  significant; the lungs of the common age range give the same adjusted
  result, and some unadjusted results came from the youngest controls.
- IPF and the other interstitial lung diseases differ at most slightly.
