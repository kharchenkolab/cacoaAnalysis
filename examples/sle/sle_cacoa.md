Lupus PBMC: SLE against healthy donors, covariates and a processing
cohort (Perez et al. 2022)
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
- [What the covariates change](#what-the-covariates-change)
- [Flare against managed disease](#flare-against-managed-disease)
- [Robustness](#robustness)
- [Summary](#summary)
- [Session info](#session-info)

Perez et al. (2022, Science) profiled peripheral blood mononuclear cells
(PBMC) of 162 patients with systemic lupus erythematosus (SLE) and 99
healthy donors by multiplexed scRNA-seq. The data come from CELLxGENE
with the authors’ annotation (11 populations), at most 600 cells per
donor: 156,456 cells of 261 donors. The donors were processed in four
cohorts (`C1`-`C4`); the study records their ancestry, sex and age and,
for the patients, the disease state at sampling (`flare`, `managed`,
`treated`).

What this notebook shows beyond the quick start:

- a large cohort with **covariates and a processing cohort**: age and
  ancestry adjusted for, the cohort as a grouping term, and which
  results depend on that choice;
- a contrast that **cannot be separated from the processing cohort**
  (flare against managed disease), and how the model report and a check
  on the healthy donors show it;
- differential expression and its functional interpretation (the
  interferon signature of SLE), next to the expression shifts.

``` r
library(cacoa)
```

## Initialization

`prepare_sle_inputs.R` (next to this notebook) builds the input from a
Harmony-aligned Seurat object of the data: raw counts, the authors’
annotation, the kNN graph and UMAP of the Harmony embedding, and the
sample table (per donor the condition, disease state, processing cohort,
ancestry, sex, age, the number of cells and the median UMI count per
cell).

``` r
d <- readRDS(params$inputs)
summary(d$sample.meta)
```

       condition   disease_state cohort               ethnicity       sex     
     Healthy: 99   healthy: 99   C1: 38   African American :  3   female:244  
     SLE    :162   managed:146   C2:121   Asian            :107   male  : 17  
                   flare  : 13   C3: 24   European American:149               
                   treated:  3   C4: 78   Hispanic or Latin:  2               
                                                                              
                                                                              
          age           n.cells        median.umi    
     Min.   :20.00   Min.   :456.0   Min.   : 740.5  
     1st Qu.:29.00   1st Qu.:600.0   1st Qu.:1813.5  
     Median :37.00   Median :600.0   Median :2147.5  
     Mean   :41.16   Mean   :599.4   Mean   :2156.2  
     3rd Qu.:53.00   3rd Qu.:600.0   3rd Qu.:2488.5  
     Max.   :83.00   Max.   :600.0   Max.   :3858.5  

``` r
table(d$sample.meta$condition, d$sample.meta$cohort)
```

             
               C1  C2  C3  C4
      Healthy  38  12   7  42
      SLE       0 109  17  36

Cohort `C1` holds only healthy donors, and nearly all patients are in
`C2` and `C4`. Women are 244 of the 261 donors.

``` r
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = d$embedding, graph = d$graph, n.cores = params$n.cores, verbose = FALSE)
cao$setOptions(n.permutations = params$n.permutations, seed = 1)
cao$sample.groups.palette <- c(Healthy = "#4575b4", SLE = "#d73027")
```

``` r
cao$plotEmbedding(color.by = c("cell.groups", "condition"), size = 0.1, alpha = 0.1, font.size = c(2, 3))
```

![](sle_cacoa_files/figure-gfm/embedding-1.png)<!-- -->

The embedding separates the monocytes (classical `cM`, non-classical
`ncM`) and conventional dendritic cells (`cDC`), the CD4 and CD8 T cells
(`T4`, `T8`), the NK and B cells, and small groups of plasmablasts
(`PB`), plasmacytoid dendritic cells (`pDC`), proliferating lymphocytes
(`Prolif`) and progenitors (`Progen`).

## The model

### The design

``` r
print(cao$checkDesign(test = "condition"))
```

    Design check: 261 samples, 8 covariates, test variable 'condition'
      association with 'condition': disease_state 1.00, cohort 0.65, ethnicity 0.27, age 0.22, sex 0.13, median.umi 0.11, n.cells 0.08
      Error (1):
        - 'condition' is fully determined by 'disease_state' (each disease_state contains one condition): the condition effect cannot be separated from disease_state -> do not adjust for 'disease_state', or test it instead
      Warning (2):
        - 'disease_state' is strongly associated with 'condition' (1.00): adjusting for it estimates the condition effect not explained by disease_state -> consider reporting both models (cao$checkSensitivity())
        - 'cohort' is strongly associated with 'condition' (0.65): adjusting for it estimates the condition effect not explained by cohort -> consider reporting both models (cao$checkSensitivity())
      Note (9):
        - 'disease_state' and 'cohort' are associated (0.60) -> adjusting for both estimates each one's unique contribution only
        - 'disease_state' and 'ethnicity' are associated (0.32) -> adjusting for both estimates each one's unique contribution only
        - 'cohort' and 'ethnicity' are associated (0.31) -> adjusting for both estimates each one's unique contribution only
        - 'disease_state' and 'age' are associated (0.33) -> adjusting for both estimates each one's unique contribution only
        - 'cohort' and 'age' are associated (0.36) -> adjusting for both estimates each one's unique contribution only
        - 'cohort' and 'median.umi' are associated (0.61) -> adjusting for both estimates each one's unique contribution only
        - 1 empty cell(s) in condition x cohort -> the design is unbalanced; a marginal contrast cannot average over empty cells
        - 2 cell(s) of condition x ethnicity hold a single sample -> estimates in those cells rest on one sample
        - 1 empty cell(s) in condition x ethnicity -> the design is unbalanced; a marginal contrast cannot average over empty cells

``` r
cao$plotDesign("balance")
```

![](sle_cacoa_files/figure-gfm/plot-design-balance-1.png)<!-- -->

``` r
cao$plotDesign("associations")
```

![](sle_cacoa_files/figure-gfm/plot-design-assoc-1.png)<!-- -->

`disease_state` is defined only for the patients and determines the
condition: it is the variable of a second contrast, not a covariate of
this one. The processing cohort is associated with the condition (`C1`
holds only healthy donors) and with age and ancestry: the cohorts differ
in whom they recruited.

### What the covariates explain

``` r
cao$screenCovariates(covariates = c("condition", "cohort", "ethnicity", "sex", "age", "median.umi"), n.permutations = 199)
cao$test.results$covariate.screen
```

    Covariate screen: 6 covariates x 8 cell types, marginal + partial mode, permutation p-values (199 permutations)
      not screened (fewer than 6 samples): pDC
    Associated with expression in >= 2 cell types (partial, FDR 5%): cohort (8 types, global p 0.005), median.umi (8 types, global p 0.005), condition (7 types, global p 0.005), ethnicity (7 types, global p 0.005), sex (7 types, global p 0.005), age (6 types, global p 0.005)
    Associated with sample dispersion: cohort (7 types), median.umi (5 types), condition (4 types), ethnicity (2 types), sex (2 types), age (4 types)
    Strongly tied to 'condition' (possible over-adjustment): cohort (0.65)
    all cell types (partial, FDR 5%): cohort (adj. R2 0.09), median.umi (adj. R2 0.02), condition (adj. R2 0.02), ethnicity (adj. R2 0.01), age (adj. R2 0.01), sex (adj. R2 0.00)
    composition (partial, FDR 5%): condition (adj. R2 0.02), cohort (adj. R2 0.01), ethnicity (adj. R2 0.01), age (adj. R2 0.01)
    Suggested model: ~condition + ethnicity + sex + age + median.umi   (not applied; see cao$setModel())
    Note: constant within a cell type (not tested there): condition/sex in Prolif

``` r
cao$plotCovariateScreen()
```

![](sle_cacoa_files/figure-gfm/plot-screen-1.png)<!-- -->

``` r
cao$plotCovariateSummary()
```

![](sle_cacoa_files/figure-gfm/plot-screen-summary-1.png)<!-- -->

The variance partition: the part of each cell type’s between-donor
variation that only the condition, the cohort, the ancestry or the age
explains, and the shared part.

``` r
cao$plotVariancePartition(c("condition", "cohort", "ethnicity", "age"))
```

![](sle_cacoa_files/figure-gfm/plot-varpart-1.png)<!-- -->

The processing cohort is associated with the expression of every
screened cell type and explains far more of the between-donor variation
than the condition: about 14 % against 3 % in the CD4 T cells, 11 %
against 4 % in the classical monocytes. Ancestry, age and sex explain a
percent or two each. The median UMI count per cell differs between the
cohorts (association 0.61) and is associated with expression in its own
right.

Metadata separation: every column of the sample table against the
expression distances combined over all cell types (the screen’s “all
cell types” row, each column alone):

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

![](sle_cacoa_files/figure-gfm/metadata-separation-1.png)<!-- -->

The sample maps place the donors by the distances of their profiles: the
classical monocytes, all cell types together, and the composition; color
is the cohort, shape the condition.

``` r
cowplot::plot_grid(cao$plotSampleDistances(cell.type = "cM", color.by = "cohort", shape.by = "condition"),
                   cao$plotSampleDistances(color.by = "cohort", shape.by = "condition"),
                   cao$plotSampleDistances(space = "composition", color.by = "cohort", shape.by = "condition"), ncol = 3)
```

![](sle_cacoa_files/figure-gfm/plot-sample-maps-1.png)<!-- -->

On the expression maps the cohort explains 17-18 % of the distances and
the condition 6-8 %: the donors group by cohort first (`C1` and `C4`
apart from `C2`), and within a cohort by condition. The composition is
much less structured by the cohort (4 %).

### Setting the model

The model adjusts for age and ancestry and treats the cohort as a
grouping term: `(1 | cohort)` is not fitted, it restricts the relabeling
of the condition to within cohorts, so that no cohort difference can
enter the null distribution as a condition effect. Sex is left out (17
men) and so is the median UMI count; the sensitivity analysis adds them.

``` r
cao$setModel(~ condition + age + ethnicity + (1 | cohort), test = "condition")
cao$model
```

    Model: ~condition + age + ethnicity + (1 | cohort)      dispersion: ~condition
           grouping term (1 | cohort): not fitted; the tested variable is exchanged within its levels
    Test: condition: SLE vs Healthy  (reference 'Healthy': matched a control-like name; to change: test = "condition: Healthy vs SLE")
           adjusted for age, ethnicity; permutations: block within 9 strata (> 10 million distinct); 220 of 261 samples can change their value; smallest p-value 0.001
           shift > 0: SLE samples differ from Healthy samples in a common direction, beyond within-group variability
    Samples: 261 used.   Issues: 2 notes
      note: test 'condition: SLE vs Healthy': continuous covariate(s) age with grouping variable(s) cohort: the rows of the design are exchanged within the groups (the covariate moves with the tested variable; approximate)
      note: 'cohort': 1 of 4 levels hold one value of 'condition'; their samples keep it in every relabeling (220 of 261 samples can change their value)

The condition is exchanged within the cohorts, and within each cohort
among donors of the same ancestry (9 strata). The 38 healthy donors of
`C1` and the 3 African American patients of `C3` are in strata that hold
only one condition and keep their label, so 220 of the 261 donors can
change their value. Age is continuous, so the exchange of the rows of
the design within cohorts is approximate (the note says so).

## Composition

### Cluster-based

``` r
cao$estimateComposition()
cao$plotComposition()
```

![](sle_cacoa_files/figure-gfm/composition-1.png)<!-- -->

The classical monocytes and proliferating cells expand in SLE (adjusted
p 0.0004), the non-classical monocytes too (0.028); the CD4 T cells
(0.0004), B cells (0.012) and NK cells (0.022) contract. The
plasmacytoid dendritic cells (`pDC`) point down but do not pass (0.082).

``` r
cao$plotContrastTree()
```

![](sle_cacoa_files/figure-gfm/contrast-tree-1.png)<!-- -->

``` r
cao$plotCodaCellTypes(value = "predicted")
```

![](sle_cacoa_files/figure-gfm/predicted-proportions-1.png)<!-- -->

The donors’ own proportions, for the cell types with the smallest
p-values:

``` r
cao$plotCompositionSamples(n.top = 8)
```

![](sle_cacoa_files/figure-gfm/composition-samples-1.png)<!-- -->

The changes are shifts of broad distributions, not of a few donors: the
patients’ classical-monocyte fractions overlap those of the healthy
donors over most of their range.

### Cluster-free

``` r
cao$estimateDensityMap()
cao$plotDensityMap()
```

![](sle_cacoa_files/figure-gfm/density-1.png)<!-- -->

The density map agrees with the composition: the classical monocytes
gain density, most of the CD4 T cells lose it (outlined: the regions
called at FDR 10 %).

## Expression shifts

### Cluster-based

``` r
cao$estimateExpressionShifts()
cao$test.results$expression.shifts
```

    Expression shifts: condition: SLE vs Healthy; adjusted for age, ethnicity; 999 block permutations (smallest p 0.001-0.17); statistic gsd
     celltype   n n.mag shift padj.shift  var padj.var total padj.total
           cM 261   261  0.17     0.0014 0.30   0.0012  0.31      0.001
           T4 261   261  0.17     0.0014 0.40   0.0012  0.35      0.001
          ncM 249   224  0.12     0.0014 0.21   0.0012  0.20      0.001
           T8 261   261  0.10     0.0014 0.30   0.0012  0.22      0.001
            B 254   248  0.09     0.0014 0.19   0.0012  0.17      0.001
          cDC 203    99  0.07     0.0014 0.11   0.0080  0.12      0.001
           NK 252   247  0.07     0.0014 0.14   0.0012  0.12      0.001
           PB   8    NA    NA     0.3100   NA       NA    NA         NA
          pDC  29    NA    NA     0.2900   NA       NA    NA         NA
       Prolif  76    NA    NA     0.0050   NA       NA    NA         NA
      8 of 10 cell types with a significant shift (BH 5%); global p: shift 0.001, var 0.001, total 0.001
      tested without a magnitude (fewer than 2 samples per level with >= 10 cells): PB, pDC, Prolif
      not tested: Progen
      (normalized effects; full tables in $results and $wide)

``` r
cao$plotExpressionShifts()
```

![](sle_cacoa_files/figure-gfm/plot-shifts-1.png)<!-- -->

All seven major populations shift (adjusted p 0.0014), and so do the
proliferating cells (0.005); the plasmablasts and plasmacytoid dendritic
cells do not (0.31 and 0.29), and they, like the proliferating cells,
have too few donors with 10 or more cells for a magnitude. The classical
monocytes and CD4 T cells shift most (normalized shift 0.17), the
conventional dendritic cells and NK cells least (0.07). The margin
counts the genes changed at a gene-level FDR of 10 %: from 422 in `cDC`
to about 1,600-1,700 in `cM` and `T4`.

The genes behind the shifts of the cell types that change most (dots:
changed at a gene-level FDR of 10 %):

``` r
cao$plotExpressionShiftGenes()
```

![](sle_cacoa_files/figure-gfm/shift-genes-1.png)<!-- -->

The dispersion effect asks whether the patients differ more from each
other than the healthy donors do:

``` r
cao$plotExpressionShifts(effect = "var")
```

![](sle_cacoa_files/figure-gfm/plot-var-1.png)<!-- -->

They do, in all seven populations, most in the CD4 T cells (log2 ratio
of the spreads 0.40) and least in the conventional dendritic cells
(0.11): beyond the common shift, the patients vary more among
themselves.

``` r
cao$plotShiftDetail("cM")
```

![](sle_cacoa_files/figure-gfm/plot-shift-detail-1.png)<!-- -->

The detail of the classical monocytes: the donors on the adjusted
distances (left), the distances between pairs of donors within each
condition and between them (middle), and each donor’s dispersion
(right). Pairs of patients are about as different as pairs of a patient
and a healthy donor, and both more than pairs of healthy donors: the
shift and the larger spread of the patients together make the total
difference.

### Cluster-free

``` r
cao$estimateShiftMap()
cao$plotShiftMap(font.size = c(2, 3))
```

![](sle_cacoa_files/figure-gfm/shift-map-1.png)<!-- -->

The shift map calls nearly every cell: the expression change of SLE
reaches every population, so the map adds no localization beyond the
cell-type test here.

Per cell type, the maps are summarized by a group-level permutation test
of the type’s mean statistic: the density map (left) and the shift map
(right).

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

![](sle_cacoa_files/figure-gfm/map-summary-1.png)<!-- -->

The shift summaries are significant for all eleven populations. The
density summaries largely repeat the composition (proliferating cells
and monocytes gain, CD4 T and B cells lose density) and differ from it
for two cell types: the CD8 T cells lose density although their loading
is not significant, and the NK cells, depleted in the composition, show
no significant density change.

## Differential expression and its function

Pseudobulk limma-voom on the same model. The grouping term enters limma
as a random intercept per cohort: one correlation between the donors of
a cohort, shared by the genes of a cell type and estimated from them.

``` r
cao$estimateDEPerCellType(test = "limma-voom")
head(cao$test.results$de[["cM"]]$res[, c("Gene", "log2FoldChange", "pvalue", "padj", "CellFrac")], 10)
```

             Gene log2FoldChange       pvalue         padj  CellFrac
    EIF4B   EIF4B     -0.7176847 3.455824e-16 1.015948e-12 0.2553043
    EPSTI1 EPSTI1      1.7741498 5.035678e-16 1.015948e-12 0.2696989
    BST2     BST2      0.6807074 1.853380e-15 2.492796e-12 0.4463884
    IFITM3 IFITM3      1.7583779 2.489292e-15 2.511073e-12 0.6339062
    ANXA2   ANXA2      0.3692743 3.473610e-15 2.803203e-12 0.6357669
    CHMP5   CHMP5      0.7801999 4.594726e-15 3.089953e-12 0.1954775
    LAP3     LAP3      0.9814583 9.175027e-15 5.242554e-12 0.2858767
    MT2A     MT2A      1.2217584 1.039416e-14 5.242554e-12 0.5744670
    IRF7     IRF7      1.1912429 1.709928e-14 7.666176e-12 0.1875436
    LY6E     LY6E      1.4972449 2.725103e-14 1.099579e-11 0.5856054

``` r
cao$plotDECounts()
```

![](sle_cacoa_files/figure-gfm/plot-de-counts-1.png)<!-- -->

The classical monocytes have the most DE genes (about 1,100), the
conventional dendritic cells the fewest (about 70). The counts follow
the number of cells and donors per type as much as the size of the
change, which is why the shift plot shows them only as a margin.

``` r
cao$plotVolcano(cell.types = "cM")
```

![](sle_cacoa_files/figure-gfm/plot-volcano-1.png)<!-- -->

Most of the top genes of the classical monocytes are
interferon-stimulated (EPSTI1, IFITM3, IRF7, LY6E, ISG15, IFI6, IFI44,
IFI44L): the interferon signature known from SLE blood, a positive
control for the analysis.

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](sle_cacoa_files/figure-gfm/plot-gsea-up-1.png)<!-- -->

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

![](sle_cacoa_files/figure-gfm/plot-gsea-down-1.png)<!-- -->

The top terms of the classical monocytes:

``` r
cao$plotEnrichment(cell.type = "cM", name = "GSEA", genes = "up", n = 15)
```

![](sle_cacoa_files/figure-gfm/plot-gsea-cm-1.png)<!-- -->

In every population the leading increased terms are the antiviral and
interferon responses (defense response to virus, negative regulation of
viral genome replication, type I interferon), strongest in the
monocytes. The leading decreased term is cytoplasmic translation,
followed by ribosome biogenesis, in every population except the
conventional dendritic cells, where it is weak.

## What the covariates change

The same contrast without covariates and without the grouping term,
stored under separate names:

``` r
cao$setModel(~ condition, test = "condition", verbose = FALSE)
cao$estimateComposition(name = "coda.plain")
cao$estimateExpressionShifts(name = "shifts.plain", verbose = FALSE)
cao$setModel(~ condition + age + ethnicity + (1 | cohort), test = "condition", verbose = FALSE)
```

``` r
cowplot::plot_grid(cao$plotComposition(name = "coda.plain") + ggplot2::ggtitle("~ condition"),
                   cao$plotComposition() + ggplot2::ggtitle("~ condition + age + ethnicity + (1 | cohort)"), ncol = 2)
```

![](sle_cacoa_files/figure-gfm/plain-vs-adjusted-1.png)<!-- -->

``` r
cowplot::plot_grid(cao$plotExpressionShifts(name = "shifts.plain") + ggplot2::ggtitle("~ condition"),
                   cao$plotExpressionShifts() + ggplot2::ggtitle("~ condition + age + ethnicity + (1 | cohort)"), ncol = 2)
```

![](sle_cacoa_files/figure-gfm/plain-vs-adjusted-2.png)<!-- -->

Without covariates the plasmacytoid dendritic cells are depleted
(adjusted p 0.0002) and their expression shifts (0.001); with them
neither passes. The other results hold, and the shift magnitudes shrink
by 5-20 % with the adjustment.

The sensitivity analysis refits the result under alternative adjustment
sets: without covariates, without each adjusting covariate, without the
grouping term, with each covariate the screen flags (the median UMI
count, sex) and with both (199 relabelings per model).

``` r
print(cao$checkSensitivity(n.permutations = 199))
```

    Sensitivity of 'condition: SLE vs Healthy' (shift) across 8 models: unadjusted [~condition + (1 | cohort)]; current [~condition + age + ethnicity + (1 | cohort)]; minus age [~condition + ethnicity + (1 | cohort)]; minus ethnicity [~condition + age + (1 | cohort)]; minus (1 | cohort) [~condition + age + ethnicity]; plus median.umi [~condition + age + ethnicity + median.umi + (1 | cohort)]; plus sex [~condition + age + ethnicity + sex + (1 | cohort)]; all screened [~condition + age + ethnicity + median.umi + sex + (1 | cohort)]
      magnitude: distance model; significance: gsd (adjusted p < 0.05)
      cM       magnitude stable; significant in all 8 models
      T4       magnitude stable; significant in all 8 models
      ncM      magnitude stable; significant in all 8 models
      T8       magnitude stable; significant in all 8 models
      B        magnitude stable; significant in all 8 models
      cDC      magnitude stable; significant in all 8 models
      NK       magnitude stable; significant in all 8 models
      pDC      magnitude sign depends on the model; not significant in any of 3 models

``` r
cao$plotSensitivity()
```

![](sle_cacoa_files/figure-gfm/plot-sensitivity-1.png)<!-- -->

The seven major populations are significant in all eight models, with
magnitudes in a narrow range: for SLE against healthy donors the cohort
changes little, because both conditions are present in three of the four
cohorts. The pDC magnitude rests on a handful of donors with enough
cells; it is estimated in a few models only, changes sign between them
and is never significant.

``` r
print(cao$checkSensitivity(analysis = "composition", n.permutations = 199))
```

    Sensitivity of 'condition: SLE vs Healthy' (loading) across 8 models: unadjusted [~condition + (1 | cohort)]; current [~condition + age + ethnicity + (1 | cohort)]; minus age [~condition + ethnicity + (1 | cohort)]; minus ethnicity [~condition + age + (1 | cohort)]; minus (1 | cohort) [~condition + age + ethnicity]; plus median.umi [~condition + age + ethnicity + median.umi + (1 | cohort)]; plus sex [~condition + age + ethnicity + sex + (1 | cohort)]; all screened [~condition + age + ethnicity + median.umi + sex + (1 | cohort)]
      magnitude: loading (log2, relative to the geometric mean); significance: permutation test (vs the geometric mean) (adjusted p < 0.05)
      Prolif   magnitude stable; significant in all 8 models
      cM       magnitude stable; significant in all 8 models
      T4       magnitude stable; significant in all 8 models
      B        magnitude stable; significant in all 8 models
      ncM      magnitude stable; significant in all 8 models
      pDC      magnitude near zero (within the relabeling band); significant in 1 of 8 models (only with: minus (1 | cohort))
      NK       magnitude stable; significant in 7 of 8 models (not with: minus age)
      cDC      magnitude stable; significant in 2 of 8 models (only with: unadjusted, minus ethnicity)
      T8       magnitude near zero (within the relabeling band); significant in 1 of 8 models (only with: minus ethnicity)
      PB       magnitude near zero (within the relabeling band); not significant in any of 8 models
      Progen   magnitude near zero (within the relabeling band); not significant in any of 8 models

``` r
cao$plotSensitivity(analysis = "composition")
```

![](sle_cacoa_files/figure-gfm/plot-sensitivity-composition-1.png)<!-- -->

Five cell types (proliferating cells, classical and non-classical
monocytes, CD4 T and B cells) are significant in all eight models. The
pDC depletion is significant only without the grouping term
(`minus (1 | cohort)`, like the plain model above) and lies within the
band of shuffled labels in the others; the NK depletion is significant
in every model except the one without age; the cDC depletion only
without ancestry or without covariates.

## Flare against managed disease

``` r
table(d$sample.meta$disease_state, d$sample.meta$cohort)
```

             
               C1  C2  C3  C4
      healthy  38  12   7  42
      managed   0 109   1  36
      flare     0   0  13   0
      treated   0   0   3   0

All 13 flare samples were processed in cohort `C3`, which holds a single
managed patient; the other managed patients are in `C2` and `C4`. With
the cohort as a grouping term, the model report says what is left to
relabel:

``` r
patients <- rownames(d$sample.meta)[d$sample.meta$disease_state %in% c("flare", "managed")]
cao$excludeSamples(setdiff(rownames(d$sample.meta), patients))
cao$setModel(~ disease_state + age + ethnicity + (1 | cohort), test = "disease_state: flare vs managed")
cao$model
```

    Model: ~disease_state + age + ethnicity + (1 | cohort)      dispersion: ~disease_state
           grouping term (1 | cohort): not fitted; the tested variable is exchanged within its levels
    Test: disease_state: flare vs managed  (reference 'managed': as requested)
           adjusted for age, ethnicity; permutations: block within 8 strata (5 distinct); 5 of 159 samples can change their value; smallest p-value 0.2
           shift > 0: flare samples differ from managed samples in a common direction, beyond within-group variability
    Samples: 159 used.   Issues: 2 warnings, 2 notes
      warning: test 'disease_state: flare vs managed': 88 of 146 'managed' samples have 'age' outside the range of 'flare' (22-40): adjusted for 'age', the disease_state effect there rests on a fitted trend of 'age' beyond the values observed in 'flare' -> compare with the samples in the common range of 'age' (cao$excludeSamples())
      warning: test 'disease_state: flare vs managed': only 5 distinct permutations; the smallest attainable p-value is 0.2 -> fewer strata (block.vars), or more samples
      note: test 'disease_state: flare vs managed': continuous covariate(s) age with grouping variable(s) cohort: the rows of the design are exchanged within the groups (the covariate moves with the tested variable; approximate)
      note: 'cohort': 2 of 3 levels hold one value of 'disease_state'; their samples keep it in every relabeling (5 of 159 samples can change their value)

Within `C3` the disease state can only be exchanged among the donors of
one ancestry that hold both states: 5 of the 159 patients can change
their value, there are 5 distinct relabelings, and the smallest
attainable p-value is 0.2. Nothing can be tested, and the model report
says so before any analysis is run.

``` r
cowplot::plot_grid(cao$plotSampleDistances(color.by = "cohort", shape.by = "disease_state"),
                   cao$plotSampleDistances(cell.type = "cM", color.by = "cohort", shape.by = "disease_state"), ncol = 2)
```

![](sle_cacoa_files/figure-gfm/flare-sample-maps-1.png)<!-- -->

The flare samples (triangles, all in `C3`) lie in one region of each
map, next to the managed patients of `C4`; the cohort explains 16 % of
the distances, the disease state 4-5 %. On the map one cannot tell which
of the two separates the flare samples.

Without the grouping term the contrast can be tested, but whatever
differs between cohort `C3` and the others becomes part of the flare
effect:

``` r
cao$setModel(~ disease_state + age + ethnicity, test = "disease_state: flare vs managed", verbose = FALSE)
cao$estimateComposition(name = "coda.flare")
cao$estimateExpressionShifts(name = "shifts.flare", verbose = FALSE)
cowplot::plot_grid(cao$plotComposition(name = "coda.flare", center = "none"),
                   cao$plotExpressionShifts(name = "shifts.flare"), ncol = 2, rel_widths = c(1, 1.2))
```

![](sle_cacoa_files/figure-gfm/flare-unblocked-1.png)<!-- -->

Without the cohort, flare and managed disease differ in the expression
of every major population (adjusted p 0.001), with larger normalized
shifts (0.13-0.24) than between SLE and healthy donors; in the
composition only the conventional dendritic cells are depleted (0.004).

Whether these differences belong to the flare or to the cohort can be
checked on the healthy donors, who have no disease state: the healthy
donors of `C3` against those of the other cohorts, with the same
covariates.

``` r
cao$excludeSamples(NULL)
sm <- cao$sample.meta; sm$cohort.C3 <- factor(ifelse(sm$cohort == "C3", "C3", "other"), levels = c("other", "C3")); cao$sample.meta <- sm
cao$excludeSamples(rownames(d$sample.meta)[d$sample.meta$condition != "Healthy"])
cao$setModel(~ cohort.C3 + age + ethnicity, test = "cohort.C3: C3 vs other", verbose = FALSE)
cao$estimateComposition(name = "coda.c3.healthy")
cao$estimateExpressionShifts(name = "shifts.c3.healthy", verbose = FALSE)
cowplot::plot_grid(cao$plotComposition(name = "coda.c3.healthy", center = "none"),
                   cao$plotExpressionShifts(name = "shifts.c3.healthy"), ncol = 2, rel_widths = c(1, 1.2))
```

![](sle_cacoa_files/figure-gfm/cohort-healthy-1.png)<!-- -->

The 7 healthy donors of `C3` differ from the 92 others in the expression
of all seven populations (adjusted p 0.0014-0.004), in the T and B cells
by about as much as flare from managed disease (0.17-0.19); their
composition does not differ. The expression differences between flare
and managed disease are therefore of the kind the processing cohort
alone produces, and these data cannot attribute them to the flare. The
cDC depletion is not seen between the cohorts in healthy donors, but 7
healthy donors give that comparison little power. Separating the two
would need flare and managed samples within the same cohorts.

``` r
cao$excludeSamples(NULL)
cao$setModel(~ condition + age + ethnicity + (1 | cohort), test = "condition", verbose = FALSE)
```

## Robustness

How much each donor moves each shift when it is left out:

``` r
cao$plotSampleInfluence()
```

![](sle_cacoa_files/figure-gfm/plot-influence-1.png)<!-- -->

With 261 donors no single donor moves a shift by much.

The fit diagnostics: each donor’s residual in each cell type and its
influence on the estimate, for the shifts (colored by the cohort) and
the composition.

``` r
cao$plotFitDiagnostics("expression.shifts", color.by = "cohort")
```

![](sle_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png)<!-- -->

``` r
cao$plotFitDiagnostics("composition", color.by = "disease_state")
```

![](sle_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png)<!-- -->

In the shifts, the donors of `C1`, all healthy, lie closer to their
fitted position than the other donors, most in the monocytes and T
cells: part of the healthy donors’ smaller spread is a property of this
cohort. No donor changes a shift or a loading by a standard error. The
composition residuals beyond three belong mostly to managed patients,
with the flare patients over-represented for their number.

The donor distances left after the model’s fixed part (condition, age,
ancestry) is removed, colored by what the model leaves out:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "cohort", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "sex", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "disease_state", shape.by = "condition"), ncol = 3)
```

![](sle_cacoa_files/figure-gfm/residual-maps-1.png)<!-- -->

The cohort still structures the residual distances (11 %): as a grouping
term its differences are not fitted, but the condition is relabeled only
within cohorts, so they do not enter the comparison. Sex explains almost
nothing (17 men), the disease state 1 %.

## Summary

- SLE against healthy donors, adjusted for age and ancestry and
  relabeled within processing cohorts: the classical monocytes and
  proliferating cells expand, the CD4 T, B and NK cells contract, and
  all seven major populations shift in expression, the classical
  monocytes and CD4 T cells most. The patients are also more
  heterogeneous than the healthy donors.
- The DE behind the shifts is led by the interferon response in every
  population; translation and ribosome biogenesis go down.
- The processing cohort is the largest structured source of variation in
  the expression, but both conditions are present in three of the four
  cohorts, and ignoring it changes little for SLE against healthy
  donors.
- The model matters for the plasmacytoid dendritic cells: their
  depletion is significant only when the condition is relabeled across
  cohorts, and their shift only without covariates; every other result
  is stable across the alternative models.
- Flare against managed disease cannot be separated from the processing
  cohort: with the cohort as a grouping term nothing can be tested (5
  relabelings), and without it the expression differences are as broad
  as those the cohort alone produces among healthy donors.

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
