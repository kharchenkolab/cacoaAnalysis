Lupus PBMC: SLE against healthy donors, covariates and a processing
cohort (Perez et al. 2022)
================

- [Initialization](#initialization)
- [The model](#the-model)
  - [The design](#the-design)
  - [What the covariates explain](#what-the-covariates-explain)
  - [Two models](#two-models)
- [Composition](#composition)
  - [Cluster-based](#cluster-based)
  - [Cluster-free](#cluster-free)
- [Expression shifts](#expression-shifts)
  - [Cluster-based](#cluster-based-1)
  - [Cluster-free](#cluster-free-1)
- [Which results depend on the
  model](#which-results-depend-on-the-model)
- [Differential expression and its
  function](#differential-expression-and-its-function)
- [Flare against managed disease](#flare-against-managed-disease)
- [Robustness](#robustness)
- [Summary](#summary)

Perez et al. (2022, Science) profiled peripheral blood mononuclear cells
(PBMC) of 162 patients with systemic lupus erythematosus (SLE) and 99
healthy donors by multiplexed scRNA-seq. The data come from CELLxGENE
with the authors’ annotation (11 populations), at most 600 cells per
donor: 156,456 cells of 261 donors. The donors were processed in four
cohorts (`C1`-`C4`); the study records their ancestry, sex and age and,
for the patients, the disease state at sampling (`flare`, `managed`,
`treated`).

What this notebook shows beyond the quick start:

- a large cohort with **covariates and a processing cohort**: every main
  result is computed without adjustment (`~ condition`) and adjusted for
  age and ancestry with permutations within processing cohorts, side by
  side;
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
cao$plotEmbedding(color.by = c("cell.groups", "condition"), size = 0.1, alpha = 0.1)
```

<img src="sle_cacoa_files/figure-gfm/embedding-1.png" width="990" />

## The model

### The design

The associations among the sample-level variables, and their balance
between the two conditions:

``` r
design <- cao$checkDesign(test = "condition")
cao$plotDesign("associations")
```

<img src="sle_cacoa_files/figure-gfm/plot-design-assoc-1.png" width="660" />

``` r
cao$plotDesign("balance")
```

<img src="sle_cacoa_files/figure-gfm/plot-design-balance-1.png" width="990" />

`disease_state` is defined only for the patients and determines the
condition: it is the variable of a second contrast, not a covariate of
this one. The processing cohort is associated with the condition (`C1`
holds only healthy donors) and with age and ancestry: the cohorts differ
in whom they recruited.

### What the covariates explain

The covariate screen tests each variable against the between-donor
expression distances of every cell type, alone and next to the others:

``` r
cao$screenCovariates(covariates = c("condition", "cohort", "ethnicity", "sex", "age", "median.umi"), n.permutations = 199)
cao$plotCovariateScreen()
```

<img src="sle_cacoa_files/figure-gfm/screen-1.png" width="990" />

``` r
cao$plotCovariateSummary()
```

<img src="sle_cacoa_files/figure-gfm/plot-screen-summary-1.png" width="770" />

The variance partition splits each cell type’s between-donor variation
into the parts only the condition, the cohort, the ancestry or the age
explains, and the shared part:

``` r
cao$plotVariancePartition(c("condition", "cohort", "ethnicity", "age"))
```

<img src="sle_cacoa_files/figure-gfm/plot-varpart-1.png" width="990" />

The processing cohort is associated with the expression of every cell
type and explains far more of the between-donor variation than the
condition: about 14 % against 3 % in the CD4 T cells, 11 % against 4 %
in the classical monocytes. Ancestry, age and sex explain a percent or
two each. The median UMI count differs between the cohorts and is
associated with expression in its own right.

Metadata separation, every column of the sample table against the
expression distances combined over all cell types:

``` r
cao$estimateMetadataSeparation(show.warning = FALSE)
cao$plotMetadataSeparation()
```

<img src="sle_cacoa_files/figure-gfm/metadata-separation-1.png" width="660" />

The sample maps place the donors by the distances of their profiles
(classical monocytes, all cell types, composition); color is the cohort,
shape the condition:

``` r
cowplot::plot_grid(cao$plotSampleDistances(cell.type = "cM", color.by = "cohort", shape.by = "condition"),
                   cao$plotSampleDistances(color.by = "cohort", shape.by = "condition"),
                   cao$plotSampleDistances(space = "composition", color.by = "cohort", shape.by = "condition"), ncol = 3)
```

<img src="sle_cacoa_files/figure-gfm/plot-sample-maps-1.png" width="990" />

The donors group by cohort first (`C1` and `C4` apart from `C2`; 17-18 %
of the distances) and by condition within a cohort (6-8 %). The
composition is much less structured by the cohort (4 %).

### Two models

Here we compare two models throughout. The **unadjusted** model tests
the condition alone. The **adjusted** model adds age and ancestry as
covariates and controls for the processing cohort with the grouping term
`(1 | cohort)`: the cohort is not estimated as an effect, but the
condition is permuted only within cohorts, so differences between
cohorts cannot pass for a condition effect. Sex (17 men) and the median
UMI count are left out; the sensitivity analysis adds them.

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

The condition is exchanged within cohorts, and within each cohort among
donors of the same ancestry (9 strata). The 38 healthy donors of `C1`
and the 3 African American patients of `C3` keep their label, so 220 of
the 261 donors can change their value. Age is continuous, so the
exchange of rows within cohorts is approximate (the note).

The adjusted model is the stored one; the unadjusted model is passed to
each analysis as a temporary model, with its result under its own name.

## Composition

### Cluster-based

The composition test under both models:

``` r
cao$estimateComposition()
cao$estimateComposition(formula = ~ condition, test = "condition", name = "coda.plain")
cao$plotComposition(name = c("coda.plain", "coda"),
                    title = c("unadjusted: ~ condition", "adjusted: ~ condition + age + ethnicity + (1 | cohort)"))
```

<img src="sle_cacoa_files/figure-gfm/composition-1.png" width="990" />

Both models find the expansion of the classical monocytes and
proliferating cells and the loss of CD4 T, B and NK cells. They differ
in the plasmacytoid dendritic cells (`pDC`): depleted without adjustment
(adjusted p 0.0002), not with it (0.082). The sensitivity analysis below
traces this to the grouping term.

The adjusted fit in more detail: the contrast tree, the predicted
proportions, and the donors’ own proportions (shape: sex):

``` r
cao$plotContrastTree()
```

<img src="sle_cacoa_files/figure-gfm/contrast-tree-1.png" width="990" />

``` r
cao$plotCodaCellTypes(value = "predicted")
```

<img src="sle_cacoa_files/figure-gfm/predicted-proportions-1.png" width="990" />

``` r
cao$plotCompositionSamples(n.top = 8, shape.by = "sex")
```

<img src="sle_cacoa_files/figure-gfm/composition-samples-1.png" width="990" />

The changes are shifts of broad distributions, not of a few donors: the
patients’ classical-monocyte fractions overlap those of the healthy
donors over most of their range.

### Cluster-free

The density map under both models (adjusted z-scores; outlined: regions
called at FDR 10 %):

``` r
cao$estimateDensityMap()
cao$estimateDensityMap(formula = ~ condition, test = "condition", name = "cell.density.plain")
cowplot::plot_grid(cao$plotDensityMap(name = "cell.density.plain", panels = "z.adj", titles = c(z.adj = "unadjusted: ~ condition")),
                   cao$plotDensityMap(panels = "z.adj", titles = c(z.adj = "adjusted: ~ condition + age + ethnicity + (1 | cohort)"), cell.groups = NULL), ncol = 2)
```

<img src="sle_cacoa_files/figure-gfm/density-1.png" width="990" />

The two models differ most here. Without adjustment the map finds
significant changes across the whole embedding: the monocyte gain and
the CD4 T-cell loss, and also lower density in the NK, B and
plasmacytoid dendritic cells, higher in the proliferating cells, and a
mix of gains and losses in the CD8 T cells. With adjustment, only the
monocyte gain and the CD4 T-cell loss remain. When the condition is
permuted across cohorts, the cohorts’ different compositions are
attributed to the condition; when it is permuted within cohorts, they
are not.

## Expression shifts

### Cluster-based

The expression shifts under both models (size from the distance model,
significance from gsd; the margin counts the genes changed at a
gene-level FDR of 10 %):

``` r
cao$estimateExpressionShifts()
cao$estimateExpressionShifts(formula = ~ condition, test = "condition", name = "shifts.plain")
cao$plotExpressionShifts(name = c("shifts.plain", "expression.shifts"),
                         title = c("unadjusted: ~ condition", "adjusted: ~ condition + age + ethnicity + (1 | cohort)"))
```

<img src="sle_cacoa_files/figure-gfm/shifts-1.png" width="990" />

All seven major populations shift under both models, the classical
monocytes and CD4 T cells most (normalized shift 0.17 with adjustment),
the conventional dendritic cells and NK cells least (0.07). The
adjustment shrinks the magnitudes by 5-20 %. The plasmacytoid dendritic
cells shift only without adjustment (adjusted p 0.001; 0.29 with it),
from a handful of donors with enough cells. The plasmablasts,
plasmacytoid dendritic cells and proliferating cells have too few donors
with 10 or more cells for a magnitude under the adjusted model.

The genes behind the shifts of the cell types that change most (adjusted
model; dots: changed at a gene-level FDR of 10 %):

``` r
cao$plotExpressionShiftGenes()
```

<img src="sle_cacoa_files/figure-gfm/shift-genes-1.png" width="605" />

The dispersion effect asks whether the patients differ more from each
other than the healthy donors do:

``` r
cao$plotExpressionShifts(effect = "var")
```

<img src="sle_cacoa_files/figure-gfm/plot-var-1.png" width="825" />

They do, in all seven populations, most in the CD4 T cells (log2 ratio
of the spreads 0.40), least in the conventional dendritic cells (0.11).

The classical monocytes in detail: the donors on the adjusted distances
(left), the distances between pairs of donors within and between the
conditions (middle), and each donor’s dispersion (right):

``` r
cao$plotShiftDetail("cM")
```

<img src="sle_cacoa_files/figure-gfm/plot-shift-detail-1.png" width="990" />

Pairs of patients are about as different as a patient and a healthy
donor, and both more than pairs of healthy donors: the shift and the
larger spread of the patients together make the difference.

### Cluster-free

The expression-shift map under both models (adjusted z-scores):

``` r
cao$estimateShiftMap()
cao$estimateShiftMap(formula = ~ condition, test = "condition", name = "shift.map.plain")
cowplot::plot_grid(cao$plotShiftMap(name = "shift.map.plain", panels = "z.adj", titles = c(z.adj = "unadjusted: ~ condition")),
                   cao$plotShiftMap(panels = "z.adj", titles = c(z.adj = "adjusted: ~ condition + age + ethnicity + (1 | cohort)"), cell.groups = NULL), ncol = 2)
```

<img src="sle_cacoa_files/figure-gfm/shift-map-1.png" width="990" />

The shift map finds significant changes in nearly every cell under both
models: the expression change of SLE reaches every population, with or
without adjustment.

Per cell type, a group-level test of each map (adjusted model): the
density map (left) and the shift map (right).

``` r
cao$estimateMapSummary("cell.density")
cao$estimateMapSummary("cluster.free.expr.shifts")
cowplot::plot_grid(cao$plotMapSummary("cell.density"), cao$plotMapSummary("cluster.free.expr.shifts"), ncol = 2)
```

<img src="sle_cacoa_files/figure-gfm/map-summary-1.png" width="990" />

The shift summaries are significant for all eleven populations. The
density summaries largely repeat the composition and differ from it in
two cell types: the CD8 T cells lose density although their loading is
not significant, and the NK cells, depleted in the composition, show no
significant density change.

## Which results depend on the model

The sensitivity analysis refits the shifts under alternative adjustment
sets (199 permutations per model): without covariates, without each
adjusting covariate, without the grouping term, with each covariate the
screen flags (median UMI count, sex), and with both.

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

<img src="sle_cacoa_files/figure-gfm/sensitivity-1.png" width="990" />

The seven major populations are significant in all eight models, with
magnitudes in a narrow range: both conditions are present in three of
the four cohorts, so the cohort changes little for SLE against healthy
donors. The pDC magnitude rests on a few donors, changes sign between
models and is never significant.

The same for the composition:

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

<img src="sle_cacoa_files/figure-gfm/sensitivity-composition-1.png" width="990" />

Five cell types (proliferating cells, classical and non-classical
monocytes, CD4 T and B cells) are significant in all eight models. The
pDC depletion is significant only without the grouping term
(`minus (1 | cohort)`, as in the unadjusted model): it arises only when
the condition is permuted across cohorts. The NK depletion holds in
every model except the one without age; the cDC depletion appears only
without ancestry or without covariates.

## Differential expression and its function

Pseudobulk limma-voom on the adjusted model; the grouping term enters
limma as a random intercept per cohort (one within-cohort correlation
per cell type, estimated from its genes):

``` r
cao$estimateDEPerCellType(test = "limma-voom")
cao$plotDECounts()
```

<img src="sle_cacoa_files/figure-gfm/de-1.png" width="880" />

The classical monocytes have the most DE genes (about 1,100), the
conventional dendritic cells the fewest (about 70). The counts follow
the number of cells and donors as much as the size of the change, which
is why the shift plot shows them only as a margin.

``` r
cao$plotVolcano(cell.types = "cM")
```

<img src="sle_cacoa_files/figure-gfm/plot-volcano-1.png" width="660" />

Most of the top genes of the classical monocytes are
interferon-stimulated (EPSTI1, IFITM3, IRF7, LY6E, ISG15, IFI6, IFI44,
IFI44L): the interferon signature known from SLE blood, a positive
control for the analysis.

Gene-set enrichment (GSEA on GO biological processes) of each cell
type’s ranked DE genes:

``` r
cao$estimateEnrichment(type = "GSEA", org.db = org.Hs.eg.db::org.Hs.eg.db, seed = TRUE, n.cores = 1)
```

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "up", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="sle_cacoa_files/figure-gfm/plot-gsea-up-1.png" width="990" />

``` r
cao$plotOntologyHeatmapCollapsed(name = "GSEA", genes = "down", n = 25, clust.method = "ward.D",
                                 exclude.words = c("regulation", "process", "cell", "cellular", "positive", "negative"))
```

<img src="sle_cacoa_files/figure-gfm/plot-gsea-down-1.png" width="990" />

``` r
cao$plotEnrichment(cell.type = "cM", name = "GSEA", genes = "up", n = 15)
```

<img src="sle_cacoa_files/figure-gfm/plot-gsea-cm-1.png" width="880" />

In every population the leading increased terms are the antiviral and
interferon responses, strongest in the monocytes. The leading decreased
terms are cytoplasmic translation and ribosome biogenesis, in every
population except the conventional dendritic cells.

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
managed patient; the other managed patients are in `C2` and `C4`. Here
we set the contrast with the cohort as a grouping term and read the
model report:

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
their value, there are 5 distinct permutations, and the smallest
attainable p-value is 0.2. Nothing can be tested, and the report says so
before any analysis is run.

``` r
cowplot::plot_grid(cao$plotSampleDistances(color.by = "cohort", shape.by = "disease_state"),
                   cao$plotSampleDistances(cell.type = "cM", color.by = "cohort", shape.by = "disease_state"), ncol = 2)
```

<img src="sle_cacoa_files/figure-gfm/flare-sample-maps-1.png" width="990" />

The flare samples (triangles, all in `C3`) lie in one region of each
map, next to the managed patients of `C4`; the cohort explains 16 % of
the distances, the disease state 4-5 %. The map cannot tell which of the
two separates them.

Without the grouping term the contrast can be tested, but whatever
differs between cohort `C3` and the others becomes part of the flare
effect. The composition and the shifts of that model:

``` r
cao$setModel(~ disease_state + age + ethnicity, test = "disease_state: flare vs managed", verbose = FALSE)
cao$estimateComposition(name = "coda.flare")
cao$estimateExpressionShifts(name = "shifts.flare")
cowplot::plot_grid(cao$plotComposition(name = "coda.flare", center = "none"),
                   cao$plotExpressionShifts(name = "shifts.flare"), ncol = 2, rel_widths = c(1, 1.2))
```

<img src="sle_cacoa_files/figure-gfm/flare-unblocked-1.png" width="990" />

Flare and managed disease then differ in the expression of every major
population (adjusted p 0.001), with larger shifts (0.13-0.24) than SLE
against healthy donors; in the composition only the conventional
dendritic cells are depleted (0.004).

The healthy donors, who have no disease state, show what the cohort
alone does. Here we compare the healthy donors of `C3` with those of the
other cohorts, with the same covariates:

``` r
cao$excludeSamples(NULL)
sm <- cao$sample.meta; sm$cohort.C3 <- factor(ifelse(sm$cohort == "C3", "C3", "other"), levels = c("other", "C3")); cao$sample.meta <- sm
cao$excludeSamples(rownames(d$sample.meta)[d$sample.meta$condition != "Healthy"])
cao$setModel(~ cohort.C3 + age + ethnicity, test = "cohort.C3: C3 vs other", verbose = FALSE)
cao$estimateComposition(name = "coda.c3.healthy")
cao$estimateExpressionShifts(name = "shifts.c3.healthy")
cowplot::plot_grid(cao$plotComposition(name = "coda.c3.healthy", center = "none"),
                   cao$plotExpressionShifts(name = "shifts.c3.healthy"), ncol = 2, rel_widths = c(1, 1.2))
```

<img src="sle_cacoa_files/figure-gfm/cohort-healthy-1.png" width="990" />

The 7 healthy donors of `C3` differ from the 92 others in the expression
of all seven populations (adjusted p 0.0014-0.004), in the T and B cells
by about as much as flare from managed disease (0.17-0.19); their
composition does not differ. The expression differences between flare
and managed disease are of the kind the processing cohort alone
produces, and these data cannot attribute them to the flare. The cDC
depletion is not seen between healthy donors of different cohorts, but 7
donors give that comparison little power. Separating the two would need
flare and managed samples within the same cohorts.

``` r
cao$excludeSamples(NULL)
cao$setModel(~ condition + age + ethnicity + (1 | cohort), test = "condition", verbose = FALSE)
```

## Robustness

How much each donor moves each shift when it is left out (adjusted
model):

``` r
cao$plotSampleInfluence()
```

<img src="sle_cacoa_files/figure-gfm/plot-influence-1.png" width="880" />

With 261 donors no single donor moves a shift by much.

The fit diagnostics place each donor relative to the model’s fit: for
the shifts, the distance of its profile from its fitted position,
relative to a typical donor (log2). What to look for: a group of donors
systematically above zero is more dispersed than the model’s typical
donor; one systematically below, more homogeneous. A difference by
condition is the dispersion effect seen above; a difference by a
variable outside the model points to structure the model does not
explain. Colored by the condition (left) and by the cohort (right):

``` r
cowplot::plot_grid(cao$plotFitDiagnostics("expression.shifts", what = "residual", color.by = "condition"),
                   cao$plotFitDiagnostics("expression.shifts", what = "residual", color.by = "cohort"), ncol = 2)
```

<img src="sle_cacoa_files/figure-gfm/fit-diagnostics-shifts-1.png" width="990" />

The patients sit above zero and the healthy donors below in most cell
types, most clearly in the CD4 and CD8 T cells and the classical
monocytes: the patients are more dispersed, which is the dispersion
effect found above. Colored by cohort, the lowest values belong to `C1`,
which holds only healthy donors: part of the healthy donors’ homogeneity
is a property of this cohort. No donor lies beyond the dotted line.

For the composition, the studentized residual of each cell type’s log
ratio, colored by the disease state; values beyond 3 mark donors whose
proportion the model does not anticipate:

``` r
cao$plotFitDiagnostics("composition", color.by = "disease_state")
```

<img src="sle_cacoa_files/figure-gfm/fit-diagnostics-composition-1.png" width="990" />

The residuals beyond three belong mostly to managed patients, with the
flare patients over-represented for their number. No donor changes a
loading by a standard error (right panel).

The donor distances left after the model’s fixed part (condition, age,
ancestry) is removed, colored by variables not included in the model:

``` r
cowplot::plot_grid(cao$plotSampleDistances(values = "residual", color.by = "cohort", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "sex", shape.by = "condition"),
                   cao$plotSampleDistances(values = "residual", color.by = "disease_state", shape.by = "condition"), ncol = 3)
```

<img src="sle_cacoa_files/figure-gfm/residual-maps-1.png" width="990" />

The cohort still structures the residual distances (11 %): as a grouping
term its differences are not fitted, but the condition is permuted only
within cohorts, so they do not enter the comparison. Sex explains almost
nothing (17 men), the disease state 1 %.

## Summary

- SLE against healthy donors: the classical monocytes and proliferating
  cells expand, the CD4 T, B and NK cells contract, and all seven major
  populations shift in expression, the classical monocytes and CD4 T
  cells most. The patients are also more heterogeneous than the healthy
  donors.
- The unadjusted and the adjusted model agree on all of this. They
  differ in the plasmacytoid dendritic cells, whose depletion and shift
  appear only when the condition is permuted across processing cohorts.
- The DE behind the shifts is led by the interferon response in every
  population; translation and ribosome biogenesis go down.
- The processing cohort is the largest structured source of variation in
  the expression, but both conditions are present in three of the four
  cohorts, so it changes little for SLE against healthy donors.
- Flare against managed disease cannot be separated from the processing
  cohort: with the cohort as a grouping term nothing can be tested (5
  permutations), and without it the expression differences are as broad
  as those the cohort alone produces among healthy donors.
