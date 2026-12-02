# cacoa example notebooks (lm2)

Full analyses of seven published single-cell data sets with the `lm2` version of
[cacoa](https://github.com/kharchenkolab/cacoa), each in R and in Python on the same input. The quick starts introduce
the methods on one small data set; these notebooks run them on complete cohorts and show the questions real designs
raise: covariates that cannot be adjusted for, paired and nested designs, continuous tested variables, and results that
depend on the cell graph.

Every notebook follows the same outline:

1. **Initialization**: one prepared input (`<ds>_inputs.rds` for R, `<ds>_inputs.h5ad` for Python).
2. **The model**: the design, what the covariates explain (covariate screen, metadata separation, variance partition,
   sample maps), and the model that is set.
3. **Composition**: cluster-based (per cell type) and cluster-free (density map).
4. **Expression shifts**: cluster-based (per cell type, with the genes behind them) and cluster-free (shift map, gene
   programs where the Cacoa preprint showed them).
5. **Differential expression and its function**: pseudobulk limma-voom and gene-set enrichment. DE is read for function;
   its gene counts follow statistical power, so they are not used to rank the impact of a condition.
6. **The data set's own question**: the alternative models its design calls for.
7. **Robustness**: sample influence, fit diagnostics, residual sample maps, sensitivity to the covariate set.
8. **Summary**.

## The notebooks

| data set | data | what it shows | R | Python |
|---|---|---|---|---|
| `pf` | Habermann et al. 2020: 12 IPF and 10 control lungs, 89,000 cells | age almost aliased with the diagnosis, and what an age adjustment would rest on; a strong but balanced covariate (processing site); the density map on two cell graphs (Conos and Harmony); gene programs | [md](pf/pf_cacoa.md) | [ipynb](pf/python/pf_cacoa.ipynb), [md](pf/python/pf_cacoa.md) |
| `scc` | Ji et al. 2020: tumor and normal skin of 10 patients, 17 samples | a paired design `(1 \| patient)`: relabeling within patients, a random intercept, the patient as a fixed factor; tumor-only populations left out of the composition test; the shift map on two graphs; gene programs | [md](scc/scc_cacoa.md) | [ipynb](scc/python/scc_cacoa.ipynb), [md](scc/python/scc_cacoa.md) |
| `alz` | Grubman et al. 2019: entorhinal cortex, 6 AD and 6 control samples | batches nested within the condition: what the grouping term `(1 \| batch)` leaves to test; gene programs (a heat-shock program raised in AD) | [md](alz/alz_cacoa.md) | [ipynb](alz/python/alz_cacoa.ipynb), [md](alz/python/alz_cacoa.md) |
| `ms` | Schirmer et al. 2019: MS and control cortex, 21 samples | sequencing batches nested in the diagnosis; covariates confounded with it and the sensitivity of the results to them; lesion stage as a refinement; gene programs | [md](ms/ms_cacoa.md) | [ipynb](ms/python/ms_cacoa.ipynb), [md](ms/python/ms_cacoa.md) |
| `natri` | Natri et al. 2024: 65 fibrotic and 46 control lungs of two centers, 188,000 cells | the center as a grouping term `(1 \| cohort)`; an age adjustment with and without restriction to the common age range; IPF against the other interstitial lung diseases | [md](natri/natri_cacoa.md) | [ipynb](natri/python/natri_cacoa.ipynb), [md](natri/python/natri_cacoa.md) |
| `sle` | Perez et al. 2022: 162 lupus patients and 99 healthy donors, 156,000 cells | covariates (age, ancestry) and the processing cohort as a grouping term; flare against managed disease, confined to one processing cohort and therefore not separable from it | [md](sle/sle_cacoa.md) | [ipynb](sle/python/sle_cacoa.ipynb), [md](sle/python/sle_cacoa.md) |
| `onek1k` | OneK1K: 200 donors, 159,000 PBMCs | age as a continuous tested variable (per decade) with the processing pool as a grouping term; age as a number against a median split; the pool as a random intercept against a fixed factor in DE | [md](onek1k/onek1k_cacoa.md) | [ipynb](onek1k/python/onek1k_cacoa.ipynb), [md](onek1k/python/onek1k_cacoa.md) |

The R notebooks render to GitHub markdown (`<ds>_cacoa.md`, figures in `<ds>_cacoa_files/`); the Python notebooks are
executed Jupyter notebooks, with a markdown copy and its figures for reading on GitHub.

## Running them

Each folder holds the scripts that build its input from the published data: `prepare_<ds>_inputs.R` writes
`<ds>_inputs.rds` and `<ds>_inputs.h5ad` (with `write_inputs.R`, shared), from objects that `prepare_<ds>_data.R` and
`prepare_<ds>_harmony.R` build (with `prepare_harmony_common.R`, shared). Then:

- R: `rmarkdown::render("<ds>_cacoa.Rmd", params = list(inputs = "<ds>_inputs.rds", n.cores = 16, n.permutations = 999))`
- Python: `python python/make_<ds>.py <ds>_inputs.h5ad <out dir> [n_cores] [n_permutations]` writes the notebook
  (with `python/nb.py`), which is then executed with Jupyter.

The larger data sets take 15-45 minutes in R and 10-40 minutes in Python on 16 cores; the R `ms` notebook, with its many
alternative models, takes longer.

Rendered with cacoa `lm2` (commits of 2026-12-01 and 02).
