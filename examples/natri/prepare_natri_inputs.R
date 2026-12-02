## The input of the natri example notebooks (R and Python): the Harmony-aligned Seurat object of prepare_natri_harmony.R (raw counts,
## the authors' annotation, the kNN graph RNA_nn and the UMAP of the Harmony embedding) and its sample table, with the median UMI
## count per lung added from the cells. The main graph is the Harmony graph, so there is no alternative graph.
## Usage: Rscript prepare_natri_inputs.R <data dir with natri_harmony_seurat.rds and natri_harmony_seurat_sample_meta.rds>
## Output: <data dir>/natri_inputs.rds and natri_inputs.h5ad (see ../write_inputs.R)
suppressMessages({ library(Matrix); library(SeuratObject) })
args <- commandArgs(TRUE); D <- args[1]
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "write_inputs.R"))
seu <- readRDS(file.path(D, "natri_harmony_seurat.rds"))
counts <- SeuratObject::LayerData(seu, assay = "RNA", layer = "counts")   # genes x cells, raw
spc <- setNames(as.character(seu$sample), colnames(seu)); cell.groups <- setNames(as.character(seu$celltype), colnames(seu))
samples <- sort(unique(spc))
meta <- readRDS(file.path(D, "natri_harmony_seurat_sample_meta.rds"))[samples, c("condition", "subtype", "cohort", "sex", "age", "smoking", "ethnicity")]
meta$n.cells <- as.vector(table(spc)[samples])
meta$median.umi <- as.vector(tapply(Matrix::colSums(counts), spc[colnames(counts)], median)[samples])
writeExampleInputs("natri", D, counts = counts, sample.meta = meta, sample.per.cell = spc, cell.groups = cell.groups,
                   embedding = seu@reductions$umap@cell.embeddings, graph = seu@graphs$RNA_nn,
                   source = "Natri et al. 2024 (Nat. Genet.; GSE227136): pulmonary fibrosis and control lungs at two centers, the authors' annotation, at most 2,000 cells per lung; a Harmony kNN graph and UMAP")
