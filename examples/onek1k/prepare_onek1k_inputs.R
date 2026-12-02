## The input of the onek1k example notebooks (R and Python): the Harmony-aligned Seurat object of 200 OneK1K donors
## (prepare_onek1k_harmony.R) with its kNN graph (RNA_nn) and UMAP, and the donors' table: age, sex, the processing pool, the
## number of cells per donor in this object (at most 800) and before the subsampling, and the number in the pool's name.
## Usage: Rscript prepare_onek1k_inputs.R <data dir with onek1k_harmony_seurat.rds and onek1k_harmony_seurat_sample_meta.rds>
## Output: <data dir>/onek1k_inputs.rds and onek1k_inputs.h5ad (see ../write_inputs.R)
suppressMessages({ library(cacoa); library(Seurat) })
args <- commandArgs(TRUE); D <- args[1]
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "write_inputs.R"))
seu <- readRDS(file.path(D, "onek1k_harmony_seurat.rds"))

samples <- sort(unique(as.character(seu$sample)))
meta <- readRDS(file.path(D, "onek1k_harmony_seurat_sample_meta.rds"))[samples, ]
sample.meta <- data.frame(age = meta$age, sex = droplevels(factor(meta$sex)), pool = droplevels(factor(meta$pool)),
                          n.cells = as.vector(table(seu$sample)[samples]), n.cells.all = meta$n.cells.all,
                          pool.number = as.integer(sub("^P", "", as.character(meta$pool))),
                          median.umi = as.vector(tapply(seu$nCount_RNA, seu$sample, median)[samples]),     # sequencing depth per donor:
                          median.genes = as.vector(tapply(seu$nFeature_RNA, seu$sample, median)[samples]), # it separates the earlier pools
                          row.names = samples)

counts <- SeuratObject::LayerData(seu, assay = "RNA", layer = "counts")   # genes x cells, raw counts
writeExampleInputs("onek1k", D, counts = counts, sample.meta = sample.meta,
                   sample.per.cell = setNames(as.character(seu$sample), colnames(seu)), cell.groups = setNames(as.character(seu$celltype), colnames(seu)),
                   embedding = Embeddings(seu, "umap"), graph = seu@graphs$RNA_nn,
                   source = "Yazar et al. 2022 (Science 376:eabf3041; OneK1K, CELLxGENE): PBMCs of 200 healthy donors drawn evenly over age and sex, at most 800 cells per donor; a Harmony kNN graph and UMAP")
