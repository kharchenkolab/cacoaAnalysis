## The input of the sle example notebooks (R and Python): the Harmony-aligned Seurat object of prepare_sle_harmony.R (Perez et al.
## 2022 lupus PBMC, 261 donors, at most 600 cells per donor) with its kNN graph (RNA_nn) and UMAP, and the sample table: the
## study's donor metadata with the disease state set to "healthy" for the healthy donors, the number of cells per donor in this
## object and the median UMI count per cell.
## Usage: Rscript prepare_sle_inputs.R <data dir with sle_harmony_seurat.rds and sle_harmony_seurat_sample_meta.rds>
## Output: <data dir>/sle_inputs.rds and sle_inputs.h5ad (see ../write_inputs.R)
suppressMessages({ library(cacoa); library(Seurat) })
args <- commandArgs(TRUE); D <- args[1]
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "write_inputs.R"))
seu <- readRDS(file.path(D, "sle_harmony_seurat.rds"))

spc <- setNames(as.character(seu$sample), colnames(seu))
samples <- sort(unique(spc))
sample.meta <- readRDS(file.path(D, "sle_harmony_seurat_sample_meta.rds"))[samples, c("condition", "disease_state", "cohort", "ethnicity", "sex", "age")]
sample.meta$disease_state[sample.meta$condition == "Healthy"] <- "healthy"
sample.meta$disease_state <- factor(sample.meta$disease_state, levels = c("healthy", "managed", "flare", "treated"))
sample.meta$n.cells <- as.vector(table(spc)[samples])                                       # cells in this object (at most 600)
sample.meta$median.umi <- as.vector(tapply(seu$nCount_RNA, spc, median)[samples])

counts <- LayerData(seu, assay = "RNA", layer = "counts")                                   # genes x cells, raw
writeExampleInputs("sle", D, counts = counts, sample.meta = sample.meta, sample.per.cell = spc,
                   cell.groups = setNames(as.character(seu$celltype), colnames(seu)),
                   embedding = Embeddings(seu, "umap"), graph = seu@graphs$RNA_nn,
                   source = "Perez et al. 2022 (Science 376:eabf1970; CELLxGENE): PBMC of 162 SLE patients and 99 healthy donors, at most 600 cells per donor, on a kNN graph (RNA_nn) and UMAP of a Harmony embedding")
