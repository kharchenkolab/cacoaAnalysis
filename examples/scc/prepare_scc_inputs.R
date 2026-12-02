## The input of the scc example notebooks (R and Python): the Conos object of the preprint (prepare_scc_data.R) with its graph,
## annotation and UMAP, the Harmony graph and UMAP of the same cells (prepare_scc_harmony.R) as an alternative, and the sample
## table built from the paper's cell metadata: per sample (patient x tumor/normal) the condition, the patient and two technical
## summaries, the number of cells and the median UMI count per cell.
## Usage: Rscript prepare_scc_inputs.R <data dir with scc_refreshed_paper.rds, scc_harmony_seurat.rds, cell_metadata.txt>
## Output: <data dir>/scc_inputs.rds and scc_inputs.h5ad (see ../write_inputs.R)
suppressMessages({ library(cacoa); library(dplyr) })
args <- commandArgs(TRUE); D <- args[1]
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "write_inputs.R"))
scc <- readRDS(file.path(D, "scc_refreshed_paper.rds")); seu <- readRDS(file.path(D, "scc_harmony_seurat.rds"))
cell.meta <- read.delim(file.path(D, "cell_metadata.txt"), check.names = FALSE)[names(scc$cell.groups), ]
sample.meta <- cell.meta %>%
  group_by(sample = paste(patient, tum.norm, sep = "_")) %>%
  summarise(condition = first(tum.norm), patient = first(patient), n.cells = n(), median.umi = median(nCount_RNA)) %>%
  tibble::column_to_rownames("sample") %>% as.data.frame()
counts <- Matrix::t(extractJointCountMatrix(scc$con, raw = TRUE))   # genes x cells
writeExampleInputs("scc", D, counts = counts, sample.meta = sample.meta, sample.per.cell = scc$sample.per.cell, cell.groups = scc$cell.groups,
                   embedding = scc$embedding, graph = extractCellGraph(scc$con),
                   alternatives = list(harmony = list(embedding = extractEmbedding(seu), graph = extractCellGraph(seu))),
                   source = "Ji et al. 2020 (Cell 182:497; GSE144240): cutaneous squamous cell carcinoma and matched normal skin of 10 patients; the Conos object of the Cacoa preprint (graph and UMAP) and a Harmony kNN graph and UMAP of the same cells")
