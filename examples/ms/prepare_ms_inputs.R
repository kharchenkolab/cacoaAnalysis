## The input of the ms example notebooks (R and Python): the Conos object of the preprint (prepare_ms_data.R) with its graph, UMAP
## and the preprint's merged annotation, the Harmony graph and UMAP of the same cells (prepare_ms_harmony.R) as an alternative,
## and the sample table: the study's sample-level fields (from its per-cell metadata, constant within a sample) with two
## technical summaries from the cells of the object (number of nuclei, median UMI count).
## Usage: Rscript prepare_ms_inputs.R <data dir with ms_refreshed_paper.rds, ms_harmony_seurat.rds, meta.txt>
## Output: <data dir>/ms_inputs.rds and ms_inputs.h5ad (see ../write_inputs.R)
suppressMessages({ library(cacoa); library(conos) })
args <- commandArgs(TRUE); D <- args[1]
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "write_inputs.R"))
ms <- readRDS(file.path(D, "ms_refreshed_paper.rds")); con <- ms$con; seu <- readRDS(file.path(D, "ms_harmony_seurat.rds"))

# the annotation: the preprint merged the study's condition-specific labels (EN-L2-3-Cntl / EN-L2-3-MS, OL-Cntl / OL-MS-1 /
# OL-MS-2), which would otherwise be aliased with the diagnosis
cell.groups <- ms$cell.groups
counts <- Matrix::t(extractJointCountMatrix(con, raw = TRUE))   # genes x cells
spc <- extractSamplePerCell(con)

# the sample table: lesion_stage is 0 in every control and a different value in each MS sample (an index of the MS samples, not a
# covariate) and is dropped
cell.meta <- read.delim(file.path(D, "meta.txt"))
sample.meta <- unique(cell.meta[, c("sample", "diagnosis", "stage", "age", "sex", "region", "Capbatch", "Seqbatch", "RIN", "PMI")])
rownames(sample.meta) <- sample.meta$sample
sample.meta <- sample.meta[names(con$samples), -1]
cells <- intersect(colnames(counts), names(cell.groups))
umi <- Matrix::colSums(counts[, cells]); s <- as.character(spc[cells])
sample.meta$n.cells <- as.vector(table(factor(s, levels = rownames(sample.meta))))
sample.meta$median.umi <- as.vector(tapply(umi, factor(s, levels = rownames(sample.meta)), median))

writeExampleInputs("ms", D, counts = counts, sample.meta = sample.meta, sample.per.cell = spc, cell.groups = cell.groups,
                   embedding = extractEmbedding(con), graph = extractCellGraph(con),
                   alternatives = list(harmony = list(embedding = extractEmbedding(seu), graph = extractCellGraph(seu))),
                   source = "Schirmer et al. 2019 (Nature 573:75; PRJNA544731): MS and control cortex, snRNA-seq; the Conos object of the Cacoa preprint (graph, UMAP and merged annotation) and a Harmony kNN graph and UMAP of the same cells")
