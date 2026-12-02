## The input of the alz example notebooks (R and Python): the Conos object of the preprint's Cacoa object (cao.rds, an older
## package version: the pagoda2 samples and the Conos object are refreshed to the installed class versions) with its graph,
## embedding and annotation, the Harmony graph and UMAP of the same cells (prepare_alz_harmony.R) as an alternative, and the
## sample table: the study's per-nucleus metadata aggregated to the patients, with technical summaries from the nuclei.
## Usage: Rscript prepare_alz_inputs.R <data dir with cao.rds, cell_metadata.csv, alz_harmony_seurat.rds>
## Output: <data dir>/alz_inputs.rds and alz_inputs.h5ad (see ../write_inputs.R)
suppressMessages({ library(cacoa); library(conos); library(dplyr) })
args <- commandArgs(TRUE); D <- args[1]
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "write_inputs.R"))

ocao <- readRDS(file.path(D, "cao.rds"))
for (n in names(ocao$data.object$samples)) ocao$data.object$samples[[n]] <- pagoda2::Pagoda2$new(ocao$data.object$samples[[n]])
con <- Conos$new(ocao$data.object)
con$graph <- igraph::upgrade_graph(con$graph)   # the stored graph predates the installed igraph
seu <- readRDS(file.path(D, "alz_harmony_seurat.rds"))

# the sample table: sample ids are the patients (AD1..AD6, Ct1..Ct6); two patients of one condition were pooled in each 10x run
# (batch, nested in the condition); the number of nuclei, median UMI and gene counts and the median mitochondrial percentage
# come from the study's nucleus table
cell.meta <- read.delim(file.path(D, "cell_metadata.csv"))
sample.meta <- cell.meta %>% filter(patient %in% names(con$samples)) %>% group_by(patient) %>%
  summarise(condition = ifelse(unique(batchCond) == "AD", "AD", "Control"), sex = unique(sex), batch = unique(batch),
            n.cells = n(), median.umi = median(nUMI), median.genes = median(nGene), median.pct.mt = median(pctMT)) %>%
  mutate(condition = factor(condition, levels = c("Control", "AD"))) %>% as.data.frame()
rownames(sample.meta) <- sample.meta$patient; sample.meta$patient <- NULL
sample.meta <- sample.meta[names(con$samples), ]

counts <- Matrix::t(extractJointCountMatrix(con, raw = TRUE))   # genes x cells
writeExampleInputs("alz", D, counts = counts, sample.meta = sample.meta, sample.per.cell = ocao$sample.per.cell, cell.groups = ocao$cell.groups,
                   embedding = ocao$embedding, graph = extractCellGraph(con),
                   alternatives = list(harmony = list(embedding = extractEmbedding(seu), graph = extractCellGraph(seu))),
                   source = "Grubman et al. 2019 (Nat. Neurosci. 22:2087; GSE138852): entorhinal cortex nuclei of 6 AD patients and 6 controls; the Conos object of the Cacoa preprint (graph and embedding) and a Harmony kNN graph and UMAP of the same cells")
