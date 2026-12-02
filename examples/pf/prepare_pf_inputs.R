## The input of the pf example notebooks (R and Python): the Conos object of the preprint (prepare_pf_data.R) with its graph and
## UMAP, the Harmony graph and UMAP of the same cells (prepare_pf_harmony.R) as an alternative, and the sample table: the study's
## per-library metadata aggregated to the lungs (Sample_Name), with three technical summaries from the cells.
## Usage: Rscript prepare_pf_inputs.R <data dir with pf_con_refreshed.rds, pf_harmony_seurat.rds, sample_metadata.csv, cell_metadata.csv>
## Output: <data dir>/pf_inputs.rds and pf_inputs.h5ad (see ../write_inputs.R)
suppressMessages({ library(cacoa); library(dplyr) })
args <- commandArgs(TRUE); D <- args[1]
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "write_inputs.R"))
con <- readRDS(file.path(D, "pf_con_refreshed.rds")); seu <- readRDS(file.path(D, "pf_harmony_seurat.rds"))

# the sample table: categorical fields are identical within a lung (one exception: VUILD65 has two ages, the first is taken),
# the sequencing saturation is averaged over its libraries, the number of cells, median UMI count and median mitochondrial
# fraction come from the cells of the object
lib.meta <- readr::read_csv(file.path(D, "sample_metadata.csv"), show_col_types = FALSE, na = c("", "NA", "Unknown")) %>%
  filter(Diagnosis %in% c("Control", "IPF"))
cell.meta <- read.csv(file.path(D, "cell_metadata.csv"), row.names = 1) %>% filter(Diagnosis %in% c("Control", "IPF"))
sample.meta <- lib.meta %>%
  group_by(Sample_Name) %>%
  summarise(Diagnosis = first(Diagnosis), Processing_site = first(Processing_site), Chemistry = first(Chemistry),
            Gender = first(Gender), Age = as.integer(first(Age)), Tobacco = first(Tobacco), Flowcell_ID = first(Flowcell_ID),
            seq.saturation = mean(readr::parse_number(Sequencing_Saturation))) %>%
  left_join(cell.meta %>% group_by(Sample_Name) %>%
              summarise(Sample_Source = first(Sample_Source), n.cells = n(), median.umi = median(nCount_RNA), percent.mt = median(percent.mt)),
            by = "Sample_Name") %>%
  tibble::column_to_rownames("Sample_Name") %>% as.data.frame()
sample.meta <- sample.meta[names(con$samples), c("Diagnosis", "Processing_site", "Sample_Source", "Chemistry", "Gender", "Age", "Tobacco",
                                                 "Flowcell_ID", "n.cells", "median.umi", "percent.mt", "seq.saturation")]

cell.groups <- con$misc$cell_metadata$cellType
counts <- Matrix::t(extractJointCountMatrix(con, raw = TRUE))   # genes x cells
writeExampleInputs("pf", D, counts = counts, sample.meta = sample.meta, sample.per.cell = extractSamplePerCell(con), cell.groups = cell.groups,
                   embedding = extractEmbedding(con), graph = extractCellGraph(con),
                   alternatives = list(harmony = list(embedding = extractEmbedding(seu), graph = extractCellGraph(seu))),
                   source = "Habermann et al. 2020 (Sci. Adv. 6:eaba1972; GSE135893): IPF and control lungs; the Conos object of the Cacoa preprint (graph and UMAP) and a Harmony kNN graph and UMAP of the same cells")
