## Shared by prepare_<ds>_inputs.R: write the input of an example notebook in two forms with the same cells, genes and sample
## table, for R and for Python.
##   <out>/<ds>_inputs.rds   list(counts = genes x cells dgCMatrix of raw counts, sample.meta = data.frame (rows = samples),
##                           sample.per.cell, cell.groups = factors named by cell, embedding = cells x 2, graph = cells x cells
##                           symmetric dgCMatrix, alternatives = list(<name> = list(embedding, graph)), source = character)
##   <out>/<ds>_inputs.h5ad  X = cells x genes raw counts (float32), obs[sample, cell_type], obsm[X_umap] (+ X_umap_<name>),
##                           obsp[connectivities] (+ connectivities_<name>), uns[sample_meta], uns[source]
suppressMessages({ library(Matrix); library(igraph) })

asAdjacency <- function(g, cells) {
  A <- if (inherits(g, "igraph")) igraph::as_adjacency_matrix(g, attr = if ("weight" %in% igraph::edge_attr_names(g)) "weight" else NULL, sparse = TRUE) else as(g, "CsparseMatrix")
  A <- A[cells, cells]; A <- (A + Matrix::t(A)) / 2; as(A, "CsparseMatrix")
}

writeExampleInputs <- function(ds, out.dir, counts, sample.meta, sample.per.cell, cell.groups, embedding, graph, alternatives = list(), source = "") {
  cells <- intersect(intersect(colnames(counts), names(cell.groups)), intersect(names(sample.per.cell), rownames(embedding)))
  for (a in alternatives) cells <- intersect(cells, rownames(a$embedding))
  counts <- as(counts[, cells], "CsparseMatrix"); storage.mode(counts@x) <- "double"
  spc <- droplevels(as.factor(sample.per.cell[cells])); names(spc) <- cells
  obj <- list(counts = counts, sample.meta = sample.meta[levels(spc), , drop = FALSE], sample.per.cell = spc,
              cell.groups = setNames(droplevels(as.factor(cell.groups[cells])), cells), embedding = as.matrix(embedding[cells, 1:2]),
              graph = asAdjacency(graph, cells),
              alternatives = lapply(alternatives, function(a) list(embedding = as.matrix(a$embedding[cells, 1:2]), graph = asAdjacency(a$graph, cells))),
              source = source)
  dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(out.dir, sprintf("%s_inputs.rds", ds)); saveRDS(obj, f, compress = "xz")
  cat(sprintf("%s: %d cells, %d genes, %d samples, %d cell types; %.0f MB rds\n", ds, ncol(counts), nrow(counts), nlevels(spc), nlevels(obj$cell.groups), file.info(f)$size / 1e6))
  # the Python copy through Matrix Market files (removed afterwards)
  tmp <- file.path(out.dir, sprintf(".%s_tmp", ds)); dir.create(tmp, showWarnings = FALSE)
  writeMM(counts, file.path(tmp, "counts.mtx")); writeLines(rownames(counts), file.path(tmp, "genes.txt"))
  write.csv(data.frame(cell = cells, sample = as.character(spc), cell_type = as.character(obj$cell.groups)), file.path(tmp, "cells.csv"), row.names = FALSE)
  write.csv(cbind(sample = rownames(obj$sample.meta), obj$sample.meta), file.path(tmp, "samples.csv"), row.names = FALSE)
  writeMM(obj$graph, file.path(tmp, "graph.mtx")); write.csv(obj$embedding, file.path(tmp, "umap.csv"), row.names = FALSE)
  for (nm in names(obj$alternatives)) { writeMM(obj$alternatives[[nm]]$graph, file.path(tmp, sprintf("graph_%s.mtx", nm))); write.csv(obj$alternatives[[nm]]$embedding, file.path(tmp, sprintf("umap_%s.csv", nm)), row.names = FALSE) }
  writeLines(source, file.path(tmp, "source.txt"))
  py <- c("import sys, os, shutil, scipy.io, scipy.sparse as sp, numpy as np, pandas as pd, anndata",
          "t, out, alts = sys.argv[1], sys.argv[2], [a for a in sys.argv[3].split(',') if a]",
          "m = sp.csr_matrix(scipy.io.mmread(f'{t}/counts.mtx').T).astype(np.float32); genes = open(f'{t}/genes.txt').read().split()",
          "cells = pd.read_csv(f'{t}/cells.csv'); meta = pd.read_csv(f'{t}/samples.csv', index_col=0); meta.index = meta.index.astype(str)",
          "obs = pd.DataFrame({'sample': cells['sample'].astype(str).to_numpy(), 'cell_type': cells['cell_type'].astype(str).to_numpy()}, index=cells['cell'].astype(str))",
          "ad = anndata.AnnData(X=m, obs=obs, var=pd.DataFrame(index=genes))",
          "ad.obsm['X_umap'] = pd.read_csv(f'{t}/umap.csv').to_numpy(); ad.obsp['connectivities'] = sp.csr_matrix(scipy.io.mmread(f'{t}/graph.mtx'))",
          "for a in alts: ad.obsm[f'X_umap_{a}'] = pd.read_csv(f'{t}/umap_{a}.csv').to_numpy(); ad.obsp[f'connectivities_{a}'] = sp.csr_matrix(scipy.io.mmread(f'{t}/graph_{a}.mtx'))",
          "ad.uns['sample_meta'] = meta; ad.uns['source'] = open(f'{t}/source.txt').read().strip(); ad.write_h5ad(out, compression='gzip')",
          "shutil.rmtree(t); print('h5ad %.0f MB' % (os.path.getsize(out) / 1e6))")
  pyf <- file.path(out.dir, sprintf(".%s_write.py", ds)); writeLines(py, pyf)
  h5 <- file.path(out.dir, sprintf("%s_inputs.h5ad", ds))
  st <- system2("python", c(pyf, tmp, h5, shQuote(paste(names(obj$alternatives), collapse = ","))))   # quoted: an empty list of alternatives stays an argument
  invisible(file.remove(pyf))
  if (st != 0 || !file.exists(h5)) stop(sprintf("the Python copy %s was not written (exit %d)", h5, st))
  invisible(obj)
}
