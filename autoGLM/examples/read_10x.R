# Sparse single-cell RNA-seq 10x I/O + direct path-based autoglm() classification
set.seed(211)

# Simulate an 80-cell x 50-gene sparse scRNA-seq count matrix (2 cell types)
n_cells <- 80L; n_genes <- 50L
cell_type <- rep(c(0L, 1L), each = n_cells / 2L)
mu_mat <- matrix(0.4, n_cells, n_genes)
mu_mat[cell_type == 1L, 1:3] <- 4.5
mu_mat[cell_type == 0L, 4:5] <- 3.5
Y <- Matrix::Matrix(matrix(rpois(n_cells * n_genes, mu_mat), n_cells, n_genes),
                    sparse = TRUE)
rownames(Y) <- paste0("Cell_", seq_len(n_cells))
colnames(Y) <- paste0("Gene_", seq_len(n_genes))

# Write standard gzipped 10x Genomics Matrix Market directory & read back
d10x <- tempfile("sc_10x_")
write_10x(Y, d10x, format = "mtx", gzip = TRUE)
Y_read <- read_10x(d10x, min_cells = 3L, compute_offset = TRUE)
list(
  dim_read = dim(Y_read),
  exact_match = identical(as.matrix(Y_read[, colnames(Y_read)]),
                          as.matrix(Y[, colnames(Y_read)])),
  offset_range = round(range(attr(Y_read, "offset")), 3)
)

# Pass the 10x directory path directly to autoglm() to select marker genes
fit_sc <- autoglm(d10x, cell_type, family = binomial(),
                  ic = "support", ncores = 1L)
fit_sc$selected

unlink(d10x, recursive = TRUE)
