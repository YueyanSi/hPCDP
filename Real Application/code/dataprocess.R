# MERFISH data processing
# Reference code: https://github.com/yinqiaoyan/BACT
options(MatrixGenerics.useNames = FALSE)
options(matrixStats.useNames = FALSE)
#In the following path settings, please change them to your local paths.
stopifnot(
  identical(getOption("MatrixGenerics.useNames"), FALSE),
  identical(getOption("matrixStats.useNames"), FALSE)
)
library(BiocSingular)
library(SingleCellExperiment)
library(scater)
library(matrixStats)
DataPreprocess <- function(sce, n.PCs=50, norm.type=c("logOnly", "logNorm"),
                           select.hvg=FALSE, n.HVGs=2000,
                           assay.type="logcounts", BSPARAM=ExactParam()) {
  
  ## Run PCA on HVGs, log-normalizing if necessary
  if (norm.type == "logOnly") {
    counts <- counts(sce)
    log_counts <- log(counts + 1)
    assays(sce)$logcounts <- log_counts
  } else if (norm.type == "logNorm") {
    sce <- logNormCounts(sce)
  }
  
  if (select.hvg) {
    dec <- modelGeneVar(sce, assay.type=assay.type)
    top <- getTopHVGs(dec, n=n.HVGs)
    rowData(sce)[["is.HVG"]] <- (rownames(sce) %in% top)
  } else {
    top <- rownames(sce)
  }
  sce <- runPCA(sce, subset_row=top, ncomponents=n.PCs,
                exprs_values=assay.type, BSPARAM=BSPARAM)
  return(sce)
}

dir <- "../data/raw_data/MERFISH_0.14_csv"


X_path <- file.path(dir, "X.csv")
X <- read.csv(X_path, row.names = 1, check.names = FALSE)
expr <- t(as.matrix(X))


coord_candidates <- list.files(dir, pattern = "^obsm_.*spatial.*\\.csv$", full.names = TRUE, ignore.case = TRUE)
if (length(coord_candidates) == 0) {
  stop("can't find spatial data, check if obsm_*spatial*.csv exists")
}
coord_path <- coord_candidates[1]
coord <- read.csv(coord_path, row.names = 1, check.names = FALSE)
coord <- as.matrix(coord[, 1:2, drop = FALSE])  

common_cells <- intersect(colnames(expr), rownames(coord))
if (length(common_cells) == 0) stop("colnames(expr) vs rownames(coord) can't match")

expr  <- expr[, common_cells, drop = FALSE]
coord <- coord[common_cells, , drop = FALSE]


sce <- SingleCellExperiment(assays = list(counts = expr))

colData(sce)$x <- coord[, 1]
colData(sce)$y <- coord[, 2]

is_integer_like <- all(abs(expr[1:min(1000, length(expr))] - round(expr[1:min(1000, length(expr))])) < 1e-8)


sce <- DataPreprocess(
  sce,
  n.PCs = 50,
  norm.type ="logOnly",
  select.hvg = FALSE,n.HVGs=2000,
  assay.type = "logcounts",
  BSPARAM = ExactParam()
)

pc50 <- reducedDim(sce, "PCA")
dim(pc50)
head(pc50)
out <- "../data/input_data/PC50_0.14.csv"
dir.create("E:/temp", showWarnings = FALSE)
write.csv(pc50, out)

out_dir <- "../data/raw_data/MERFISH_0.14_csv"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_file <- file.path(out_dir, "sce.RData")
save(sce, file = out_file)

