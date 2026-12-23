require(Rcpp)
require(RcppArmadillo)
require(mclust)
require(mcclust)
require(mcclust.ext)
require(cowplot)
require(ggplot2)
#In the following path settings, please change them to your local paths.
setwd("./Real Application")
sourceCpp("./code/hpcdp_function.cpp")

#Define data
path1 <- "./data/input_data/PC50_0.14.csv"
path2 <- "./data/input_data/PC50_0.24.csv"
path3 <- "./data/input_data/obsm_spatial_0.14.csv"
path4 <- "./data/input_data/obsm_spatial_0.24.csv"
X2_group1 <- read.csv(path1, row.names = 1, check.names = FALSE)
X2_group2 <- read.csv(path2, row.names = 1, check.names = FALSE)
X1_group1 <- read.csv(path3, row.names = 1, check.names = FALSE)
X1_group2 <- read.csv(path4, row.names = 1, check.names = FALSE)
# Confirm expression and coordinate rows refer to the same cells.
stopifnot(identical(rownames(X1_group1), rownames(X2_group1)),
          identical(rownames(X1_group2), rownames(X2_group2)))

set.seed(1996)
X2_group1 <- as.matrix(X2_group1[, 1:10])
X2_group2 <- as.matrix(X2_group2[, 1:10])
X1_group1 <- as.matrix(X1_group1)
X1_group2 <- as.matrix(X1_group2)
df1 <- read.csv("./data/input_data/obs_cells_0.14.csv", stringsAsFactors = FALSE)
df2 <- read.csv("./data/input_data/obs_cells_0.24.csv", stringsAsFactors = FALSE)
stopifnot(nrow(df1) == nrow(X1_group1), nrow(df2) == nrow(X1_group2))
align_metadata <- function(obs, ids) {
  candidates <- which(vapply(obs, function(z)
    !anyNA(z) && !anyDuplicated(z) && setequal(as.character(z), ids), logical(1)))
  if (length(candidates)) return(obs[match(ids, as.character(obs[[candidates[1]]])), , drop = FALSE])
  message("No cell-ID column detected in metadata; using its original row order. Verify this order.")
  obs
}
df1 <- align_metadata(df1, rownames(X1_group1))
df2 <- align_metadata(df2, rownames(X1_group2))
df <- rbind(df1, df2)

# Select the fourth, fifth and sixth most frequent cell classes across sections.
total1 <- nrow(X1_group1)
y <- as.integer(factor(df$cell_class))
top_vals <- names(sort(table(y), decreasing = TRUE))[c(4,5,6)]
idx <- which(y %in% top_vals)

idx1 <- idx[idx <= total1]
idx2 <- idx[idx > total1] - total1

X1_group1 <- X1_group1[idx1,]
X1_group2 <- X1_group2[idx2,]
X2_group1 <- X2_group1[idx1,]
X2_group2 <- X2_group2[idx2,]
X1_group1 <- scale(X1_group1)
X1_group2 <- scale(X1_group2)
X1 <- rbind(X1_group1, X1_group2)
X2 <- rbind(X2_group1, X2_group2)
n1 <- nrow(X1_group1)
n2 <- nrow(X1_group2)
n <- c(n1, n2)
print(n)

settings <- data.frame(
  K1 = c(5,5,5,10,15),
  K2 = c(5,10,15,5,5)
)
R <- 80000
B <- 30000
Th <- 2
small_cluster_size <- 5

resume_dir <- NULL
if (is.null(resume_dir)) {
  output_dir <- paste0("merfish_truncation_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  if (!dir.create(output_dir)) stop("Could not create a new results directory.")
} else {
  output_dir <- resume_dir
  if (!file.exists(file.path(output_dir, "data_and_settings.rds")))
    stop("Resume folder is missing data_and_settings.rds.")
}

true1 <- as.character(df$domain[idx])
true2 <- as.character(df$cell_class[idx])
groups <- rep(c("MERFISH_0.14", "MERFISH_0.24"), n)
group_indices <- split(seq_len(sum(n)), groups)
stopifnot(all(is.finite(X1)), all(is.finite(X2)),
          !anyNA(true1), !anyNA(true2), B > 0, B < R, Th >= 1)
set.seed(101)
c1.init <- Mclust(X1, G = 1:5)$classification
c2.init <- Mclust(X2, G = 1:5)$classification
sampling_seed <- 1996
run_data <- list(X1 = X1, X2 = X2, n = n, groups = groups,
                 true1 = true1, true2 = true2, settings = settings,
                 R = R, B = B, Th = Th, sampling_seed = sampling_seed,
                 c1.init = c1.init, c2.init = c2.init, small_cluster_size = small_cluster_size,
                 priors = list(mu01 = c(0, 0), sigma01 = 16 * diag(ncol(X1)),
                               mu02 = c(5, rep(0, ncol(X2) - 1)), sigma02 = 25 * diag(ncol(X2)),
                               alpha1 = 2, beta1 = 10, alpha2 = 2, beta2 = 1,
                               a1 = 1, b1 = 1, a2 = 1, b2 = 1,
                               rho_grid = seq(1e-2, 100, by = 0.5)))
data_path <- file.path(output_dir, "data_and_settings.rds")
if (file.exists(data_path)) {
  if (!identical(readRDS(data_path), run_data))
    stop("Resume folder has different data/settings. Use a new output folder.")
} else saveRDS(run_data, data_path)
write.csv(settings, file.path(output_dir, "K_settings.csv"), row.names = FALSE)

get_draws <- function(x) {
  x <- as.matrix(x)
  if (ncol(x) != sum(n)) stop("Unexpected label-matrix orientation.")
  if (nrow(x) == R) keep <- seq.int(B + 1L, R, by = Th)
  else if (nrow(x) == R - B) keep <- seq.int(1L, nrow(x), by = Th)
  else stop("Unexpected number of saved iterations; check the C++ sampler.")
  x[keep, , drop = FALSE]
}

save_view2_plot <- function(labels, truth, K, folder) {
  # Keep zero-count candidate clusters visible; include extra minVI labels if any.
  cluster_levels <- sort(unique(c(seq_len(K), labels)))
  tab <- as.data.frame(table(
    group = factor(groups, levels = names(group_indices)),
    true = factor(truth), inferred = factor(labels, levels = cluster_levels)))
  names(tab)[4] <- "count"
  denominator <- with(tab, ave(count, group, true, FUN = sum))
  tab$proportion <- ifelse(denominator > 0, tab$count / denominator, 0)
  
  p <- ggplot(tab, aes(x = inferred, y = true, fill = proportion)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.0f", 100 * proportion)), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    facet_wrap(~ group, nrow = 1) +
    labs(x = "Inferred cluster", y = "True label",
         title = "view2 row percentages", fill = "Proportion") +
    theme_minimal(base_size = 11) + theme(panel.grid = element_blank())
  
  width <- max(10, 0.65 * length(cluster_levels))
  ggsave(file.path(folder, "view2_confusion_percent.pdf"), p,
         width = width, height = 6, limitsize = FALSE)
  ggsave(file.path(folder, "view2_confusion_percent.png"), p,
         width = width, height = 6, dpi = 180, limitsize = FALSE)
}

analyse_view <- function(draws, truth, view, K, folder) {
  stopifnot(all(is.finite(draws)), all(draws == floor(draws)),
            all(draws >= 1 & draws <= K))
  message("  Computing PSM and minVI: ", view)
  psm <- mcclust::comp.psm(draws)
  set.seed(2027)
  labels <- mcclust.ext::minVI(psm, draws)$cl
  rm(psm)
  
  if (view == "view2") save_view2_plot(labels, truth, K, folder)
  ari <- vapply(group_indices, function(i) {
    mclust::adjustedRandIndex(truth[i], labels[i])
  }, numeric(1))
  data.frame(group = names(group_indices), view = view, ARI = unname(ari))
}

write_summary <- function(x, folder) {
  write.csv(x, file.path(folder, "ARI_and_cluster_summary.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
}

# Save each fit before postprocessing and refresh the combined ARI table.
all_summary <- list()
for (a in seq_len(nrow(settings))) {
  K1 <- settings$K1[a]
  K2 <- settings$K2[a]
  tag <- paste0("K1_", K1, "_K2_", K2)
  folder <- file.path(output_dir, tag)
  dir.create(folder, showWarnings = FALSE)
  fit_path <- file.path(folder, "fit.rds")
  message("Running ", tag)
  if (!file.exists(fit_path)) {
    set.seed(sampling_seed)
    fit <- gibbs_markov_multivariate_realdata_sigma(
      n, X1, X2, c1.init, c2.init,
      mu01 = c(0, 0), sigma01 = 16 * diag(ncol(X1)),
      mu02 = c(5, rep(0, ncol(X2) - 1)), sigma02 = 25 * diag(ncol(X2)),
      alpha1 = 2, beta1 = 10, alpha2 = 2, beta2 = 1,
      K1 = K1, K2 = K2, a1 = 1, b1 = 1, a2 = 1, b2 = 1,
      rho_grid = seq(1e-2, 100, by = .5), R = R, B = B)
    saveRDS(fit, fit_path)
  } else fit <- readRDS(fit_path)
  
  v1 <- analyse_view(get_draws(fit$c1), true1, "view1", K1, folder)
  v2 <- analyse_view(get_draws(fit$c2), true2, "view2", K2, folder)
  sm <- data.frame(K1 = K1, K2 = K2, rbind(v1, v2))
  write_summary(sm, folder)
  all_summary[[tag]] <- sm
  write_summary(do.call(rbind, all_summary), output_dir)
  rm(fit)
  invisible(gc())
}
capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
message("Saved results to: ", normalizePath(output_dir))
