
# install.packages("clue")

library(clue)

#relabel function
relabel_by_overlap <- function(z, ref) {
  if (length(z) != length(ref)) stop("z and ref must have the same length")
  
  ref_labels <- sort(unique(ref))
  z_labels   <- sort(unique(z))
  
  tab <- table(factor(ref, levels = ref_labels),
               factor(z,   levels = z_labels))
  
  nr <- nrow(tab)
  nc <- ncol(tab)
  m  <- max(nr, nc)
  
  cost_mat <- matrix(0, nrow = m, ncol = m)
  cost_mat[1:nr, 1:nc] <- tab
  
  # Match each inferred cluster to a reference cluster.
  assignment <- solve_LSAP(t(cost_mat), maximum = TRUE)
  
  map <- setNames(rep(NA, length(z_labels)), z_labels)
  next_new_label <- max(ref_labels) + 1
  
  for (j in seq_along(z_labels)) {
    i <- assignment[j]
    if (i <= nr) {
      map[j] <- ref_labels[i]
    } else {
      map[j] <- next_new_label
      next_new_label <- next_new_label + 1
    }
  }
  
  relabeled <- unname(map[match(z, z_labels)])
  return(relabeled)
}

shape_palette <- c(
  1, 16,  # open and filled circles
  2, 17,  # open and filled triangles
  0, 15,  # open and filled squares
  5, 18   # open and filled diamonds
)

color_palette <- c(
  "#0072B2",  # blue
  "#E69F00",  # orange
  "#009E73",  # green
  "#CC79A7",  # purple
  "#D55E00",  # vermillion
  "#56B4E9",  # sky blue
  "#F0E442",  # yellow
  "#999999"   # grey
)


idx1 <- seq_len(nj[1])
idx2 <- nj[1] + seq_len(nj[2])

# Relabel methods fitted separately within each group.
relabel_separate <- function(z1, z2, ref) {
  c(relabel_by_overlap(z1, ref[idx1]), relabel_by_overlap(z2, ref[idx2]))
}

method_list <- list(
  `True labels` = list(c1 = c1.true, c2 = c2.true),
  hPCDP         = list(c1 = relabel_by_overlap(c1.minVI, c1.true),
                       c2 = relabel_by_overlap(c2.minVI, c2.true)),
  pPCDP         = list(c1 = relabel_by_overlap(c1.pool, c1.true),
                       c2 = relabel_by_overlap(c2.pool, c2.true)),
  sPCDP         = list(c1 = relabel_separate(c1.pcdp1, c1.pcdp2, c1.true),
                       c2 = relabel_separate(c2.pcdp1, c2.pcdp2, c2.true)),
  HDP           = list(c1 = relabel_by_overlap(c1.hdp, c1.true),
                       c2 = relabel_by_overlap(c2.hdp, c2.true)),
  GMM           = list(c1 = relabel_separate(c1.gmm1, c1.gmm2, c1.true),
                       c2 = relabel_separate(c2.gmm1, c2.gmm2, c2.true))
)

xlim_all <- range(X1)
ylim_all <- range(X2)


max_lab <- max(unlist(lapply(method_list, function(z) c(z$c1, z$c2))), na.rm = TRUE)

if (max_lab > length(shape_palette)) {
  stop("Not enough plotting symbols in shape_palette. Please extend it.")
}
if (max_lab > length(color_palette)) {
  stop("Not enough colors in color_palette. Please extend it.")
}

shapes <- shape_palette[1:max_lab]
colors <- color_palette[1:max_lab]

method_names <- names(method_list)
n_methods <- length(method_names)
panel_ids <- seq_len(2L * n_methods)
panel_letters <- letters[panel_ids]
row_gap <- 0.05
lay <- cbind(
  rbind(
    panel_ids[seq_len(n_methods)],
    rep(0L, n_methods),
    panel_ids[n_methods + seq_len(n_methods)]
  ),
  length(panel_ids) + 1L
)

old_par <- par("mar", "oma", "mgp", "tcl", "mfrow")
device_size <- dev.size("in")
plot_scale <- min(1, device_size[1L] / 10, device_size[2L] / 5)
point_cex <- 1.15 * plot_scale^0.7
text_scale <- 1.60 * plot_scale^0.76
layout(lay, widths = c(rep(1, n_methods), 0.70), heights = c(1, row_gap, 1))

par(mar = c(2.5, 2.8, 2.6, 0.8) * plot_scale,
    oma = c(2.4, 2.4, 0.5, 0) * text_scale,
    mgp = c(2, 0.7, 0) * plot_scale,
    tcl = -0.3 * plot_scale)

draw_panel <- function(x, y, c1, c2, main_text, sub_text = "") {
  plot(x, y,
       type = "n",
       xlim = xlim_all,
       ylim = ylim_all,
       xlab = "", ylab = "",
       main = main_text,
       sub = sub_text,
       cex.axis = text_scale,
       cex.main = 1.05 * text_scale,
       font.main = 2,
       cex.sub = 0.95 * text_scale,
       las = 1)
  
  points(x, y,
         pch = shapes[as.numeric(c1)],
         col = colors[as.numeric(c2)],
         cex = point_cex)
  box(lwd = 1)
}

for (j in seq_along(method_names)) {
  m <- method_names[j]
  res <- method_list[[m]]
  
  draw_panel(
    x = X1[idx1],
    y = X2[idx1],
    c1 = res$c1[idx1],
    c2 = res$c2[idx1],
    main_text = paste0("(", panel_letters[j], ") ", m)
  )
}

for (j in seq_along(method_names)) {
  m <- method_names[j]
  res <- method_list[[m]]
  
  draw_panel(
    x = X1[idx2],
    y = X2[idx2],
    c1 = res$c1[idx2],
    c2 = res$c2[idx2],
    main_text = paste0("(", panel_letters[j + n_methods], ") ", m)
  )
}

mtext("Dimension 1", side = 1, outer = TRUE, line = 1.3 * plot_scale,
      cex = 1.1 * text_scale)
mtext("Dimension 2", side = 2, outer = TRUE, line = 1.3 * plot_scale,
      cex = 1.1 * text_scale)

par(mar = c(1, 0.4, 2, 0.2) * plot_scale)
plot.new()

legend(x = 0.00, y =1,
       title = expression(C[1]),
       legend = 1:max_lab,
       pch = shapes[1:max_lab],
       col = "black",
       pt.cex = point_cex,
       cex = 0.95 * text_scale,
       bty = "n",
       y.intersp = 1.1)

legend(x = 0.00, y = 0.45,
       title = expression(C[2]),
       legend = 1:max_lab,
       pch = 16,
       col = colors[1:max_lab],
       pt.cex = point_cex,
       cex = 0.95 * text_scale,
       bty = "n",
       y.intersp = 1.1,
       xpd = NA)

layout(1)
par(old_par)
