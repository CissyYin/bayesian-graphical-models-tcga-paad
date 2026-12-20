# =============================================================================
# 02_real_data_analysis.R
# Real-data analysis (thesis Chapter 4): TCGA pancreatic adenocarcinoma (PAAD).
#   X: 3 RNA covariates (LY6D, BCAT1, ITGB6), Y: 9 RPPA proteins, n = 116 matched samples.
# Fits the three models, compares DIC and cluster sizes, and draws the posterior
# edge-probability heatmaps and network plots (thesis Figures 4.1-4.6).
#
# Data are not included in this repository (public TCGA data). Put the two
# pre-processed files in data/ before running:
#   data/rna_selected.csv   rows = samples, columns = LY6D, BCAT1, ITGB6
#   data/protein.csv        rows = samples, columns = the 9 RPPA proteins
#
# Restored from the code screenshots in the thesis appendix (Figures A.16-A.23).
# The original was one R Markdown file in which the functions in pxg_gw_functions.R
# came directly before this code: run pxg_gw_functions.R first.
# Chunk boundaries are marked "## ---- chunk ----".
# =============================================================================

# read data
X_raw <- read.csv("data/rna_selected.csv",
                  row.names = 1, check.names = FALSE)
Y_raw <- read.csv("data/protein.csv",
                  row.names = 1, check.names = FALSE)

# align samples (intersect on shared rownames and keep that order)
common_id <- intersect(rownames(X_raw), rownames(Y_raw))
X <- as.matrix(X_raw[common_id, , drop = FALSE])
Y <- as.matrix(Y_raw[common_id, , drop = FALSE])

# basic dimensions
n <- nrow(Y); p <- ncol(X); q <- ncol(Y)
stopifnot(n == 116, p == 3, q == 9)

# preprocessing: centring / scaling
# Y: centre (at least center=TRUE)
Y <- scale(Y, center = TRUE, scale = FALSE)

# X: optional standardisation (recommended when covariate scales differ a lot)
X <- scale(X, center = TRUE, scale = TRUE)
## ---- chunk ----
set.seed(2020)

# prior / hyper-parameters (matched to the data dimensions)
b      <- 3
D      <- diag(q)        # q=9
alphaG <- 0.1

mu0    <- rep(0, p)      # p=3
sigsq0 <- 1
b1     <- 1
b2     <- 1

M      <- 1
N      <- 5              # truncation (same as the simulation example)
B      <- 5              # graph flip sweeps per iteration (B=1 is too weak, >=5 recommended)

burnin <- 500
nmcmc  <- 1000

# initialise z0: length must be n=116, values in 1:N
z0 <- sample(1:N, n, replace = TRUE, prob = rep(1/N, N))

# 1) PxG_GW (joint: X + graph)
A <- PxG_GW(Y = Y, X = X, b = b, D = D, alphaG = alphaG,
            mu0 = mu0, sigsq0 = sigsq0, b1 = b1, b2 = b2,
            M = M, N = N, burnin = burnin, nmcmc = nmcmc, z0 = z0, B = B)

# 2) CovOnly_GW (clustering on covariates only)
Bfit <- CovOnly_GW(Y = Y, X = X, b = b, D = D, alphaG = alphaG,
                   mu0 = mu0, sigsq0 = sigsq0, b1 = b1, b2 = b2,
                   M = M, N = N, burnin = burnin, nmcmc = nmcmc, z0 = z0, B = B)

# 3) GraphOnly_GW (graph + Y only)
C <- GraphOnly_GW(Y = Y, X = X, b = b, D = D, alphaG = alphaG,
                  mu0 = mu0, sigsq0 = sigsq0, b1 = b1, b2 = b2,
                  M = M, N = N, burnin = burnin, nmcmc = nmcmc, z0 = z0, B = B)

# DIC comparison
DIC_table <- data.frame(
  Model = c("PxG_GW", "CovOnly_GW", "GraphOnly_GW"),
  DIC   = c(A$DIC,    Bfit$DIC,     C$DIC)
)
print(DIC_table)

# cluster sizes for each model (focus: PxG_GW)
tab_A <- sort(table(A$Label), decreasing = TRUE)
tab_B <- sort(table(Bfit$Label), decreasing = TRUE)
tab_C <- sort(table(C$Label), decreasing = TRUE)

cat("\nPxG_GW cluster sizes:\n"); print(tab_A)
cat("\nCovOnly_GW cluster sizes:\n"); print(tab_B)
cat("\nGraphOnly_GW cluster sizes:\n"); print(tab_C)
## ---- chunk ----
library(igraph)

## [make_graph_from_P() is used below, but its definition is not visible in the thesis screenshots]

plot_posterior_network <- function(P, node_names = NULL, thr = 0.5, main = ""){
  P2 <- P
  diag(P2) <- 0
  Adj <- (P2 >= thr) * 1
  g <- graph_from_adjacency_matrix(Adj, mode = "undirected", diag = FALSE)
  if(!is.null(node_names)) V(g)$name <- node_names

  plot(g,
       main = main,
       vertex.size = 25,
       vertex.label.cex = 0.9,
       edge.width = 2)
}
## ---- chunk ----
P_A <- apply(C$Gsum, c(1,2), mean)
node_names <- colnames(Y)

pdf("FigureA_graph_only.pdf", width = 7, height = 7)
plot_posterior_network(P_A, node_names, thr = 0.5, main = "Figure A: Graph-only (overall mean)")
dev.off()
## ---- chunk ----
# estimate one single-graph posterior edge probability matrix from all of Y (fixed structure)
P_B <- GraphEst(Y = Y, Adj0 = diag(q), b = b, D = D, alphaG = alphaG,
                burnin = 500, nmcmc = 1000)

pdf("FigureB_covariate_only_fixed_graph.pdf", width = 7, height = 7)
plot_posterior_network(P_B, node_names, thr = 0.5, main = "Figure B: Covariate-only (fixed overall graph)")
dev.off()
## ---- chunk ----
plot_graph_pretty <- function(g, layout_xy,
                              main = "",
                              max_label = 6,          # truncate labels longer than this
                              label_cex = 0.9,
                              fixed_node_size = 28,   # same size for every node
                              edge_base = 1.0,
                              edge_scale = 5.0){

  deg <- degree(g)

  # 1) fixed node size
  V(g)$size <- fixed_node_size

  # 2) truncate labels (no ellipsis)
  lab <- V(g)$name
  lab <- ifelse(nchar(lab) > max_label,
                substr(lab, 1, max_label),
                lab)

  # 3) node colour by degree: light blue -> dark blue
  #    degree rescaled to 0~1
  dmin <- min(deg); dmax <- max(deg)
  if(dmax == dmin){
    t <- rep(0.5, length(deg))
  } else {
    t <- (deg - dmin) / (dmax - dmin)
  }

  pal <- colorRampPalette(c("#dbe9f6", "#2b6cb0"))(101)  # light to dark blue
  V(g)$color <- pal[1 + round(t * 100)]

  # 4) edge width by posterior probability
  if(ecount(g) > 0){
    E(g)$width <- edge_base + edge_scale * E(g)$prob
  } else {
    E(g)$width <- 0
  }

  op <- par(mar = c(1.2, 1.2, 3.0, 1.2))
  on.exit(par(op), add = TRUE)

  plot(g,
       layout = layout_xy,
       main = main,

       vertex.size = V(g)$size,
       vertex.color = V(g)$color,
       vertex.frame.color = "#1f2937",   # dark grey border
       vertex.label = lab,

       # labels centred in the node
       vertex.label.cex = label_cex,
       vertex.label.color = "#111827",   # near black
       vertex.label.dist = 0,
       vertex.label.degree = 0,

       edge.width = E(g)$width,
       edge.color = "#9ca3af")           # light grey edges
}
## ---- chunk ----
# node names
node_names <- colnames(Y)

# posterior edge probability matrices for the three models (A / Bfit / C already fitted)
P_A <- apply(C$Gsum, c(1,2), mean)   # Figure A: graph-only overall mean

P_B <- GraphEst(Y = Y, Adj0 = diag(ncol(Y)), b = b, D = D, alphaG = alphaG,
                burnin = 500, nmcmc = 1000)   # Figure B: fixed overall graph

# PxG subtype: the largest cluster is subtype 1
tab_A <- sort(table(A$Label), decreasing = TRUE)
k1 <- as.integer(names(tab_A)[1])
idx1 <- which(A$Label == k1)
P_C <- apply(A$Gsum[,,idx1, drop = FALSE], c(1,2), mean)

# subtype 2 (optional)
k2 <- if(length(tab_A) >= 2) as.integer(names(tab_A)[2]) else NA
idx2 <- if(!is.na(k2)) which(A$Label == k2) else integer(0)
P_D <- if(length(idx2) > 0) apply(A$Gsum[,,idx2, drop = FALSE], c(1,2), mean) else NULL

# add row/column names (so igraph can use V(g)$name)
dimnames(P_A) <- list(node_names, node_names)
dimnames(P_B) <- list(node_names, node_names)
dimnames(P_C) <- list(node_names, node_names)
if(!is.null(P_D)) dimnames(P_D) <- list(node_names, node_names)

# threshold: 0.5 works; use 0.3 for denser graphs
thr <- 0.5

gA <- make_graph_from_P(P_A, thr); V(gA)$name <- node_names
gB <- make_graph_from_P(P_B, thr); V(gB)$name <- node_names
gC <- make_graph_from_P(P_C, thr); V(gC)$name <- node_names
gD <- if(!is.null(P_D)) { gd <- make_graph_from_P(P_D, thr); V(gd)$name <- node_names; gd } else NULL

# one shared layout from a "reference network": merge edges with pmax (so the layout sees every possible edge)
P_ref <- pmax(P_A, P_B, P_C, if(!is.null(P_D)) P_D else 0)
gRef <- make_graph_from_P(P_ref, thr); V(gRef)$name <- node_names

# circular layout (fixed order; reorder vertices first if a specific order is wanted)
layout_ref <- layout_in_circle(gRef)

# show directly on screen (RStudio Plots)
plot_graph_pretty(gA, layout_ref, main = "Figure A: Graph-only (overall mean)")
plot_graph_pretty(gB, layout_ref, main = "Figure B: Covariate-only (fixed overall graph)")
plot_graph_pretty(gC, layout_ref, main = sprintf("Figure C: PxG subtype %d (n=%d)", k1, length(idx1)))

# Figure D: skipped when the cluster has <10 samples; drop the if() to always draw it
if(!is.null(gD)){
  if(length(idx2) >= 10){
    plot_graph_pretty(gD, layout_ref, main = sprintf("Figure D: PxG subtype %d (n=%d)", k2, length(idx2)))
  } else {
    message(sprintf("Skip Figure D: cluster %d has only %d samples (<10)", k2, length(idx2)))
  }
}
## ---- chunk ----
library(ggplot2)
library(reshape2)

plot_edgeprob_triangle <- function(P, gene_names, title = "",
                                   threshold = 0.5,
                                   point_size = 4,          # larger red dots
                                   symmetric_points = TRUE  # TRUE = mark both triangles; FALSE = mark once
                                   ) {

  stopifnot(nrow(P) == ncol(P))
  q <- nrow(P)

  # force symmetry (guards against numerical error or a half-filled matrix)
  P <- (P + t(P)) / 2

  rownames(P) <- gene_names
  colnames(P) <- gene_names

  df <- melt(P, varnames = c("Var1", "Var2"), value.name = "prob")
  df$i <- match(as.character(df$Var1), gene_names)
  df$j <- match(as.character(df$Var2), gene_names)

  # key step: draw the whole matrix, no NA
  df$prob_show <- df$prob

  # diagonal in black
  df$prob_show[df$i == df$j] <- 1

  # axes: x in order, y reversed
  df$Var1 <- factor(df$Var1, levels = gene_names)
  df$Var2 <- factor(df$Var2, levels = rev(gene_names))

  # red dots: above the threshold
  if (symmetric_points) {
    # mark both triangles (fully symmetric)
    red_df <- subset(df, (i != j) & (prob_show > threshold))
  } else {
    # mark each edge once (cleaner)
    red_df <- subset(df, (i > j) & (prob_show > threshold))
  }

  ggplot(df, aes(x = Var1, y = Var2, fill = prob_show)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_point(data = red_df, color = "red",
               size = point_size, alpha = 0.85) +
    scale_fill_gradient(low = "white", high = "black",
                        limits = c(0, 1), name = "P(edge)") +
    coord_fixed() +
    labs(title = title) +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
      legend.title = element_text(size = 12),
      legend.text  = element_text(size = 10)
    )
}
## ---- chunk ----
gene_names <- colnames(Y)

# Figure A: Graph-only (overall mean)
P_A <- apply(C$Gsum, c(1,2), mean)
pA <- plot_edgeprob_triangle(P_A, gene_names, "Figure A: Graph-only (overall mean)", threshold = 0.5)
print(pA)

# Figure B: Covariate-only (fixed overall network)
P_B <- GraphEst(Y = Y, Adj0 = diag(ncol(Y)),
                b = b, D = D, alphaG = alphaG,
                burnin = 500, nmcmc = 1000)
pB <- plot_edgeprob_triangle(P_B, gene_names, "Figure B: Covariate-only (fixed overall graph)", threshold = 0.5)
print(pB)

# Figure C/D: PxG (one plot per cluster; skip clusters with <10 samples)
min_n <- 10
tabA <- sort(table(A$Label), decreasing = TRUE)
top2 <- as.integer(names(tabA))[1:min(2, length(tabA))]

# C
k1 <- top2[1]; idx1 <- which(A$Label == k1)
if(length(idx1) >= min_n){
  P_C <- apply(A$Gsum[,,idx1, drop = FALSE], c(1,2), mean)
  pC <- plot_edgeprob_triangle(P_C, gene_names,
                               sprintf("Figure C: PxG subtype %d (n=%d)", k1, length(idx1)),
                               threshold = 0.5)
  print(pC)
}

# D (if a second cluster exists)
if(length(top2) >= 2){
  k2 <- top2[2]; idx2 <- which(A$Label == k2)
  if(length(idx2) >= min_n){
    P_D <- apply(A$Gsum[,,idx2, drop = FALSE], c(1,2), mean)
    pD <- plot_edgeprob_triangle(P_D, gene_names,
                                 sprintf("Figure D: PxG subtype %d (n=%d)", k2, length(idx2)),
                                 threshold = 0.5)
    print(pD)
  } else {
    message(sprintf("Skip Figure D: cluster %d has only %d samples (<%d)", k2, length(idx2), min_n))
  }
}
