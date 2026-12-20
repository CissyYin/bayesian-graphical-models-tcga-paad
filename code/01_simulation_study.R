# =============================================================================
# 01_simulation_study.R
# Simulation study (thesis Chapter 5): 300 samples, 3 variables, 3 covariate regimes.
# Fits PxG-GW, Covariate-only GW and Graph-only GW, then scores clustering (ARI)
# and edge recovery (precision / recall / F1) against the known truth.
#
# Restored from the code screenshots in the thesis appendix (Figures A.1-A.7).
# Lines 1-5 and 111-117 of the original script are not visible in the screenshots.
# Runtime: about 4 minutes (3 models x 1,500 MCMC iterations, single core).
# Note: needs line 106 of pxg_gw_functions.R, which is not visible in the thesis (see code/README.md).
# =============================================================================

## loading libraries
library(huge)
library(invgamma)
library(BDgraph)

## reading functions for the simulation study
## "PxG-GW.R" contains all functions for Gaussian-G-Wishart model (section 3.2.1)
source("pxg_gw_functions.R")

## generating simulation data from the 3-dimensional GGM in section 4.1
## first, generating covariate x
set.seed(2020)
x = rep(0, 300)
x[1:100] = runif(100, -1, -1/3)
x[101:200] = runif(100, -1/3, 1/3)
x[201:300] = runif(100, 1/3, 1)
x = x[order(x)]

## true precision matrix as a piecewise function of x
Omega = function(i, x){
  Omega = diag(3)*1.2
  if(i == 1){
    Omega[1,2] = Omega[2,1] = 0
    Omega[1,3] = Omega[3,1] = -0.75*x+0.25
    Omega[2,3] = Omega[3,2] = 0.75*x+1.25
  }
  if(i == 2){
    Omega[1,2] = Omega[2,1] = 0.75*x+0.75
    Omega[1,3] = Omega[3,1] = 0
    Omega[2,3] = Omega[3,2] = -0.75*x+0.75
  }
  if(i == 3){
    Omega[1,2] = Omega[2,1] = -0.75*x+1.25
    Omega[1,3] = Omega[3,1] = 0.75*x+0.25
    Omega[2,3] = Omega[3,2] = 0
  }
  return(Omega)
}

## true graph as a function of x
G0 = function(i, x){
  Omega = diag(3)
  if(i == 1){
    Omega[1,2] = Omega[2,1] = 0
    Omega[1,3] = Omega[3,1] = 1
    Omega[2,3] = Omega[3,2] = 1
  }
  if(i == 2){
    Omega[1,2] = Omega[2,1] = 1
    Omega[1,3] = Omega[3,1] = 0
    Omega[2,3] = Omega[3,2] = 1
  }
  if(i == 3){
    Omega[1,2] = Omega[2,1] = 1
    Omega[1,3] = Omega[3,1] = 1
    Omega[2,3] = Omega[3,2] = 0
  }
  return(Omega)
}

## generating response y according to the true precision matrix
y = matrix(0, 300, 3)
for(i in 1:100){
  temp = solve(Omega(1, x[i]))
  y[i,] = t(t(chol(temp))%*%rnorm(3,0,1))
}
for(i in 101:200){
  temp = solve(Omega(2, x[i]))
  y[i,] = t(t(chol(temp))%*%rnorm(3,0,1))
}
for(i in 201:300){
  temp = solve(Omega(3, x[i]))
  y[i,] = t(t(chol(temp))%*%rnorm(3,0,1))
}

x = matrix(x, 300, 1)
Y = apply(y, 2, function(x) (x-mean(x))/sd(x))
X = apply(x, 2, function(x) (x-mean(x))/sd(x))

# name the columns (otherwise colnames(Y) is NULL)
colnames(Y) <- paste0("Var", 1:ncol(Y))   # Var1 Var2 Var3
colnames(X) <- paste0("X", 1:ncol(X))

## fitting simulation data with the proposed PxG model
set.seed(2020)
A = PxG_GW(Y = Y, X = X, b = 3, D = diag(3), alphaG = 0.1,
           mu0 = as.vector(rep(0,1)), sigsq0 = 1, b1 = 1, b2 = 1, M = 1, N = 5,
           burnin = 500, nmcmc = 1000, z0 = sample(1:15, 300, TRUE, rep(1/15, 15)), B = 1)
A$DIC # 2193.304
save(A, file="Example1A.RData")

## fitting simulation data with the covariate-only model
set.seed(2020)
B = CovOnly_GW(Y = Y, X = X, b = 3, D = diag(3), alphaG = 0.1,
               mu0 = as.vector(rep(0,1)), sigsq0 = 1, b1 = 1, b2 = 1, M = 1, N = 5,
               burnin = 500, nmcmc = 1000, z0 = sample(1:15, 300, TRUE, rep(1/15, 15)))
B$DIC # 2584.573
save(B, file="Example1B.RData")

## fitting simulation data with the graph-only model
set.seed(2020)
C = GraphOnly_GW(Y = Y, X = X, b = 3, D = diag(3), alphaG = 0.1,
                 mu0 = as.vector(rep(0,1)), sigsq0 = 1, b1 = 1, b2 = 1, M = 1, N = 5,
                 burnin = 500, nmcmc = 1000, z0 = sample(1:15, 300, TRUE, rep(1/15, 15)), B = 1)
C$DIC # 3189.946
save(C, file="Example1C.RData")

## [lines 111-117 are not visible in the thesis screenshots]

## sequence of x values used for plotting
xseq = seq(-1, 1, by = 0.01)

## generating true edge and partial correlation sequences for plot purposes
Gseq = Oseq = array(0, c(3,3,length(xseq)))
for(i in 1:length(xseq)){
  if(xseq[i]<(-1/3)) { Oseq[,,i] = Omega(1, xseq[i]); Gseq[,,i] = G0(1, xseq[i]) }
  if(xseq[i]>1/3)    { Oseq[,,i] = Omega(3, xseq[i]); Gseq[,,i] = G0(3, xseq[i]) }
  if((xseq[i]>-1/3)&&(xseq[i]<1/3))
  { Oseq[,,i] = Omega(2, xseq[i]); Gseq[,,i] = G0(2, xseq[i]) }
}

## true partial correlation sequences
w12 = Oseq[1,2,]/1.2
w13 = Oseq[1,3,]/1.2
w23 = Oseq[2,3,]/1.2

## true edge sequences
e12 = Gseq[1,2,]
e13 = Gseq[1,3,]
e23 = Gseq[2,3,]

## the following codes are for generating Figure 3 and 4 in section 4.1
## loading libraries for plot
library(ggplot2)
library(ggpubr)

## plot Figure 3
a = A$Gsum[1,2,]
temp1 = data.frame(x1 = xseq, y1 = e12)
post = lowess(x, a, f = 0.3)
temp2 = data.frame(x2 = post$x, y2=post$y)
p1 = ggplot() +
  geom_line(temp1, mapping = aes(x=x1,y=y1, color = "true edge inclusion probability"), size = 0.6) +
  geom_line(temp2, mapping = aes(x=x2,y=y2, color = "PxG posterior edge inclusion probability"), size = 0.6) +
  scale_colour_manual(values = c("true edge inclusion probability" = "black", "PxG posterior edge inclusion probability" = "red")) +
  xlab("x") + ylab(expression(p[12])) + labs(color = "") +
  theme(axis.text = element_text(size = 12),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16,face = "bold"),
        legend.text = element_text(size = 14))

a = A$Gsum[1,3,]
temp1 = data.frame(x1=xseq, y1=e13)
post = lowess(x, a, f=0.3)
temp2 = data.frame(x2=post$x, y2=post$y)
p2 = ggplot() +
  geom_line(temp1, mapping=aes(x=x1,y=y1, color = "true edge inclusion probability"), size = 0.6) +
  geom_line(temp2, mapping=aes(x=x2,y=y2, color = "PxG posterior edge inclusion probability"), size = 0.6) +
  scale_colour_manual(values = c("true edge inclusion probability" = "black", "PxG posterior edge inclusion probability" = "red")) +
  xlab("x") + ylab(expression(p[13])) + labs(color = "") +
  theme(axis.text=element_text(size=12),
        axis.title.x=element_text(size=16),
        axis.title.y=element_text(size=16,face="bold"),
        legend.text = element_text(size=14))

a = A$Gsum[2,3,]
temp1 = data.frame(x1=xseq, y1=e23)
post = lowess(x, a, f=0.3)
temp2 = data.frame(x2=post$x, y2=post$y)
p3 = ggplot() +
  geom_line(temp1, mapping=aes(x=x1,y=y1, color = "true edge inclusion probability"), size = 0.6) +
  geom_line(temp2, mapping=aes(x=x2,y=y2, color = " PxG posterior edge inclusion probability"), size = 0.6) +
  scale_colour_manual(values = c("true edge inclusion probability" = "black", " PxG posterior edge inclusion probability" = "red")) +
  xlab("x") + ylab(expression(p[23])) + labs(color = "") +
  theme(axis.text=element_text(size=12),
        axis.title.x=element_text(size=16),
        axis.title.y=element_text(size=16,face="bold"),
        legend.text = element_text(size=14))

p0 = ggarrange(p1, p2, p3, ncol = 3, nrow = 1, common.legend = TRUE); p0
################################################

## ==========================
## Evaluation + visualization
## ==========================
library(mclust)
library(ggplot2)
library(reshape2)
library(cowplot)

# 1) true cluster label (regime) for each sample
x_vec <- as.vector(x)   # x is 300x1 matrix at this stage
true_z <- ifelse(x_vec < -1/3, 1,
                 ifelse(x_vec >  1/3, 3, 2))

# 2) true graphs for regime 1/2/3 (3x3), diagonal set to 0
true_G <- list(G0(1, 0), G0(2, 0), G0(3, 0))
for(r in 1:3) diag(true_G[[r]]) <- 0

# 3) clustering accuracy (ARI)
ARI_PxG   <- adjustedRandIndex(true_z, A$Label)
ARI_Cov   <- adjustedRandIndex(true_z, B$Label)
ARI_Gonly <- adjustedRandIndex(true_z, C$Label)
print(c(PxG=ARI_PxG, CovOnly=ARI_Cov, GraphOnly=ARI_Gonly))

# 4) graph metrics (F1/MCC) comparing true vs inferred (thresholded)
calc_graph_metrics <- function(true_adj, prob_mat, thr = 0.5){

  stopifnot(nrow(true_adj) == ncol(true_adj))
  stopifnot(all(dim(true_adj) == dim(prob_mat)))

  ind <- which(upper.tri(true_adj), arr.ind = TRUE)

  true_e <- as.integer(true_adj[ind] != 0)          # true edges (0/1)
  pred_e <- as.integer(prob_mat[ind] > thr)         # predicted edges (0/1)

  TP <- sum(true_e == 1 & pred_e == 1)
  FP <- sum(true_e == 0 & pred_e == 1)
  FN <- sum(true_e == 1 & pred_e == 0)
  TN <- sum(true_e == 0 & pred_e == 0)

  precision <- ifelse((TP + FP) == 0, NA, TP / (TP + FP))
  recall    <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))     # sensitivity
  F1        <- ifelse(is.na(precision) | is.na(recall) | (precision + recall) == 0,
                      NA, 2 * precision * recall / (precision + recall))

  specificity <- ifelse((TN + FP) == 0, NA, TN / (TN + FP))   # TNR
  bal_acc     <- ifelse(is.na(recall) | is.na(specificity),
                        NA, 0.5 * (recall + specificity))

  c(F1=F1, Precision=precision, Recall=recall,
    Specificity=specificity, BalancedAcc=bal_acc,
    TP=TP, FP=FP, FN=FN, TN=TN,
    E_true=sum(true_e), E_pred=sum(pred_e))
}
# helper: average sample-specific posterior probs within each true regime
get_regime_prob_from_Gsum <- function(Gsum, true_z){
  lapply(1:3, function(r){
    idx <- which(true_z == r)
    apply(Gsum[,,idx, drop=FALSE], c(1,2), mean)
  })
}

PxG_prob_by_regime   <- get_regime_prob_from_Gsum(A$Gsum, true_z)
Gonly_prob_by_regime <- get_regime_prob_from_Gsum(C$Gsum, true_z)

# CovOnly has no graph output -> post-hoc GraphEst within each true regime
Cov_prob_by_regime <- lapply(1:3, function(r){
  idx <- which(true_z == r)
  GraphEst(Y = Y[idx,,drop=FALSE], Adj0 = diag(ncol(Y)),
           b = 3, D = diag(ncol(Y)), alphaG = 0.1,
           burnin = 500, nmcmc = 1000)
})

thr <- 0.5

score_by_model <- function(prob_list, true_G, thr){
  per_regime <- do.call(rbind, lapply(1:3, function(r){
    out <- calc_graph_metrics(true_G[[r]], prob_list[[r]], thr)
    c(Regime=r, out)
  }))
  per_regime <- as.data.frame(per_regime)

  avg <- colMeans(per_regime[, c("F1","Precision","Recall","Specificity","BalancedAcc")],
                  na.rm = TRUE)

  list(per_regime=per_regime, avg=avg)
}

S_PxG   <- score_by_model(PxG_prob_by_regime, true_G, thr)
S_Cov   <- score_by_model(Cov_prob_by_regime, true_G, thr)
S_Gonly <- score_by_model(Gonly_prob_by_regime, true_G, thr)

print(S_PxG$per_regime); print(S_PxG$avg)
print(S_Cov$per_regime); print(S_Cov$avg)
print(S_Gonly$per_regime); print(S_Gonly$avg)

# 5) visualization: True vs inferred P(edge) matrices (per regime)
plot_prob_matrix <- function(P, gene_names, title="", thr=0.5){

  # === key step: set dimnames, otherwise Var1/Var2 become 1,2,3 or NA after melt ===
  rownames(P) <- gene_names
  colnames(P) <- gene_names

  P <- (P + t(P))/2
  diag(P) <- 1

  # === key step: give melt explicit varnames/value.name ===
  df <- melt(P, varnames = c("Var1","Var2"), value.name = "prob")

  df$Var1 <- factor(df$Var1, levels=gene_names)
  df$Var2 <- factor(df$Var2, levels=rev(gene_names))
  red_df <- subset(df, Var1!=Var2 & prob>thr)

  ggplot(df, aes(Var1, Var2, fill=prob)) +
    geom_tile(color="white") +
    geom_point(data=red_df, color="red", size=2.5, alpha=0.85) +
    scale_fill_gradient(low="white", high="black", limits=c(0,1), name="P(edge)") +
    coord_fixed() + labs(title=title) +
    theme_minimal(base_size=10) +
    theme(axis.title=element_blank(),
          panel.grid=element_blank(),
          axis.text.x=element_text(angle=60, hjust=1, size=7),
          axis.text.y=element_text(size=7),
          plot.title=element_text(hjust=0.5, face="bold"))
}


plot_true_adj <- function(G, gene_names, title=""){

  # === key step: set dimnames ===
  rownames(G) <- gene_names
  colnames(G) <- gene_names

  G2 <- G
  diag(G2) <- 1

  df <- melt(G2, varnames = c("Var1","Var2"), value.name = "val")

  df$Var1 <- factor(df$Var1, levels=gene_names)
  df$Var2 <- factor(df$Var2, levels=rev(gene_names))

  ggplot(df, aes(Var1, Var2, fill=val)) +
    geom_tile(color="white") +
    scale_fill_gradient(low="white", high="black", limits=c(0,1), guide="none") +
    coord_fixed() + labs(title=title) +
    theme_minimal(base_size=10) +
    theme(axis.title=element_blank(),
          panel.grid=element_blank(),
          axis.text.x=element_text(angle=60, hjust=1, size=7),
          axis.text.y=element_text(size=7),
          plot.title=element_text(hjust=0.5, face="bold"))
}

plot_true_vs_inferred_by_regime <- function(true_G, prob_list, gene_names, model_name, thr=0.5){
  plist <- list()
  for(r in 1:3){
    plist <- c(plist, list(
      plot_true_adj(true_G[[r]], gene_names, title=paste0("True (Regime ", r, ")")),
      plot_prob_matrix(prob_list[[r]], gene_names, title=paste0(model_name, " (Regime ", r, ")"), thr=thr)
    ))
  }
  plot_grid(plotlist=plist, ncol=2, align="hv")
}

gene_names <- colnames(Y)
p_PxG   <- plot_true_vs_inferred_by_regime(true_G, PxG_prob_by_regime, gene_names, "PxG", thr)
p_Cov   <- plot_true_vs_inferred_by_regime(true_G, Cov_prob_by_regime, gene_names, "CovOnly(post-hoc)", thr)
p_Gonly <- plot_true_vs_inferred_by_regime(true_G, Gonly_prob_by_regime, gene_names, "Graph-only", thr)

print(p_PxG)
print(p_Cov)
print(p_Gonly)

# optional: summary table
summary_table <- data.frame(
  Model = c("PxG_GW","CovOnly_GW","GraphOnly_GW"),
  DIC   = c(A$DIC, B$DIC, C$DIC),
  ARI   = c(ARI_PxG, ARI_Cov, ARI_Gonly),

  F1          = c(S_PxG$avg["F1"],          S_Cov$avg["F1"],          S_Gonly$avg["F1"]),
  Precision   = c(S_PxG$avg["Precision"],   S_Cov$avg["Precision"],   S_Gonly$avg["Precision"]),
  Recall      = c(S_PxG$avg["Recall"],      S_Cov$avg["Recall"],      S_Gonly$avg["Recall"]),
  Specificity = c(S_PxG$avg["Specificity"], S_Cov$avg["Specificity"], S_Gonly$avg["Specificity"]),
  BalancedAcc = c(S_PxG$avg["BalancedAcc"], S_Cov$avg["BalancedAcc"], S_Gonly$avg["BalancedAcc"])
)
print(summary_table)
