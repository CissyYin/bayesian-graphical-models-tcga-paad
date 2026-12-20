# =============================================================================
# pxg_gw_functions.R
# Model functions for the Gaussian G-Wishart graphical models:
#   PxG_GW()       covariate-assisted model (clusters from covariates X and graphs of Y)
#   CovOnly_GW()   clusters from covariates only
#   GraphOnly_GW() clusters from graphs only
#   GraphEst()     single-graph posterior edge probabilities (birth-death style flips)
#
# Adapted from the supplementary code of Niu, Ni, Pati & Mallick (2024),
# "Covariate-Assisted Bayesian Graph Learning for Heterogeneous Data", JASA,
# https://doi.org/10.1080/01621459.2023.2233744
#
# Restored from the code screenshots in the thesis appendix (Figures A.8-A.16).
# Lines 1-49 and line 106 of the original are not visible in the screenshots
# (marked below); nothing has been filled in.
#
# KNOWN ISSUE (kept as in the thesis so the reported numbers can be reproduced):
# in getlogTotLikeX() and getlogTotLike() the line `lgoTotX = logTotX + ...` has a
# typo, so logTotX is never updated and the covariate part of the likelihood is 0
# in the DIC. The fix is to write `logTotX = logTotX + ...`; this changes the DIC values.
# =============================================================================

library(invgamma)
library(BDgraph)


UpdateCovParam = function(z, N, X, mu0, sigsq0, b1, b2){
  p = ncol(X)
  xMu = matrix(0, p, N)
  xSigSq = rep(1, N)

  for(i in 1:N){
    indi = which(z==i)
    ni = length(indi)
    Xi = X[indi, , drop = FALSE]

    if(ni==0){
      xSigSq[i] = rinvgamma(1, shape = b1, rate = b2)
      xMu[, i] = mu0 + sqrt(sigsq0*xSigSq[i]) * rnorm(p)
    }
    else{
      postb1 = b1 + 0.5*ni*p;
      munew = apply(Xi, 2, sum) + mu0/sigsq0
      sigsqnew = sigsq0/(ni*sigsq0+1)
      TSS = sum(Xi^2) + sum(mu0^2)/sigsq0 - sum(munew^2)*sigsqnew
      postb2 = b2 + 0.5*TSS
      xSigSq[i] = rinvgamma(1, shape = postb1, rate = postb2)

      postMu = munew*sigsqnew
      postSigSq = xSigSq[i]*sigsqnew
      xMu[,i] = postMu + sqrt(postSigSq) * rnorm(p)
    }
  }

  return(list(xMu = xMu, xSigSq = xSigSq))
}


CovlogLike = function(x, mu, sigsq){
  p = length(x)
  tss = sum((x-mu)^2)
  return(-0.5*p*log(sigsq)-tss/(2*sigsq))
}


DrawGraph = function(alphaG, q){
  Adj = diag(rep(1,q))
  edges = rbinom(q*(q-1)/2, 1, alphaG)
  Adj[lower.tri(Adj, diag = FALSE)] = edges
  Adj = t(Adj) + Adj - diag(rep(1,q))
  return(Adj)
}


LogMarginG = function(S, Adj, n, b, D){
  require(BDgraph)
  logconst1 = gnorm(Adj, b+n, D+S, 100)
  logconst2 = gnorm(Adj, b, D, 100)
  ## [line 106 is not visible in the thesis screenshot; see code/README.md]
}


UpdateGraphParam0 = function(z, N, Y, b, D, alphaG, B){
  q = ncol(Y)
  ListG = ListOmg = array(diag(q), c(q,q,N))
  upperind = which(upper.tri(diag(q))==TRUE)

  for(i in 1:N){
    indi = which(z==i)
    ni = length(indi)

    if(ni==0){
      ListG[,,i] = DrawGraph(alphaG, q)
      ListOmg[,,i] = rgwish(n=1, adj=ListG[,,i], b=b, D=D)
    }
    else{
      Yi = Y[indi,,drop = FALSE]
      Si = t(Yi)%*%Yi
      Adj = diag(q)
      for(round in 1:B){

        for(j in upperind){
          Adjt = Adj
          if(Adjt[j] == 0){
            Adjt[j] = 1
            Adjt = t(Adjt)
            Adjt[j] = 1
            prop = alphaG/(1-alphaG)
          }
          else{
            Adjt[j] = 0
            Adjt = t(Adjt)
            Adjt[j] = 0
            prop = (1-alphaG)/alphaG
          }
          r = LogMarginG(Si, Adjt, ni, b, D) - LogMarginG(Si, Adj, ni, b, D) + log(prop)
          if(r>log(runif(1))){ Adj = Adjt }
        }

      }
      ListG[,,i] = Adj; ListOmg[,,i] = rgwish(n=1, adj=ListG[,,i], b=b+ni, D=D+Si)
    }
  }

  return(list(ListG=ListG, ListOmg = ListOmg))
}


GraphUpdate = function(Y, Adj0, b, D, alphaG, B){

  Adj <- Adj0
  n <- nrow(Y)
  q <- ncol(Y)
  S <- t(Y) %*% Y
  upperind <- which(upper.tri(Adj))

  for(rounds in 1:B){
    for(flipind in upperind){

      # explicit initialisation
      Adjt <- Adj

      if(Adjt[flipind] == 0){
        Adjt[flipind] <- 1
        Adjt <- t(Adjt)
        Adjt[flipind] <- 1
        prop <- alphaG / (1 - alphaG)
      } else {
        Adjt[flipind] <- 0
        Adjt <- t(Adjt)
        Adjt[flipind] <- 0
        prop <- (1 - alphaG) / alphaG
      }

      r <- LogMarginG(S, Adjt, n, b, D) -
           LogMarginG(S, Adj,  n, b, D) +
           log(prop)

      if(r > log(runif(1))){
        Adj <- Adjt
      }
    }
  }

  return(Adj)
}



UpdateGraphParam = function(z, N, Y, b, D, alphaG, B){
  q = ncol(Y)
  ListG = ListOmg = array(diag(q), c(q,q,N))

  for(i in 1:N){
    indi = which(z==i)
    ni = length(indi)
    if(ni==0){
      ListG[,,i] = DrawGraph(alphaG, q)
      ListOmg[,,i] = rgwish(1, ListG[,,i], b, D)
    }
    else{
      Yi = Y[indi, , drop = FALSE]
      ListG[,,i] = GraphUpdate(Yi, diag(q), b, D, alphaG, B)
      ListOmg[,,i] = rgwish(n=1, adj=ListG[,,i], b=b+ni, D=D+t(Yi)%*%Yi)
    }
  }

  return(list(ListG=ListG, ListOmg=ListOmg))
}


getMemberMat = function(z){
  n = length(z)
  Membership = matrix(0, n, n)
  for(cls in unique(z)){
    ind = which(z==cls)
    Membership[ind, ind] = 1
  }
  diag(Membership) = 0
  return(Membership)
}


getlogTotLikeX = function(X, z, mu0, sigsq0, b1, b2){
  zs = unique(z)
  logTotX = 0
  for(i in zs){
    id = which(z==i)
    lgoTotX = logTotX + logMultiX(X[id, , drop=FALSE], mu0, sigsq0, b1, b2)   # KNOWN ISSUE: typo, see header
  }
  return(logTotX)
}


getLogLikeY = function(Y, Adj0, b, D, alphaG, nmc, burnin, nmcmc){
  Adj = Adj0
  logTotY = rep(0, nmcmc)
  for(i in 1:(burnin+nmcmc)){
    Adj = GraphUpdate(Y, Adj0, b, D, alphaG, 1)
    if(i>burnin){ logTotY[i-burnin] = logMarginLikeY(Y, Adj, b, D, 100) }
  }
  return(logTotY)
}


CovOnly_GW = function(Y, X, b, D, alphaG, mu0, sigsq0, b1, b2, M, N, burnin, nmcmc, z0, B){
  n = nrow(Y)
  q = ncol(Y)
  p = ncol(X)
  Z = matrix(0, nrow = nmcmc, ncol = n)
  Membership = array(0, c(n,n,nmcmc))
  SUM = matrix(0, n, n)
  z = z0

  V = rep(0, N); V[N] = 1
  prob = rep(0, N); nc = rep(0, N)
  weights = rep(0, N)

  xMu = matrix(0, p, N)
  xSigSq = rep(1, N)

  vlogTotLikeX = rep(0, nmcmc)

  for(iter in 1:(burnin+nmcmc)){
    print(paste("iteration i = ", iter))

    for(i in 1:N){ zi = which(z==i); nc[i] = length(zi) }
    for(i in 1:(N-1)){ V[i] = rbeta(1, 1+nc[i], M+sum(nc[(i+1):N])) }
    Vp = 1 - V; prob[1] = V[1]
    for(i in 2:N){ prob[i] = V[i]*prod(Vp[1:(i-1)]) }

    for(i in 1:n){
      for(j in 1:N){
        weights[j] = log(prob[j])
        weights[j] = weights[j] + CovlogLike(X[i,,drop=FALSE], xMu[,j], xSigSq[j])
      }

      maxweight = max(weights)
      weights = weights - maxweight
      weights = exp(weights)
      weights = weights/sum(weights)
      z[i] = sample(1:N, 1, prob = weights)
    }

    print(paste("unique z = ", length(unique(z)) ))
    Cov = UpdateCovParam(z, N, X, mu0, sigsq0, b1, b2)
    xMu = Cov$xMu; xSigSq = Cov$xSigSq

    if(iter>burnin){
      Z[iter-burnin, ] = z
      Membership[,, iter-burnin] = getMemberMat(as.vector(z))
      SUM = SUM + Membership[,, iter-burnin]

      vlogTotLikeX[iter-burnin] = getlogTotLikeX(X, z, mu0, sigsq0, b1, b2)
    }
  }

  print("Calculating Membership Matrix...")
  SUM = SUM/nmcmc
  dist = rep(0, nmcmc)
  for(i in 1:nmcmc){ dist[i] = sum((Membership[,,i]-SUM)^2) }
  minZ = which.min(dist)
  result = Z[minZ,]

  print("Calculating DIC...")
  vlogTotLikeY = getLogLikeY(Y, diag(q), b, D, alphaG, 100, burnin, nmcmc)
  LogTotLike = vlogTotLikeX[minZ] + max(vlogTotLikeY)
  VarTotLike = var(vlogTotLikeX) + var(vlogTotLikeY)
  DIC = -2*vlogTotLikeX[minZ] + var(vlogTotLikeX) - 2*max(vlogTotLikeY) + var(vlogTotLikeY)

  return(list(Label = result, avgdist = SUM,
              DIC = DIC, LogTotLike = LogTotLike, VarTotLike = VarTotLike))
}


getlogTotLikeY = function(Y, ListG, z, b, D, nmc){
  zs = unique(z)
  logTotY =  0
  for(i in zs){
    id = which(z==i)
    logTotY = logTotY + logMarginLikeY(Y[id, , drop=FALSE], ListG[ , , i], b, D, nmc)
  }
  return(logTotY)
}


GraphOnly_GW = function(Y, X, b, D, alphaG, mu0, sigsq0, b1, b2, M, N, burnin, nmcmc, z0, B){
  n = nrow(Y)
  q = ncol(Y)
  p = ncol(X)
  Z = matrix(0, nrow = nmcmc, ncol = n)
  Membership = array(0, c(n,n,nmcmc))
  SUM = matrix(0, n, n)
  z = z0

  V = rep(0, N); V[N] = 1
  prob = rep(0, N); nc = rep(0, N)
  weights = rep(0, N)

  ListG = array(diag(q), c(q, q, N))
  ListOmg = array(diag(q), c(q, q, N))
  postG = array(0, c(q,q,n))
  postOmg = array(0, c(q,q,n))

  vlogTotLikeY = rep(0, nmcmc)

  for(iter in 1:(burnin+nmcmc)){
    print(paste("iteration i = ", iter))

    for(i in 1:N){ zi = which(z==i); nc[i] = length(zi) }
    for(i in 1:(N-1)){ V[i] = rbeta(1, 1+nc[i], M+sum(nc[(i+1):N])) }
    Vp = 1 - V; prob[1] = V[1]
    for(i in 2:N){ prob[i] = V[i]*prod(Vp[1:(i-1)]) }

    for(i in 1:n){
      for(j in 1:N){
        weights[j] = log(prob[j]) + 0.5*log(det(ListOmg[,,j])) - 0.5*Y[i,, drop = FALSE]%*%ListOmg[,,j]%*%t(Y[i,,drop = FALSE])
        weights[j] = weights[j]
      }

      maxweight = max(weights)
      weights = weights - maxweight
      weights = exp(weights)
      weights = weights/sum(weights)
      z[i] = sample(1:N, 1, prob = weights)
    }

    print(paste("unique z = ", length(unique(z)) ))
    G = UpdateGraphParam(z, N, Y, b, D, alphaG, B)
    ListG = G$ListG; ListOmg = G$ListOmg

    if(iter>burnin){
      Z[iter-burnin, ] = z
      Membership[,, iter-burnin] = getMemberMat(as.vector(z))
      SUM = SUM + Membership[,, iter-burnin]

      vlogTotLikeY[iter-burnin] = getlogTotLikeY(Y, ListG, z, b, D, 100)

      for(k in 1:n){
        postG[,, k] = postG[,, k] + ListG[,, z[k]]
        postOmg[,, k] = postOmg[,, k] + ListOmg[,, z[k]]
      }

    }
  }

  print("Calculating Membership Matrix...")
  SUM = SUM/nmcmc
  dist = rep(0, nmcmc)
  for(i in 1:nmcmc){ dist[i] = sum((Membership[,,i]-SUM)^2) }
  minZ = which.min(dist)
  result = Z[minZ,]

  print("Calculating DIC...")
  LogTotLikeX = logMultiX(X, mu0, sigsq0, b1, b2)
  LogTotLike = vlogTotLikeY[minZ] + LogTotLikeX
  VarTotLike = var(vlogTotLikeY)
  DIC = -2*vlogTotLikeY[minZ] + var(vlogTotLikeY) - 2*LogTotLikeX

  return(list(Label = result, Gsum = postG/nmcmc, Osum = postOmg/nmcmc, avgdist = SUM,
              DIC = DIC, LogTotLike = LogTotLike, VarTotLike = VarTotLike))
}


logMarginLikeY = function(Y, Adj, b, D, nmc){
  require(BDgraph)
  n = nrow(Y)
  q = ncol(Y)
  S = t(Y)%*%Y
  logconst1 = gnorm(Adj, b+n, D+S, nmc)
  logconst2 = gnorm(Adj, b, D, nmc)
  return( -0.5*q*n*log(2*pi) + logconst1 - logconst2 )
}


logMultiX = function(X, mu0, sigsq0, b1, b2){
  n = nrow(X)
  p = ncol(X)
  if(n==1){
    AX = sum((X-mu0)*(X-mu0))*sigsq0/(1+sigsq0)
  }
  else{
    a = mu0/sigsq0 + as.vector(apply(X,2,sum))
    AX = sum(X*X) + sum(mu0*mu0)/sigsq0 - sigsq0/(1+n*sigsq0)*sum(a*a)
  }
  temp1 = -0.5*p*n*log(2*pi) - 0.5*log(det(diag(p)+n*sigsq0))
  temp2 = lgamma(b1+0.5*p*n) - (b1+0.5*p*n)*log(b2+0.5*AX)

  return(temp1 + temp2 + b1*log(b2) - lgamma(b1))
}


getlogTotLike = function(Y, X, ListG, z, b, D, nmc, mu0, sigsq0, b1, b2){
  zs = unique(z)
  logTotY = logTotX = 0
  for(i in zs){
    id = which(z==i)
    logTotY = logTotY + logMarginLikeY(Y[id, , drop=FALSE], ListG[ , , i], b, D, nmc)
    lgoTotX = logTotX + logMultiX(X[id, , drop=FALSE], mu0, sigsq0, b1, b2)   # KNOWN ISSUE: typo, see header
  }
  return(logTotY + logTotX)
}


PxG_GW = function(Y, X, b, D, alphaG, mu0, sigsq0, b1, b2, M, N, burnin, nmcmc, z0, B){
  n = nrow(Y)
  q = ncol(Y)
  p = ncol(X)

  pb <- txtProgressBar(min = 0, max = burnin + nmcmc, style = 3)

  Z = matrix(0, nrow = nmcmc, ncol = n)
  Membership = array(0, c(n,n,nmcmc))
  SUM = matrix(0, n, n)
  z = z0

  V = rep(0, N); V[N] = 1
  prob = rep(0, N); nc = rep(0, N)
  weights = rep(0, N)

  xMu = matrix(0, p, N)
  xSigSq = rep(1, N)
  ListG = array(diag(q), c(q, q, N))
  ListOmg = array(diag(q), c(q, q, N))
  postG = array(0, c(q,q,n))
  postOmg = array(0, c(q,q,n))

  vlogTotLike = rep(0, nmcmc)

  for(iter in 1:(burnin+nmcmc)){
    print(paste("iteration i = ", iter))

    for(i in 1:N){ zi = which(z==i); nc[i] = length(zi) }
    for(i in 1:(N-1)){ V[i] = rbeta(1, 1+nc[i], M+sum(nc[(i+1):N])) }
    Vp = 1 - V; prob[1] = V[1]
    for(i in 2:N){ prob[i] = V[i]*prod(Vp[1:(i-1)]) }

    for(i in 1:n){
      for(j in 1:N){
        weights[j] = log(prob[j]) + 0.5*log(det(ListOmg[,,j])) - 0.5*Y[i,, drop = FALSE]%*%ListOmg[,,j]%*%t(Y[i,,drop = FALSE])
        weights[j] = weights[j] + CovlogLike(X[i,,drop=FALSE], xMu[,j], xSigSq[j])
      }

      maxweight = max(weights)
      weights = weights - maxweight
      weights = exp(weights)
      weights = weights/sum(weights)
      z[i] = sample(1:N, 1, prob = weights)
    }

    print(paste("unique z = ", length(unique(z)) ))
    G = UpdateGraphParam(z, N, Y, b, D, alphaG, B)
    ListG = G$ListG; ListOmg = G$ListOmg
    Cov = UpdateCovParam(z, N, X, mu0, sigsq0, b1, b2)
    xMu = Cov$xMu; xSigSq = Cov$xSigSq

    if(iter>burnin){
      Z[iter-burnin, ] = z
      Membership[,, iter-burnin] = getMemberMat(as.vector(z))
      SUM = SUM + Membership[,, iter-burnin]

      vlogTotLike[iter-burnin] = getlogTotLike(Y, X, ListG, z, b, D, 100, mu0, sigsq0, b1, b2)

      for(k in 1:n){
        postG[,, k] = postG[,, k] + ListG[,, z[k]]
        postOmg[,, k] = postOmg[,, k] + ListOmg[,, z[k]]
      }
      setTxtProgressBar(pb, iter)

    }
  }

  print("Calculating Membership Matrix...")
  SUM = SUM/nmcmc
  dist = rep(0, nmcmc)
  for(i in 1:nmcmc){ dist[i] = sum((Membership[,,i]-SUM)^2) }
  minZ = which.min(dist)
  result = Z[minZ,]

  print("Calculating DIC...")
  LogTotLike = vlogTotLike[minZ]
  VarTotLike = var(vlogTotLike)
  DIC = -2*vlogTotLike[minZ] + var(vlogTotLike)

  close(pb)


  return(list(Label = result, Gsum = postG/nmcmc, Osum = postOmg/nmcmc, avgdist = SUM,
              DIC = DIC, LogTotLike = LogTotLike, VarTotLike = VarTotLike))
}


GraphEst = function(Y, Adj0, b, D, alphaG, burnin, nmcmc){
  Adj = Adjt = Adj0
  n = nrow(Y)
  q = ncol(Y)
  S = t(Y)%*%Y
  upperind = which(upper.tri(Adj)==TRUE)
  SUM = matrix(0, q, q)

  for(iter in 1:(burnin+nmcmc)){
    for(flipind in upperind){
      Adjt = Adj

      if(Adjt[flipind] == 0){
        Adjt[flipind] = 1
        Adjt = t(Adjt)
        Adjt[flipind] = 1
        prop = alphaG/(1-alphaG)
      }
      else{
        Adjt[flipind] = 0
        Adjt = t(Adjt)
        Adjt[flipind] = 0
        prop = (1-alphaG)/alphaG
      }

      r = LogMarginG(S, Adjt, n, b, D) - LogMarginG(S, Adj, n, b, D) + log(prop)
      if(r>log(runif(1))){ Adj = Adjt }
    }

    if(iter>burnin){ SUM = SUM + Adj }
  }
  SUM = SUM/nmcmc
  return(SUM)
}
