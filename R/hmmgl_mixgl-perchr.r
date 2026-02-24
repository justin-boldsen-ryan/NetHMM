##################################################################################################################
##################################################################################################################
## HMMGLasso Implementation for Large Datasets (many chromosomes)
## -HMMGLasso is performed on each chromosome seperately. Sufficient statistics are carried over to next chromosome


#####################
## Required Packages##
#####################
library("glasso")
library(mvtnorm)
library(HiddenMarkov)
library(mclust)
library(parallel)


#' NetHMM-package
#'
#' Penalized estimation in high-dimensional hidden markov models with state-specific graphical models
#' The NetHMM-package is a powerful tool for segmenting high-dimensional data.
#' It is based on a hidden markov model with Gaussian emission distributions.
#' Each state is characterized by a mean vector an a covariance matrix.
#' The inverse covariance matrices are sparse and represent a Gaussian graphical models (GGM).
#' Estimation is performed using a novel penalized EM algorithm.
#' Several strategies to select an optimal number of hidden states are implemented.
#'
#' This package can be used to segment high-dimensional protein-DNA binding data (e.g. DamID or ChIP-seq data)
#' into different genomic regions. The simultaneously inferred networks may shed light on
#' protein-protein interplay that is specific to genomic region.
#'
#'
#' NetHMM provides an optimal number of states; optimal state assignments;
#' State-specific networks (sparse inverse covariance matrices); State-specific means.
#'
#' @references St\"adler, N. and Mukherjee, S. (2012).
#' Penalized estimation in high-dimensional hidden Markov models with state-specific graphical models.
#' Annals of Applied Statistics 2013, Vol. 7, No. 4, 2157-2179. \url{http://arxiv.org/abs/1208.4989}.
#' @import glasso mvtnorm HiddenMarkov mclust parallel
#' @docType package
#' @name NetHMM-package
NULL



###################
## Bridge-Function##
###################
##' Big gaps between GATC-fragments are filled-in with virtual observations.
##'
##'
##' @title Bridge-function
##' @param data nxp data matrix
##' @param proteins names of columns in data
##' @param chromosome vector (factor) assigning each position to a chromosome
##' @return x=bridged data; nonvirtuals=logic vector specifying whether position is non-virtual/virtual; chromosome=vector assigning each position to a chromosome
##' @author n.stadler
##' @export
bridge <- function(data, proteins, chromosome) {
  ## Factor chromosome ok ?
  if (!is.factor(chromosome)) {
    stop("chromosome must be a factor")
  }
  chromosome <- as.factor(rep(1:length(levels(chromosome)), times = table(chromosome)[unique(chromosome)]))

  p <- length(proteins)
  distances <- diff(data$start[-1])
  mean.dist <- mean(distances[distances > 0], na.rm = TRUE)

  nonvirtuals <- numeric(0)
  bridged.scores <- matrix(, 0, p)
  bridged.chromosome <- numeric(0)

  for (chr in 1:length(levels(chromosome))) {
    # per chromosome
    dat.chr <- data[chromosome == chr, ]
    n <- nrow(dat.chr)
    gaps <- dat.chr[-1, "start"] - dat.chr[-n, "end"]
    bridges <- which(gaps > 2 * mean.dist)
    virtuals <- as.integer(floor(gaps[bridges] / mean.dist) - 1)
    nonvirtuals.chr <- rep(rep(c(TRUE, FALSE), length(bridges) + 1), times = rbind(diff(c(0, bridges, n)), c(virtuals, 0)))
    bridged.scores.chr <- matrix(NA_real_, nrow = length(nonvirtuals.chr), ncol = p)
    bridged.scores.chr[nonvirtuals.chr, ] <- as.matrix(dat.chr[, proteins])

    # concatenate
    nonvirtuals <- c(nonvirtuals, nonvirtuals.chr)
    bridged.scores <- rbind(bridged.scores, bridged.scores.chr)
    bridged.chromosome <- c(bridged.chromosome, rep(chr, length(nonvirtuals.chr)))
  }
  return(list(x = bridged.scores, nonvirtuals = nonvirtuals, chromosome = bridged.chromosome))
}
##############################
## Simulate from HMM/MixGauss##
##############################
##' Simulate from hidden Markov model with gaussian emmission probabilities
##'
##'
##' @title Simulate from HMM
##' @param n sample size
##' @param nr.states number of states
##' @param prob.init initial probablities
##' @param transpr transition probabilities
##' @param Mu state specific means
##' @param Sig state specific covariance matrices
##' @return S=states; X=observed emissions
##' @author n.stadler
##' @export
simHMM <- function(n, nr.states, prob.init, transpr, Mu, Sig) {
  p <- dim(Mu)[1]
  nrstates <- dim(Mu)[2]
  S <- rep(0, n)
  X <- matrix(0, n, p)
  S[1] <- sample.int(nr.states, size = 1, prob = prob.init)
  X[1, ] <- rmvnorm(1, mean = Mu[, S[1]], sigma = Sig[, , S[1]])
  for (i in 2:n) {
    S[i] <- sample.int(nr.states, size = 1, prob = transpr[S[i - 1], ])
    X[i, ] <- rmvnorm(1, mean = Mu[, S[i]], sigma = Sig[, , S[i]])
  }
  list(S = S, X = X)
}
###########################################
## Sum of non-diagonal entries of a matrix##
###########################################
##' Compute sum over non-diagonal entries
##'
##'
##' @title Sum over non-diagonal entries of matrix
##' @param m input matrix
##' @return sum of non-diagonal entries of m
##' @author n.stadler
sumoffdiag <- function(m) {
  sum(m) - sum(diag(m))
}
##################
## Initialization##
##################
##' Initialization of state-responsibilities
##'
##'
##' @title Initialization of HMMGLasso (Emission)
##' @param x nxp data matrix
##' @param nr.states number of states
##' @param init method for initialization
##' @param nstart.kmeans number of random starts in 'kmeans'
##' @param iter.max.kmeans max iterations in 'kmeans'
##' @return u=initial state-responsiblities, contains NA for virtual pos.
##' @author n.stadler
func.uinit <- function(x, nr.states, init = "kmeans", nstart.kmeans = 1, iter.max.kmeans = 10) {
  nonvirtual <- apply(!is.na(x), 1, all)
  x.complete <- x[nonvirtual, ]
  n <- nrow(x.complete)
  if (init == "random") {
    cl <- sample(1:nr.states, size = n, replace = TRUE)
    u <- matrix(0.1, n, nr.states)
    u[col(u) == cl] <- 0.9
    u <- u / rowSums(u)
  }
  if (init == "kmeans") {
    fit.kmeans <- kmeans(x.complete, nr.states, nstart = nstart.kmeans, iter.max = iter.max.kmeans)
    cl <- fit.kmeans$cluster
    u <- matrix(0.1, n, nr.states)
    u[col(u) == cl] <- 0.9
    u <- u / rowSums(u)
  }
  u.all <- matrix(NA, nrow(x), nr.states)
  u.all[nonvirtual, ] <- u
  return(list(u = u.all))
}
##' Initialization of transition probabilities
##'
##'
##' @title Initialization of HMMGLasso (Transition)
##' @param nr.states number of states
##' @param init method for initialization
##' @return prob.trans
##' @author n.stadler
func.ptinit <- function(nr.states, init = "self.trans") {
  if (init == "uniform") {
    pt <- matrix(1 / nr.states, nr.states, nr.states)
  }
  if (init == "self.trans") {
    pt <- matrix(0.1, nr.states, nr.states)
    diag(pt) <- 0.9
    pt <- pt / apply(pt, 1, sum)
  }
  return(list(prob.trans = pt))
}
###############
## KL-Distance##
###############
##' Compute trace of matrix
##'
##'
##' @title trace of matrix
##' @param m input matrix
##' @return trace of matrix
##' @author n.stadler
tr <- function(m) {
  sum(diag(m))
}
##' Compute symmetric kull-back leibler distance
##'
##'
##' @title compute symmetric kull-back leibler distance
##' @param mu1 mean1
##' @param mu2 mean2
##' @param sig1 sigma1
##' @param sig2 sigma2
##' @return symmetric kull-back leibler distance
##' @author n.stadler
symmkldist <- function(mu1, mu2, sig1, sig2) {
  symmkl <- 0.5 * tr((sig1 - sig2) %*% (solve(sig2) - solve(sig1))) + 0.5 * t(mu1 - mu2) %*% (solve(sig1) + solve(sig2)) %*% (mu1 - mu2)
  return(symmkl)
}
##' Distance between states based on symm. kl-distance
##'
##'
##' @title Distance between states based on symm. kl-distance
##' @param Mu state specific means
##' @param Sig state specific covariance matrices
##' @return state.kldist; min.state.kldist
##' @author n.stadler
w.kldist <- function(Mu, Sig) {
  nr.states <- ncol(Mu)
  res <- matrix(NA, nr.states, nr.states)
  for (k in 1:nr.states) {
    for (kk in 1:nr.states) {
      res[k, kk] <- symmkldist(Mu[, k], Mu[, kk], Sig[, , k], Sig[, , kk])
    }
  }

  list(state.kldist = res, min.state.kldist = min(res[upper.tri(res)]))
}
#######################
## Prob.Trans-Distance##
#######################
##' Distance between states based on transition probablities
##'
##'
##' @title Distance between states based on transition probablities
##' @param prob.trans transition probabilities
##' @return state.ptdist; min.state.ptdist
##' @author n.stadler
ptdist <- function(prob.trans) {
  dist.mat <- 2 - (prob.trans + t(prob.trans))
  list(state.ptdist = dist.mat, min.state.ptdist = min(dist.mat[upper.tri(dist.mat)]))
}
################################################
## Forward-Backward Algo (HiddenMarkov-package)##
################################################
##' Forward-backward algorithm
##'
##' .. content for \details{} ..
##' @title Forward-backward algorithm
##' @param prob.trans transition probabilities
##' @param prob.init initial probabilities
##' @param prob emission probabilities
##' @param fortran use fortran code ? (TRUE or FALSE)
##' @return logalpha; logbeta; LL
##' @author n.stadler
my.forwardback <- function(prob.trans, prob.init, prob, fortran = TRUE) {
  ## from HiddenMarkov Package
  if (any(is.na(prob))) {
    cat("DEBUG: prob contains NAs!\n")
    # print(which(is.na(prob), arr.ind=TRUE))
    # Replace NAs with 0 (zero probability) to prevent crash
    prob[is.na(prob)] <- 0
  }
  m <- length(prob.init)
  n <- nrow(prob)
  phi <- as.double(prob.init)
  logalpha <- matrix(as.double(rep(0, m * n)), nrow = n)
  lscale <- as.double(0)
  if (fortran != TRUE) {
    for (i in 1:n) {
      if (i > 1) {
        phi <- phi %*% prob.trans
      }
      phi <- phi * prob[i, ]
      sumphi <- sum(phi)
      phi <- phi / sumphi
      lscale <- lscale + log(sumphi)
      logalpha[i, ] <- log(phi) + lscale
    }
    LL <- lscale
  } else {
    # Ensure double precision for Fortran inputs
    phi <- as.double(phi)

    # Check prob
    if (any(is.na(prob)) | any(is.infinite(prob))) {
      # This shouldn't happen with my upstream fix, but purely defensive:
      prob[is.na(prob) | is.infinite(prob)] <- 0
    }
    prob <- as.double(prob)
    prob <- matrix(prob, nrow = n, ncol = m)

    prob.trans <- as.double(prob.trans)
    # Reshape back to matrix because as.double flattens it
    prob.trans <- matrix(prob.trans, nrow = m, ncol = m)

    if (!is.double(prob.trans)) {
      stop("prob.trans is not double precision")
    }
    if (!is.double(prob)) {
      stop("prob is not double precision")
    }
    memory0 <- rep(as.double(0), m)
    loop1 <- .Fortran("loop1", m, n, phi, prob, prob.trans, logalpha,
      lscale, memory0,
      PACKAGE = "HiddenMarkov"
    )
    logalpha <- loop1[[6]]
    LL <- loop1[[7]]
  }
  logbeta <- matrix(as.double(rep(0, m * n)), nrow = n)
  phi <- as.double(rep(1 / m, m))
  lscale <- as.double(log(m))
  if (fortran != TRUE) {
    for (i in seq(n - 1, 1, -1)) {
      phi <- prob.trans %*% (prob[i + 1, ] * phi)
      logbeta[i, ] <- log(phi) + lscale
      sumphi <- sum(phi)
      phi <- phi / sumphi
      lscale <- lscale + log(sumphi)
    }
  } else {
    memory0 <- rep(as.double(0), m)
    loop2 <- .Fortran("loop2", m, n, phi, prob, prob.trans, logbeta,
      lscale, memory0,
      PACKAGE = "HiddenMarkov"
    )
    logbeta <- loop2[[6]]
  }
  return(list(logalpha = logalpha, logbeta = logbeta, LL = LL))
}
##########
## E-Step##
##########
##' Performs EStep
##'
##'
##' @title EStep
##' @param prob.trans transition probabilities
##' @param prob.init initial probabilities
##' @param logprob: emission probabilities (log-scale)
##' @return u: responsibilities; LL: loglikelihood
##' @author n.stadler
EXPStep.hmm <- function(prob.trans, prob.init, logprob) {
  m <- nrow(prob.trans)
  n <- nrow(logprob)
  max.logprob <- apply(logprob, 1, max) # m_i: max.logprob

  # Handle case where all probs are 0 (-Inf log prob)
  # This avoids NaN when doing (-Inf) - (-Inf)
  bad_rows <- is.infinite(max.logprob) & max.logprob < 0
  if (any(bad_rows)) {
    max.logprob[bad_rows] <- -1e10 # Use a small number instead of -Inf
  }

  logprob.scale <- logprob - max.logprob # scaled emission's (log-scale)
  prob.scale <- exp(logprob.scale) # scaled emission's (orig-scale)
  y <- my.forwardback(prob.trans, prob.init, prob.scale)
  logbeta <- y$logbeta
  logalpha <- y$logalpha
  LL <- y$LL
  u <- exp(logalpha + logbeta - LL)
  if (n > 1) {
    v <- array(NA, dim = c(n - 1, m, m))
    logprob <- logprob.scale[-1, , drop = FALSE]
    for (k in 1:m) {
      logprob.trans <- matrix(log(prob.trans[, k]), byrow = TRUE, nrow = n -
        1, ncol = m)
      logPbeta <- matrix(logprob[, k] + logbeta[-1, k],
        byrow = FALSE,
        nrow = n - 1, ncol = m
      )
      v[, , k] <- logprob.trans + logalpha[-n, ] + logPbeta - LL
    }
    v <- exp(v)
  }
  return(if (n > 1) {
    list(u = u, v = v, LL = LL + sum(max.logprob))
  } else {
    list(u = u, LL = LL + sum(max.logprob))
  })
}
##################
## GLasso and Co.##
##################
##' Graphical Lasso based on partial correlation penalty
##'
##'
##' @title Graphical Lasso based on partial correlation penalty
##' @param s sample covariance
##' @param rho penalty parameter in glasso
##' @param penalize.diagonal penalize the diagonal ? (TRUE or FALSE)
##' @param maxiter maximal number of iterations
##' @param term termination criterion
##' @return w; wi; iter
##' @author n.stadler
glasso.parcor <- function(s, rho, penalize.diagonal, maxiter = 1000, term = 10^{
                            -3
                          }) {
  ww <- diag(s)
  iter <- 0
  err <- Inf # convergence of parameters
  param <- as.vector(diag(s))

  while ((err > term) & (iter < maxiter)) {
    gl <- glasso(s, rho = rho * ww, penalize.diagonal = penalize.diagonal)
    ww <- 1 / (diag(gl$wi))
    param.old <- param
    param <- as.vector(gl$w)
    err <- max(abs(param - param.old) / (1 + abs(param)))
    iter <- iter + 1
  }
  list(w = gl$w, wi = gl$wi, iter = iter)
}
##' Graphical Lasso based on inverse covariance penalty
##'
##'
##' @title Graphical Lasso based on inverse covariance penalty
##' @param s sample covariance
##' @param rho penalty parameter in glasso
##' @param penalize.diagonal penalize the diagonal? (TRUE or FALSE)
##' @param term termination criterion
##' @return w; wi; iter
##' @author n.stadler
glasso.invcor <- function(s, rho, penalize.diagonal, term = 10^{
                            -3
                          }) {
  if (penalize.diagonal == FALSE) {
    ww <- diag(s)
    gl <- glasso(s, rho = rho * ww, penalize.diagonal = penalize.diagonal)
    return(list(w = gl$w, wi = gl$wi))
  }
  if (penalize.diagonal == TRUE) {
    ww <- diag(s) / (1 - rho)
    gl <- glasso(s, rho = rho * ww, penalize.diagonal = penalize.diagonal)
    return(list(w = gl$w, wi = gl$wi))
  }
}
##' Graphical Lasso based on inverse correlation penalty
##'
##'
##' @title Graphical Lasso based on inverse correlation penalty
##' @param s sample covariance
##' @param rho penalty parameter in glasso
##' @param penalize.diagonal penalize the diagonal? (TRUE or FALSE)
##' @param term termination criterion
##' @return w; wi; iter
##' @author n.stadler
glasso.invcov <- function(s, rho, penalize.diagonal, term = 10^{
                            -3
                          }) {
  gl <- glasso(s, rho = rho, penalize.diagonal = penalize.diagonal)
  list(w = gl$w, wi = gl$wi)
}
##########
## M-Step##
##########
##' MStep of HMMGLasso
##'
##'
##' @title MStep of HMMGLasso
##' @param T0 no descr
##' @param T1 no descr
##' @param T2 no descr
##' @param T3 no descr
##' @param T4 no descr
##' @param pen no descr
##' @param lambda no descr
##' @param gamma no descr
##' @param penalize.diagonal no descr
##' @param term no descr
##' @return prob.ini; prob.trans; Mu; Sig; SigInv
##' @author n.stadler
MStepGlasso.hmm <- function(T0, T1, T2, T3, T4, pen, lambda, gamma, penalize.diagonal, term) {
  nr.states <- length(T0)
  res.theta <- lapply(
    seq(nr.states),
    function(k) {
      pi.states <- T0[k] / sum(T0)
      Mu <- T1[, k] / T0[k]
      samplecov <- (T2[, , k] / T0[k]) - tcrossprod(Mu)

      # --- Diagonal Loading (Tikhonov Regularization) ---
      # Prevents singular matrices (det=0) and NaN errors in glasso
      epsilon <- 1e-6
      diag(samplecov) <- diag(samplecov) + epsilon
      # --------------------------------------------------

      if ((lambda != 0) & (lambda != Inf)) {
        fit.glasso <- eval(as.name(pen))(samplecov, rho = 2 * (pi.states^{
          gamma
        }) * lambda / (T0[k]),
        penalize.diagonal = penalize.diagonal, term = term)
        SigInv <- fit.glasso$wi
        Sig <- fit.glasso$w
      }
      if (lambda == 0) {
        SigInv <- solve(samplecov)
        Sig <- samplecov
      }
      if (lambda == Inf) {
        SigInv <- diag(1 / diag(samplecov))
        Sig <- diag(diag(samplecov))
      }
      return(list(Mu = Mu, SigInv = SigInv, Sig = Sig))
    }
  )
  Mu <- sapply(res.theta, function(x) {
    x[["Mu"]]
  }, simplify = "array")
  Sig <- sapply(res.theta, function(x) {
    x[["Sig"]]
  }, simplify = "array")
  SigInv <- sapply(res.theta, function(x) {
    x[["SigInv"]]
  }, simplify = "array")

  if (is.null(T3)) {
    prob.init <- NULL
  } else {
    prob.init <- T3 / sum(T3)
  }
  if (is.null(T4)) {
    prob.trans <- NULL
  } else {
    prob.trans <- diag(1 / rowSums(T4)) %*% T4
  }

  return(list(prob.init = prob.init, prob.trans = prob.trans, Mu = Mu, Sig = Sig, SigInv = SigInv))
}
##################
## hmmglasso_init##
##################
##' Fits HMMGLasso (based on 'single chromosome' data x) starting from suff. stat. sT0-sT4
##'
##'
##' @title Main HMMGLasso function
##' @param x data matrix
##' @param nr.states number of states
##' @param pen penalty function (default='glasso.parcor')
##' @param lambda penalty parameter (default=lambda_univeral)
##' @param gamma see penalty function (default=0.5)
##' @param penalize.diagonal should diagonal of invcov be penalized? (default=FALSE)
##' @param u.init initial "state assignments"
##' @param prob.trans.init initial "transition probabilities"
##' @param prob.init.init initial "initial probabilities"
##' @param sT0 sufficient statistic
##' @param sT1 sufficient statistic
##' @param sT2 sufficient statistic
##' @param sT3 sufficient statistic
##' @param sT4 sufficient statistic
##' @param term termination criterion
##' @param miniter minimal number of iterations
##' @param maxiter maximal number of iterations
##' @param min.statesize Stop EM if any(statesize)<min.statesize; Default=5
##' @param show.trace show output of algorithm
##' @return hmmglasso-output
##' @author n.stadler
hmmglasso_init <- function(x, nr.states,
                           pen = "glasso.parcor", lambda = sqrt(2 * nrow(x[apply(!is.na(x), 1, all), ]) * log(ncol(x[apply(!is.na(x), 1, all), ]))) / 2, gamma = 0.5, penalize.diagonal = FALSE,
                           u.init = NULL, prob.trans.init = NULL, prob.init.init = NULL,
                           sT0 = rep(0, nr.states), sT1 = matrix(0, ncol(x), nr.states), sT2 = array(0, dim = c(ncol(x), ncol(x), nr.states)), sT3 = rep(0, nr.states), sT4 = matrix(0, nr.states, nr.states),
                           term = 10^{
                             -3
                           }, miniter = 5, maxiter = 1000, min.statesize = 5, show.trace = TRUE) {
  n <- nrow(x)
  p <- ncol(x)
  nonvirtual <- apply(!is.na(x), 1, all)
  virtual <- !nonvirtual
  x.complete <- x[nonvirtual, ]
  n.complete <- nrow(x.complete)

  ###############################
  ## If nr.states=1 'do nothing'##
  ###############################
  if (nr.states == 1) {
    T0 <- sT0[1] + n.complete
    T1 <- sT1[, 1] + colSums(x.complete)
    T2 <- sT2[, , 1] + crossprod(x.complete)
    Mu <- T1 / T0
    samplecov <- (T2 / T0) - tcrossprod(Mu)
    if ((lambda != 0) & (lambda != Inf)) {
      fit.glasso <- eval(as.name(pen))(samplecov, rho = 2 * lambda / T0,
        penalize.diagonal = penalize.diagonal, term = term)
      Sig <- fit.glasso$w
      SigInv <- fit.glasso$wi
    }
    if (lambda == 0) {
      Sig <- samplecov
      SigInv <- solve(samplecov)
    }
    if (lambda == Inf) {
      SigInv <- diag(1 / diag(samplecov))
      Sig <- diag(diag(samplecov))
    }

    return(list(
      prob.init = NULL, prob.trans = NULL, Mu = matrix(Mu, p, 1), Sig = array(Sig, dim = c(p, p, 1)), SigInv = array(SigInv, dim = c(p, p, 1)),
      sT0 = T0, sT1 = matrix(T1, p, 1), sT2 = array(T2, dim = c(p, p, 1)), sT3 = NULL, sT4 = NULL,
      warn = "NONE", iter = 0
    ))
  } # end if (nr.states==1){
  else {
    ################################
    ## Initialisation of parameters##
    ################################
    if (any(colSums(u.init[nonvirtual, ]) <= min.statesize)) {
      cat("         -hmmglasso: n.init_k <= min.statesize", "\n")
    }

    u <- u.init
    T0 <- sT0 + colSums(u[nonvirtual, ])
    T1 <- sT1 + simplify2array(lapply(seq(nr.states), function(k) {
      colSums(u[nonvirtual, k] * x.complete)
    }))
    T2 <- sT2 + simplify2array(lapply(seq(nr.states), function(k) {
      crossprod(sqrt(u[nonvirtual, k]) * x.complete)
    }), higher = TRUE)
    t.states.ini <- apply(u[nonvirtual, ], 1, which.max)
    t.crosstab <- table(t.states.ini[-length(t.states.ini)], t.states.ini[-1])
    t.crosstab <- n * t.crosstab / sum(t.crosstab)
    T3 <- sT3 + rep(1 / nr.states, nr.states)
    T4 <- sT4 + t.crosstab

    fit.M <- MStepGlasso.hmm(T0, T1, T2, T3, T4, pen, lambda, gamma, penalize.diagonal, term)
    Mu <- fit.M$Mu
    Sig <- fit.M$Sig
    SigInv <- fit.M$SigInv

    if (!is.null(prob.init.init)) {
      prob.init <- prob.init.init
    } else {
      prob.init <- fit.M$prob.init
    }

    if (!is.null(prob.trans.init)) {
      prob.trans <- prob.trans.init
    } else {
      prob.trans <- fit.M$prob.trans
    }

    ######################
    ## Start EM iteration##
    ######################
    iter <- 0
    err1 <- Inf # convergence of parameters
    param <- as.vector(Sig)
    warn <- "NONE"

    while ((err1 > term) & (iter < maxiter)) {
      if (show.trace == TRUE) {
        cat("         -hmmglasso: iter", iter, "\n")
      }

      #########
      ## Estep##
      #########
      ## set log(emission.prob)=log(1)=0 for virtual pos
      logphi <- simplify2array(lapply(
        seq(nr.states),
        function(k) {
          logphi <- mvtnorm::dmvnorm(x, Mu[, k], Sig[, , k], log = TRUE)
          logphi[virtual] <- 0
          return(logphi)
        }
      ))
      fit.E <- EXPStep.hmm(prob.trans, prob.init, logphi)
      statesize.new <- sT0 + colSums(fit.E$u[nonvirtual, ])

      ## statesize too small: "statesize.new<min.statesize" ?
      warn.statesize1 <- any(statesize.new <= 5)
      warn.statesize2 <- any(statesize.new <= min.statesize) # Always enforce, not just after miniter
      if (warn.statesize1 | warn.statesize2) { # min.statesize is a tuning-param for stoping EM; EM stops always if statesize<5
        if (warn.statesize1) {
          cat("         -hmmglasso: min.statesize < 5; min(n_k)=", min(statesize.new), "\n")
        }
        if (warn.statesize2) {
          cat("         -hmmglasso: min.statesize < min.statesize; min(n_k)=", min(statesize.new), "\n")
        }
        warn <- paste("state too small (n_", which.min(statesize.new), "=", min(statesize.new), ")", sep = "")

        return(list(
          prob.init = prob.init, prob.trans = prob.trans, Mu = Mu, Sig = Sig, SigInv = SigInv,
          sT0 = T0, sT1 = T1, sT2 = T2, sT3 = T3, sT4 = T4,
          warn = warn, iter = iter
        ))
        break
      } # if (warn.statesize1|warn.statesize2){

      ## if "statesize.new>min.statesize" then continue EStep
      u <- fit.E$u
      u.nonvirt <- u[nonvirtual, ]
      T0 <- sT0 + colSums(u.nonvirt)
      T1 <- sT1 + simplify2array(lapply(seq(nr.states), function(k) {
        colSums(u.nonvirt[, k] * x.complete)
      }))
      T2 <- sT2 + simplify2array(lapply(seq(nr.states), function(k) {
        crossprod(sqrt(u.nonvirt[, k]) * x.complete)
      }), higher = TRUE)
      T3 <- sT3 + u[1, ]
      T4 <- sT4 + colSums(fit.E$v, dims = 1)

      #########
      ## Mstep##
      #########
      fit.M <- MStepGlasso.hmm(T0, T1, T2, T3, T4, pen, lambda, gamma, penalize.diagonal, term)
      prob.init <- fit.M$prob.init
      prob.trans <- fit.M$prob.trans
      Mu <- fit.M$Mu
      Sig <- fit.M$Sig
      SigInv <- fit.M$SigInv

      ###########################
      ## Update convergence crit##
      ###########################
      param.old <- param
      param <- as.vector(Sig)
      err1 <- max(abs(param - param.old) / (1 + abs(param)))
      iter <- iter + 1
    } # end while((err1>term)&(iter<maxiter)){
    return(list(
      prob.init = prob.init, prob.trans = prob.trans, Mu = Mu, Sig = Sig, SigInv = SigInv,
      sT0 = T0, sT1 = T1, sT2 = T2, sT3 = T3, sT4 = T4,
      warn = warn, iter = iter
    ))
  } # end else { [(nr.states!=1)]
}

########################
## hmmglasso chromosome##
########################
##' Runs HMMGLasso per chromosome
##'
##'
##' @title HMMGLasso_Chromosome
##' @param x data matrix
##' @param nr.states number of states
##' @param chromosome chromosome assignments (factor)
##' @param pen penalty function
##' @param lambda penalty parameter (default="lambda_univeral")
##' @param penalize.diagonal should diagonal of invcov be penalized? (default=FALSE)
##' @param init.u method for initializing state assignments (default='kmeans')
##' @param nstart.kmeans number of random starts in kmeans
##' @param iter.max.kmeans max number of iterations in kmeans
##' @param uinit no descr
##' @param init.pt method for initializing transition probabilities
##' @param term termination criterion
##' @param min.statesize Stop EM if any(statesize)<min.statesize; Default=5
##' @param ... other arguments for hmmglasso_init
##' @return list consisting of
##' \item{prob.init}{initial prob. of hmm}
##' \item{prob.trans}{transition prob. of hmm}
##' \item{Mu}{state-specific means (dim=c(ncol(x),nr.states))}
##' \item{Sig}{state-specific covariance matrices (array; dim=c(ncol(x),ncol(x),nr.states))}
##' \item{SigInv}{state-specific concentration matrices}
##' \item{loglik}{log-likelihood of model}
##' \item{bic}{bic of model}
##' \item{mmdl}{mmdl of model}
##' \item{u}{responsibilities (Prob(S_i=k|X_i=x))}
##' \item{state.assign}{state assignments}
##' \item{state.assign.nonvirtual}{state assignments of observations with no NA's}
##' \item{statesize}{number of samples per state}
##' \item{niter}{number of iteration in optimization (per chromosome)}
##' \item{warnings}{details on warnings in optimization (per chromosome)}
##' @author n.stadler
##' @export
##' @example ../nethmm-pkg_test.r
hmmglasso_chr <- function(x, nr.states, chromosome = as.factor(rep(1, nrow(x))),
                          pen = "glasso.parcor", lambda = "lambda_universal", penalize.diagonal = FALSE,
                          init.u = "kmeans", nstart.kmeans = 5, iter.max.kmeans = 100, uinit = NULL, init.pt = "self.trans",
                          term = 10^{
                            -3
                          }, min.statesize = 5, ...) {
  p <- ncol(x)
  level.chr <- levels(chromosome)
  iter.hmmgl <- warn.hmmgl <- rep(NA, length(levels(chromosome)))
  names(iter.hmmgl) <- names(warn.hmmgl) <- levels(chromosome)

  ##################
  ## Initialization##
  ##################
  sT0 <- rep(0, nr.states)
  sT1 <- matrix(0, ncol(x), nr.states)
  sT2 <- array(0, dim = c(ncol(x), ncol(x), nr.states))
  sT3 <- rep(0, nr.states)
  sT4 <- matrix(0, nr.states, nr.states)

  for (chr in level.chr) {
    x.chr <- x[chromosome == chr, ]
    prob.trans <- prob.init <- NULL
    if (nr.states > 1) {
      if (init.u == "self") {
        u.init <- uinit[chromosome == chr, ]
      }
      if (init.u != "self") {
        fit.init.u <- func.uinit(x.chr, nr.states, init = init.u, nstart.kmeans = nstart.kmeans, iter.max.kmeans = iter.max.kmeans)
        u.init <- fit.init.u$u
      }
      prob.trans.init <- func.ptinit(nr.states, init = init.pt)$prob.trans
      prob.init.init <- rep(1 / nr.states, nr.states)
    }

    ## calculate lambda_uni
    ntot <- sum(sT0) + nrow(x.chr[apply(!is.na(x.chr), 1, all), ])
    if (lambda == "lambda_universal") {
      lambda <- sqrt(2 * ntot * log(p)) / 2
    }
    fit.hmmgl <- hmmglasso_init(
      x = x.chr, nr.states = nr.states,
      pen = pen, lambda = lambda,
      u.init = u.init, prob.trans.init = prob.trans.init, prob.init.init = prob.init.init,
      sT0 = sT0, sT1 = sT1, sT2 = sT2, sT3 = sT3, sT4 = sT4,
      term = term, min.statesize = min.statesize, ...
    )
    ## number of em-iterations/details on warnings
    iter.hmmgl[chr] <- fit.hmmgl$iter
    warn.hmmgl[chr] <- fit.hmmgl$warn
    ## update suff. stat.
    sT0 <- fit.hmmgl$sT0
    sT1 <- fit.hmmgl$sT1
    sT2 <- fit.hmmgl$sT2
    sT3 <- fit.hmmgl$sT3
    sT4 <- fit.hmmgl$sT4

    #---this might be useful if EXPStep.hmm based on ALL data (at the end of algorithm) is too expensive---#
    ## u.approx <- rbind(u,fit.hmmgl$u)
    ## state.assign.approx <- c(state.assign,fit.hmmgl$state.assign)
    ## state.assign.nonvirtual.approx <- c(state.assign.nonvirtual,fit.hmmgl$state.assign.nonvirtual)
    ## loglik.approx <- c(state.assign.nonvirtual,fit.hmmgl$loglik)
  }

  ## extract final model parameters
  Sig <- fit.hmmgl$Sig
  SigInv <- fit.hmmgl$SigInv
  Mu <- fit.hmmgl$Mu
  prob.init <- fit.hmmgl$prob.init
  prob.trans <- fit.hmmgl$prob.trans

  ## compute loglik, u
  nonvirtual <- apply(!is.na(x), 1, all)
  if (nr.states == 1) {
    loglik <- sum(mvtnorm::dmvnorm(x[nonvirtual, ], Mu[, 1], Sig[, , 1], log = TRUE))
    u <- state.assign <- rep(1, nrow(x))
  } else {
    logphi <- simplify2array(lapply(
      seq(nr.states),
      function(k) {
        logphi <- dmvnorm(x, Mu[, k], Sig[, , k], log = TRUE)
        logphi[!nonvirtual] <- 0
        return(logphi)
      }
    ))
    loglik <- 0
    u <- NULL
    for (chr in level.chr) {
      fit.E <- EXPStep.hmm(prob.trans, prob.init, logphi[chromosome == chr, , drop = FALSE])
      loglik <- loglik + fit.E$LL
      u <- rbind(u, fit.E$u)
    }
    state.assign <- apply(u, 1, which.max)
  }

  ## compute bic/mmdl
  n.perstate <- sT0
  ntot <- sum(sT0)
  SigInv[abs(SigInv) < 10^{
    -3
  }] <- 0
  no.zero <- sum(SigInv == 0)
  DF <- p * nr.states + (nr.states - 1) + (nr.states * nr.states - nr.states) + nr.states * (p * (p + 1) / 2) - no.zero / 2 # df.mean+df.prob.init+df.prob.trans+df.inv.covariance
  no.zero.perstate <- apply(SigInv == 0, 3, sum)
  penmmdl <- p * sum(log(n.perstate)) + log(ntot) * (nr.states - 1) + log(ntot) * (nr.states * nr.states - nr.states) + sum(log(n.perstate) * ((p * (p + 1) / 2) - no.zero.perstate / 2))

  list(
    prob.init = prob.init, prob.trans = prob.trans, Mu = Mu, Sig = Sig, SigInv = SigInv,
    loglik = loglik, bic = -loglik + log(ntot) * DF / 2, mmdl = -loglik + penmmdl / 2,
    u = u, state.assign = state.assign, state.assign.nonvirtual = state.assign[nonvirtual], statesize = sT0,
    niter = iter.hmmgl, warnings = warn.hmmgl
  )
}

##' Runs HMMGLasso_Chr for different number of states (K)
##'
##' Use this function to run HMMGLasso with different number of states. You can (optionally)
##' save results for each K (save.allfits=TRUE).
##'
##' @title HMMGLasso_Chromosome_Path
##' @param x data matrix
##' @param nr.states number of states
##' @param chromosome chromosome assignments (factor)
##' @param pen penalty function
##' @param lambda penalty parameter (default="lambda_univeral")
##' @param penalize.diagonal should diagonal of invcov be penalized? (default=FALSE)
##' @param init.u method for initializing state assignments (default='kmeans')
##' @param nstart.kmeans number of random starts in kmeans
##' @param iter.max.kmeans max number of iterations in kmeans
##' @param uinit no descr
##' @param init.pt method for initializing transition probabilities
##' @param term termination criterion
##' @param min.statesize Stop EM if any(statesize)<min.statesize; Default=5
##' @param save.allfits save all results (for each state) ? (TRUE or FALSE)
##' @param filename prefix for filenames of saved results (results are saved as: filename_fit.hmmgl_kXXX.rda)
##' @param ... other arguments for hmmglasso_chr
##' @return list consisting of
##' \item{selcrit}{model selection criteria (bic & mmdl) for different number of states}
##' \item{stateassign}{state assignments for different number of states
##' (matrix;dim=c(nrow(x),length(nr.states)))}
##' @author n.stadler
##' @export
##' @example ../nethmm-pkg_test.r
hmmglasso_chr_path <- function(x, nr.states, chromosome = as.factor(rep(1, nrow(x))),
                               pen = "glasso.parcor", lambda = "lambda_universal", penalize.diagonal = FALSE,
                               init.u = "kmeans", nstart.kmeans = 5, iter.max.kmeans = 100, uinit = NULL, init.pt = "self.trans",
                               term = 10^{
                                 -3
                               }, min.statesize = 5, save.allfits = TRUE, filename = NULL, ...) {
  ## run hmmglasso_chr for k %in% nr.states
  res <- lapply(
    nr.states,
    function(k) {
      cat("K=", k, "\n")
      fit.hmmgl <- hmmglasso_chr(
        x, k, chromosome, pen, lambda, penalize.diagonal,
        init.u, nstart.kmeans, iter.max.kmeans, uinit, init.pt,
        term, min.statesize, ...
      )
      if (save.allfits) {
        save(fit.hmmgl, file = paste(filename, "_", "fit.hmmgl_k", k, ".rda", sep = ""))
      }
      return(list(
        selcrit = c(fit.hmmgl$bic, fit.hmmgl$mmdl), state.assign = fit.hmmgl$state.assign,
        prob.trans = fit.hmmgl$prob.trans, prob.init = fit.hmmgl$prob.init
      ))
    }
  )
  res.selcrit <- sapply(res, function(x) {
    x[["selcrit"]]
  })
  rownames(res.selcrit) <- c("bic", "mmdl")
  colnames(res.selcrit) <- nr.states
  state.assign <- sapply(res, function(x) {
    x[["state.assign"]]
  })
  colnames(state.assign) <- nr.states
  return(list(selcrit = res.selcrit, state.assign = state.assign))
}

##' Parallel version of HMMGLasso_Chromosome_Path (replaces lapply with mclapply)
##'
##' Use this function to run HMMGLasso with different number of states. You can (optionally)
##' save results for each K (save.allfits=TRUE).
##'
##' @title HMMGLasso_Chr_Path
##' @param x data matrix
##' @param nr.states number of states
##' @param chromosome chromosome assignments (factor)
##' @param pen penalty function
##' @param lambda penalty parameter (default="lambda_univeral")
##' @param penalize.diagonal should diagonal of invcov be penalized? (default=FALSE)
##' @param init.u method for initializing state assignments (default='kmeans')
##' @param nstart.kmeans number of random starts in kmeans
##' @param iter.max.kmeans max number of iterations in kmeans
##' @param uinit no descr
##' @param init.pt method for initializing transition probabilities
##' @param term termination criterion
##' @param min.statesize Stop EM if any(statesize)<min.statesize; Default=5
##' @param save.allfits save all results (for each state) ? (TRUE or FALSE)
##' @param filename prefix for filenames of saved results (results are saved as: filename_fit.hmmgl_kXXX.rda)
##' @param mc.set.seed see mclapply
##' @param mc.preschedule see mclapply
##' @param ... other arguments for hmmglasso_chr
##' @return list consisting of
##' \item{selcrit}{model selection criteria (bic & mmdl) for different number of states}
##' \item{stateassign}{state assignments for different number of states
##' (matrix;dim=c(nrow(x),length(nr.states)))}
##' @author n.stadler
##' @export
##' @example ../nethmm-pkg_test.r
hmmglasso_chr_path_par <- function(x, nr.states, chromosome = as.factor(rep(1, nrow(x))),
                                   pen = "glasso.parcor", lambda = "lambda_universal", penalize.diagonal = FALSE,
                                   init.u = "kmeans", nstart.kmeans = 5, iter.max.kmeans = 100, uinit = NULL, init.pt = "self.trans",
                                   term = 10^{
                                     -3
                                   }, min.statesize = 5, save.allfits = TRUE, filename = NULL,
                                   mc.set.seed = FALSE, mc.preschedule = FALSE,
                                   mc.cores = getOption("mc.cores", 2L), ...) {
  ## run hmmglasso_chr for k %in% nr.states
  if (.Platform$OS.type == "unix") {
    res <- mclapply(as.list(nr.states),
      FUN = function(k) {
        cat("K=", k, "\n")
        fit.hmmgl <- hmmglasso_chr(
          x, k, chromosome, pen, lambda, penalize.diagonal,
          init.u, nstart.kmeans, iter.max.kmeans, uinit, init.pt,
          term, min.statesize, ...
        )
        if (save.allfits) {
          save(fit.hmmgl, file = paste(filename, "_", "fit.hmmgl_k", k, ".rda", sep = ""))
        }
        return(list(
          selcrit = c(fit.hmmgl$bic, fit.hmmgl$mmdl), state.assign = fit.hmmgl$state.assign,
          prob.trans = fit.hmmgl$prob.trans, prob.init = fit.hmmgl$prob.init
        ))
      },
      mc.set.seed = mc.set.seed, mc.preschedule = mc.preschedule, mc.cores = mc.cores
    )
    res.selcrit <- sapply(res, function(x) {
      x[["selcrit"]]
    })
    rownames(res.selcrit) <- c("bic", "mmdl")
    colnames(res.selcrit) <- nr.states
    state.assign <- sapply(res, function(x) {
      x[["state.assign"]]
    })
    colnames(state.assign) <- nr.states
    return(list(selcrit = res.selcrit, state.assign = state.assign))
  } else {
    stop("Windows does not support parallelisation via mclapply, using sequential lapply instead.")
  }
}

##################################
## Functions for Backward-Pruning##
##################################

##' Computes loglik, bic, mmdl, u
##'
##'
##' @title LogLik-Hmm
##' @param x no descr
##' @param nr.states no descr
##' @param logphi no descr
##' @param prob.init no descr
##' @param prob.trans no descr
##' @param Mu no descr
##' @param Sig no descr
##' @param SigInv no descr
##' @return u; statesize; loglik; bic; mmdl
##' @author n.stadler
loglik_hmm <- function(x, nr.states, logphi = NULL, prob.init = NULL, prob.trans = NULL, Mu, Sig, SigInv) {
  p <- ncol(x)
  nonvirtual <- apply(!is.na(x), 1, all)
  if (nr.states == 1) {
    loglik <- sum(dmvnorm(x[nonvirtual, ], Mu[, 1], Sig[, , 1], log = TRUE))
    u <- NULL
    statesize <- NULL
  } else {
    fit.E <- EXPStep.hmm(prob.trans, prob.init, logphi)
    loglik <- fit.E$LL
    u <- fit.E$u
    statesize <- colSums(u[nonvirtual, ])
  }

  ## compute bic/mmdl
  if (nr.states == 1) {
    n.perstate <- ntot <- nrow(x[nonvirtual, ])
  } else {
    n.perstate <- colSums(u[nonvirtual, ])
    ntot <- sum(n.perstate)
  }
  SigInv[abs(SigInv) < 10^{
    -3
  }] <- 0
  no.zero <- sum(SigInv == 0)
  DF <- p * nr.states + (nr.states - 1) + (nr.states * nr.states - nr.states) + nr.states * (p * (p + 1) / 2) - no.zero / 2
  no.zero.perstate <- apply(SigInv == 0, 3, sum)
  penmmdl <- p * sum(log(n.perstate)) + log(ntot) * (nr.states - 1) + log(ntot) * (nr.states * nr.states - nr.states) + sum(log(n.perstate) * ((p * (p + 1) / 2) - no.zero.perstate / 2))

  return(list(u = u, statesize = statesize, loglik = loglik, bic = -loglik + log(ntot) * DF / 2, mmdl = -loglik + penmmdl / 2))
}

##' As hmmglasso_init but also outputs loglik,bic,mmdl,u,statesize
##'
##'
##' @title hmmglasso_init2
##' @param x no descr
##' @param nr.states no descr
##' @param pen no descr
##' @param lambda no descr
##' @param u.init no descr
##' @param prob.trans.init no descr
##' @param prob.init.init no descr
##' @param term no descr
##' @param ... no descr
##' @return hmmglasso-output
##' @author n.stadler
hmmglasso_init2 <- function(x, nr.states,
                            pen = "glasso.parcor", lambda = sqrt(2 * nrow(x[apply(!is.na(x), 1, all), ]) * log(ncol(x[apply(!is.na(x), 1, all), ]))) / 2,
                            u.init = NULL, prob.trans.init = NULL, prob.init.init = NULL,
                            term = 10^{
                              -3
                            }, ...) {
  n <- nrow(x)
  p <- ncol(x)
  nonvirtual <- apply(!is.na(x), 1, all)

  fit <- hmmglasso_init(
    x = x, nr.states = nr.states,
    pen = pen, lambda = lambda,
    u.init = u.init, prob.trans.init = prob.trans.init, prob.init.init = prob.init.init,
    sT0 = rep(0, nr.states), sT1 = matrix(0, ncol(x), nr.states), sT2 = array(0, dim = c(ncol(x), ncol(x), nr.states)), sT3 = rep(0, nr.states), sT4 = matrix(0, nr.states, nr.states),
    term = term, ...
  )

  Mu <- fit$Mu
  Sig <- fit$Sig
  SigInv <- fit$SigInv
  prob.init <- fit$prob.init
  prob.trans <- fit$prob.trans
  if (nr.states == 1) {
    logphi <- NULL
  } else {
    logphi <- simplify2array(lapply(
      seq(nr.states),
      function(l) {
        logphi <- dmvnorm(x, Mu[, l], Sig[, , l], log = TRUE)
        logphi[!nonvirtual] <- 0
        return(logphi)
      }
    ))
  }
  fit.loglik <- loglik_hmm(x, nr.states, logphi, prob.init, prob.trans, Mu, Sig, SigInv)
  loglik <- fit.loglik$loglik
  bic <- fit.loglik$bic
  mmdl <- fit.loglik$mmdl
  u <- fit.loglik$u
  statesize <- fit.loglik$statesize
  if (nr.states == 1) {
    state.assign <- state.assign.nonvirtual <- NULL
  } else {
    state.assign <- apply(u, 1, which.max)
    state.assign.nonvirtual <- state.assign[nonvirtual]
  }

  return(list(
    prob.init = prob.init, prob.trans = prob.trans, Mu = Mu, Sig = Sig, SigInv = SigInv,
    loglik = loglik, bic = bic, mmdl = mmdl,
    u = u, state.assign = state.assign, state.assign.nonvirtual = state.assign.nonvirtual,
    statesize = statesize, warn = fit$warn, iter = fit$iter
  ))
}

##' Greedy Backward Pruning
##'
##'
##' @title Greedy Backward Pruning
##' @param x data matrix
##' @param nr.states.min endpoint (minimal number of states) of bwprun
##' @param nr.states.max startpoint (minimal number of states) of bwprun
##' @param pen penalty function
##' @param lambda penalty parameter (default=lambda_universal)
##' @param term termination criterion
##' @param init.u method for initialization of state assignments
##' @param init.pt method for initialization of transition probablities
##' @param del should delete operation be used (default='yes')
##' @param mer merge operation to be used (default='yes.emiss')
##' @param selcrit selection criterion to be used (default='mmdl')
##' @param reinit.out default=TRUE
##' @param save.allfits save all results (for each state) ? (TRUE or FALSE)
##' @param filename prefix for filenames of saved results (results are saved as: filename_bwprun_kXXX.rda)
##' @param ... other arguments for hmmglasso_init2
##' @return hmmglasso-output
##' @author n.stadler
##' @export
##' @example ../nethmm-pkg_test.r
bwprun_hmmglasso <- function(x,
                             nr.states.min = 1, nr.states.max = 15,
                             pen = "glasso.parcor", lambda = sqrt(2 * nrow(x[apply(!is.na(x), 1, all), ]) * log(ncol(x[apply(!is.na(x), 1, all), ]))) / 2,
                             term = 10^{
                               -3
                             },
                             init.u = "kmeans", init.pt = "uniform", nstart.kmeans = 1,
                             del = "yes", mer = "yes.emiss", selcrit = "mmdl",
                             reinit.out = TRUE, min.statesize = 5,
                             save.allfits = FALSE, filename = NULL, ...) {
  ## Nonvirtual observations
  nonvirtual <- apply(!is.na(x), 1, all)

  ##########################
  ## Initialization at Kmax##
  ##########################

  # Cap Kmax based on sample size and min.statesize
  n_eff <- sum(nonvirtual)
  max_possible_k <- floor(n_eff / min.statesize)
  if (nr.states.max > max_possible_k) {
    cat(
      "bwprun: Reducing Kmax from", nr.states.max, "to", max_possible_k,
      "based on N=", n_eff, "and min.statesize=", min.statesize, "\n"
    )
    # Ensure at least nr.states.min
    nr.states.max <- max(max_possible_k, nr.states.min)
  }

  k <- nr.states.max
  # Use robust nstart for the first attempt
  fit.init.u <- func.uinit(x, k, init = init.u, nstart.kmeans = nstart.kmeans)
  u <- fit.init.u$u
  prob.trans <- func.ptinit(k, init = init.pt)$prob.trans
  prob.init <- rep(1 / k, k)
  fit.hmmgl <- hmmglasso_init2(
    x = x, nr.states = k,
    pen = pen, lambda = lambda,
    u.init = u, prob.trans.init = prob.trans, prob.init.init = prob.init,
    term = term, min.statesize = min.statesize, ...
  )
  if (reinit.out == TRUE) {
    retry_count <- 0
    max_retries <- 20 # Try hard to find a valid init for this K

    while (!is.null(fit.hmmgl$warn) && grepl("state too small", fit.hmmgl$warn)) {
      if (retry_count < max_retries) {
        retry_count <- retry_count + 1
        cat("hmmglasso at K=", k, ": state too small, retrying initialization (", retry_count, "/", max_retries, ")\n")

        # Fresh random initialization with nstart=1 to ensure diversity
        fit.init.u <- func.uinit(x, k, init = init.u, nstart.kmeans = 1)
        u <- fit.init.u$u
        prob.trans <- func.ptinit(k, init = init.pt)$prob.trans
        prob.init <- rep(1 / k, k)

        fit.hmmgl <- hmmglasso_init2(
          x = x, nr.states = k,
          pen = pen, lambda = lambda,
          u.init = u, prob.trans.init = prob.trans, prob.init.init = prob.init,
          term = term, min.statesize = min.statesize, ...
        )
      } else {
        cat("hmmglasso at K=", k, ": failed after", max_retries, "retries. Reducing K.\n")
        k <- k - 1
        if (k < nr.states.min) break # Stop if we go below min

        retry_count <- 0 # Reset retries for new K

        fit.init.u <- func.uinit(x, k, init = init.u, nstart.kmeans = 1)
        u <- fit.init.u$u
        prob.trans <- func.ptinit(k, init = init.pt)$prob.trans
        prob.init <- rep(1 / k, k)
        fit.hmmgl <- hmmglasso_init2(
          x = x, nr.states = k,
          pen = pen, lambda = lambda,
          u.init = u, prob.trans.init = prob.trans, prob.init.init = prob.init,
          term = term, min.statesize = min.statesize, ...
        )
      }
    }
  }

  cat("start bwprun at Kmax: ", k, "\n")
  ## Save initialization,state.name,selcrit.hmmgl for k=1,...,K_max
  res.init <- list()
  state.name <- list()
  state.name[[paste("K=", k, sep = "")]] <- as.character(1:k)
  selcrit.hmmgl <- rep(NA, k)
  selcrit.del <- selcrit.mer <- Inf
  selcrit.hmmgl[k] <- fit.hmmgl[[selcrit]]

  # Enforce min.statesize: If initial model is invalid, set score to Inf
  if (!is.null(fit.hmmgl$warn) && grepl("state too small", fit.hmmgl$warn)) {
    selcrit.hmmgl[k] <- Inf
  }
  res.init[[paste("K=", k, sep = "")]] <- list(u = fit.hmmgl$u, prob.trans = fit.hmmgl$prob.trans, prob.init = fit.hmmgl$prob.init)
  if (save.allfits) {
    save(fit.hmmgl, file = paste(filename, "_", "bwprun_k", k, ".rda", sep = ""))
  }
  #####################
  ## Start with Bwprun##
  #####################
  while (k >= nr.states.min) {
    Mu <- fit.hmmgl$Mu
    Sig <- fit.hmmgl$Sig
    prob.trans <- fit.hmmgl$prob.trans
    statesize <- fit.hmmgl$statesize
    u <- fit.hmmgl$u

    if (k != nr.states.min) {
      if (del == "yes") {
        #########################
        ## delete smallest state##
        #########################
        sm.state <- which.min(statesize)
        u.del <- u[, -sm.state, drop = FALSE]
        u.del[which(rowSums(u.del) == 0), ] <- 1 / (k - 1)
        u.del <- u.del / rowSums(u.del)
        prob.init.del <- rep(1 / (k - 1), length = k - 1)
        prob.trans.del <- prob.trans[-sm.state, -sm.state, drop = FALSE]
        norm.pt.del <- rowSums(prob.trans.del)
        prob.trans.del <- prob.trans.del / norm.pt.del
        prob.trans.del[norm.pt.del == 0, ] <- 1 / (k - 1)
        fit.hmmgl.del <- hmmglasso_init2(
          x = x, nr.states = k - 1,
          pen = pen, lambda = lambda,
          u.init = u.del, prob.trans.init = prob.trans.del, prob.init.init = prob.init.del,
          term = term, min.statesize = min.statesize, ...
        )
        selcrit.del <- fit.hmmgl.del[[selcrit]]
        # Enforce min.statesize: If warning exists, disqualify this model
        if (!is.null(fit.hmmgl.del$warn) && grepl("state too small", fit.hmmgl.del$warn)) {
          selcrit.del <- Inf
        }
      }
      if (mer == "yes.emiss") {
        ## merge closest states (emission probabilities)
        bwstate.kldist <- w.kldist(Mu, Sig)
        sel.k <- which(bwstate.kldist$state.kldist == bwstate.kldist$min.state.kldist, arr.ind = TRUE)[1, ]
        u.mer <- cbind(u[, -sel.k], rowSums(u[, sel.k]))
        prob.init.mer <- rep(1 / (k - 1), length = k - 1)
        prob.trans.mer <- cbind(prob.trans[-sel.k, -sel.k, drop = FALSE], rowSums(prob.trans[-sel.k, sel.k, drop = FALSE]))
        prob.trans.mer <- rbind(prob.trans.mer, rep(1 / (k - 1), k - 1))
        fit.hmmgl.mer <- hmmglasso_init2(
          x = x, nr.states = k - 1,
          pen = pen, lambda = lambda,
          u.init = u.mer, prob.trans.init = prob.trans.mer, prob.init.init = prob.init.mer,
          term = term, min.statesize = min.statesize, ...
        )
        selcrit.mer <- fit.hmmgl.mer[[selcrit]]
        # Enforce min.statesize: If warning exists, disqualify this model
        if (!is.null(fit.hmmgl.mer$warn) && grepl("state too small", fit.hmmgl.mer$warn)) {
          selcrit.mer <- Inf
        }
      }
      if (mer == "yes.pt") {
        ## merge closest states (transition probabilities)
        bwstate.ptdist <- ptdist(prob.trans)
        sel.k <- which(bwstate.ptdist$state.ptdist == bwstate.ptdist$min.state.ptdist, arr.ind = TRUE)[1, ]
        u.mer <- cbind(u[, -sel.k], rowSums(u[, sel.k]))
        prob.init.mer <- prob.init.del <- rep(1 / (k - 1), length = k - 1)
        prob.trans.mer <- cbind(prob.trans[-sel.k, -sel.k, drop = FALSE], rowSums(prob.trans[-sel.k, sel.k, drop = FALSE]))
        prob.trans.mer <- rbind(prob.trans.mer, rep(1 / (k - 1), k - 1))
        fit.hmmgl.mer <- hmmglasso_init2(
          x = x, nr.states = k - 1,
          pen = pen, lambda = lambda,
          u.init = u.mer, prob.trans.init = prob.trans.mer, prob.init.init = prob.init.mer,
          term = term, min.statesize = min.statesize, ...
        )
        selcrit.mer <- fit.hmmgl.mer[[selcrit]]
        # Enforce min.statesize: If warning exists, disqualify this model
        if (!is.null(fit.hmmgl.mer$warn) && grepl("state too small", fit.hmmgl.mer$warn)) {
          selcrit.mer <- Inf
        }
      }
      if (selcrit.del < selcrit.mer) {
        cat("        merge or delete?", "delete state ", state.name[[paste("K=", k, sep = "")]][sm.state], "\n\n")
        fit.hmmgl <- fit.hmmgl.del
        state.name[[paste("K=", k - 1, sep = "")]] <- state.name[[paste("K=", k, sep = "")]][-sm.state]
      } else {
        cat("        merge or delete?", "merge states ", state.name[[paste("K=", k, sep = "")]][sel.k], "\n\n")
        fit.hmmgl <- fit.hmmgl.mer
        state.name[[paste("K=", k - 1, sep = "")]] <- c(state.name[[paste("K=", k, sep = "")]][-sel.k], paste(state.name[[paste("K=", k, sep = "")]][sel.k], collapse = "+"))
      }
      cat("bwprun: nr states", k - 1, "\n")
      selcrit.hmmgl[k - 1] <- fit.hmmgl[[selcrit]]

      # Enforce min.statesize: If selected model is invalid, set score to Inf
      if (!is.null(fit.hmmgl$warn) && grepl("state too small", fit.hmmgl$warn)) {
        selcrit.hmmgl[k - 1] <- Inf
      }
      res.init[[paste("K=", k - 1, sep = "")]] <- list(u = fit.hmmgl$u, prob.trans = fit.hmmgl$prob.trans, prob.init = fit.hmmgl$prob.init)
      if (save.allfits) {
        save(fit.hmmgl, file = paste(filename, "_", "bwprun_k", k - 1, ".rda", sep = ""))
      }
    } # end if(k!=nr.states.min){
    k <- k - 1
  }
  # optimal selcrit-solution
  fit.hmmgl.opt <- hmmglasso_init2(
    x = x, nr.states = which.min(selcrit.hmmgl),
    pen = pen, lambda = lambda,
    u.init = res.init[[paste("K=", which.min(selcrit.hmmgl), sep = "")]]$u,
    prob.trans.init = res.init[[paste("K=", which.min(selcrit.hmmgl), sep = "")]]$prob.trans,
    prob.init.init = res.init[[paste("K=", which.min(selcrit.hmmgl), sep = "")]]$prob.init,
    term = term, min.statesize = min.statesize, ...
  )

  return(list(selcrit = selcrit.hmmgl, res.init = res.init, state.name = state.name, fit.hmmgl.opt = fit.hmmgl.opt))
}


#############################
## Log-likelihood of MVN-HMM##
#############################
##' Computes log-likelihood of MVN-HMM
##'
##'
##' @title LogLik_HMM_Chr
##' @param x data matrix
##' @param chromosome chromosome assignments (factor)
##' @param prob.init initial probabilities (8! we advise not to specifiy this variable)
##' @param prob.trans transition probabilities
##' @param Mu state-specific means (dim(Mu)=c(ncol(x),nr.states))
##' @param Sig state-specific covariance matrices (dim(Sig)=c(ncol(x),ncol(x),nr.states))
##' @return log-likelihood
##' @author n.stadler
##' @export
##' @example ../nethmm-pkg_test.r
loglik_hmm_chr <- function(x, chromosome = as.factor(rep(1, nrow(x))),
                           prob.init = rep(1 / ncol(prob.trans), ncol(prob.trans)), prob.trans, Mu, Sig) {
  ## often it is useful to set prob.init=rep(1/K,K) to avoid problems

  ## Factor chromosome ok ?
  if (!is.factor(chromosome)) {
    warning("chromosome must be a factor")
  }
  ## compute loglik
  nonvirtual <- apply(!is.na(x), 1, all)
  nr.states <- ncol(Mu)
  if (nr.states == 1) {
    loglik <- sum(dmvnorm(x[nonvirtual, ], Mu[, 1], Sig[, , 1], log = TRUE))
  } else {
    logphi <- simplify2array(lapply(
      seq(nr.states),
      function(k) {
        logphi <- dmvnorm(x, Mu[, k], Sig[, , k], log = TRUE)
        logphi[!nonvirtual] <- 0
        return(logphi)
      }
    ))
    loglik <- 0
    for (chr in levels(chromosome)) {
      fit.E <- EXPStep.hmm(prob.trans, prob.init, logphi[chromosome == chr, , drop = FALSE])
      loglik <- loglik + fit.E$LL
    }
  }

  return(list(loglik = loglik))
}
