# =========================================================
# Circular COVRATIO Function
# =========================================================
#
# This function implements the COVRATIO diagnostic for
# circular regression models. It evaluates the influence
# of individual observations by comparing the determinants
# of the estimated covariance matrices from the full model
# and leave-one-out models.
#
# The function supports Fourier terms of configurable order
# and identifies the observation with the largest deviation
# from COVRATIO = 1.
#
# Arguments:
#   u     : Circular predictor values (in radians).
#   v     : Circular response values (in radians).
#   order : Positive integer specifying the order of the
#           Fourier terms (default = 1).
#
# Returns:
#   COVRATIO           : COVRATIO values for all observations.
#   p                  : Absolute deviations from 1.
#   maxP               : Maximum absolute deviation.
#   influential_point  : Index of the most influential observation.
#
# =========================================================


circular_covratio <- function(u, v, order = 1) {
  
  n <- length(u)
  
  if (length(u) != length(v)) {
    stop("u and v must have the same length.")
  }
  
  if ((n - 1) <= 2 * (2 * order + 1)) {
    stop("Sample size is too small for leave-one-out COVRATIO calculation.")
  }
  
  # ---------- design matrix ----------
  k <- 1:order
  
  U <- cbind(
    1,
    outer(u, k, function(x, k) cos(k * x)),
    outer(u, k, function(x, k) sin(k * x))
  )
  
  V1 <- cos(v)
  V2 <- sin(v)
  
  # ---------- full model ----------
  XtX <- t(U) %*% U
  
  invXtX <- tryCatch(
    solve(XtX),
    error = function(e) solve(XtX + 1e-8 * diag(ncol(U)))
  )
  
  M <- U %*% invXtX %*% t(U)
  I <- diag(n)
  
  RO <- matrix(0, nrow = 2, ncol = 2)
  
  RO[1,1] <- t(V1) %*% (I - M) %*% V1
  RO[2,2] <- t(V2) %*% (I - M) %*% V2
  RO[1,2] <- t(V1) %*% (I - M) %*% V2
  RO[2,1] <- t(V2) %*% (I - M) %*% V1
  
  
  covrao <- (1 / (n - 2 * (2 * order + 1))) * RO
  det_full <- det(covrao)
  
  # ---------- leave-one-out ----------
  Deterr <- numeric(n)
  
  for (j in 1:n) {
    
    uu <- u[-j]
    vv <- v[-j]
    
    k <- 1:order
    
    U <- cbind(
      1,
      outer(uu, k, function(x, k) cos(k * x)),
      outer(uu, k, function(x, k) sin(k * x))
    )
    
    V1 <- cos(vv)
    V2 <- sin(vv)
    
    XtX <- t(U) %*% U
    
    invXtX <- tryCatch(
      solve(XtX),
      error = function(e) solve(XtX + 1e-8 * diag(ncol(U)))
    )
    
    M <- U %*% invXtX %*% t(U)
    I <- diag(n - 1)
    
    RO <- matrix(0, nrow = 2, ncol = 2)
    
    RO[1,1] <- t(V1) %*% (I - M) %*% V1
    RO[2,2] <- t(V2) %*% (I - M) %*% V2
    RO[1,2] <- t(V1) %*% (I - M) %*% V2
    RO[2,1] <- t(V2) %*% (I - M) %*% V1
    
    covraoo <- (1 / ((n - 1) - 2 * (2 * order + 1))) * RO
    
    Deterr[j] <- det(covraoo)
  }
  
  # ---------- COVRATIO ----------
  COVRATIO <- Deterr / det_full
  
  p <- abs(COVRATIO - 1)
  
  list(
    COVRATIO = COVRATIO,
    p = p,
    maxP = max(p),
    influential_point = which.max(p)
  )
}



# =========================================================
# Example
# =========================================================


set.seed(123)
n <- 30
u <- runif(n, 0, 2*pi)
v <- (u + rnorm(n, 0, 0.3)) %% (2*pi)

result <- circular_covratio(u, v, order = 1)
result$COVRATIO
result$p
result$maxP
result$influential_point





