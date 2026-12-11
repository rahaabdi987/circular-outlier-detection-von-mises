# =========================================================
# EM Algorithm for a Mixture of Two Von Mises Distributions
# =========================================================
#
# This function implements an Expectation-Maximization (EM)
# algorithm to estimate the parameters of a two-component
# mixture of Von Mises distributions.
#
# The function generates circular data from a mixture model
# and iteratively estimates the component mean directions,
# concentration parameters, and mixing proportion.
#
# It also provides component classification, squared errors
# between estimated and true parameters, and an iteration
# trace to monitor the convergence of the algorithm.
#
# Arguments:
#   n         : Number of observations (default = 10000).
#   h         : Maximum number of EM iterations (default = 500).
#   meanobs1  : True mean direction of component 1 (default = 0.5*pi).
#   meanobs2  : True mean direction of component 2 (default = pi).
#   kappaobs1 : True concentration parameter of component 1
#               (default = 10.3).
#   kappaobs2 : True concentration parameter of component 2
#               (default = 12.8).
#   pobs      : Mixing proportion of component 1 (default = 0.01).
#   tol       : Convergence tolerance (default = 1e-6).
#
# Returns:
#   Estimates       : Estimated mixture model parameters.
#   Squared_Error   : Squared errors of the estimated parameters.
#   Iterations      : Number of iterations performed.
#   Trace           : Parameter estimates across iterations.
#   Component1      : Indices of observations assigned to component 1.
#   Component2      : Indices of observations assigned to component 2.
#   Theta           : Generated circular observations.
#   True_Parameters : True parameters used in data generation.
#
# =========================================================


library(CircStats)

run_em_von_mises <- function(
    n = 10000,
    h = 500,
    meanobs1 = 0.5*pi,
    meanobs2 = pi,
    kappaobs1 = 10.3,
    kappaobs2 = 12.8,
    pobs = 0.01,
    tol = 1e-6)
{
  
  ##################################################
  ## Generate Data (ONLY ONCE)
  ##################################################
  
  z <- rbinom(n, 1, pobs)
  
  randata1 <- rvm(n, meanobs1, kappaobs1)
  randata2 <- rvm(n, meanobs2, kappaobs2)
  
  theta <- (z*randata1 + (1-z)*randata2) %% (2*pi)
  
  ##################################################
  ## Storage
  ##################################################
  
  Result <- matrix(NA, h, 5)
  
  colnames(Result) <- c(
    "mu1",
    "mu2",
    "kappa1",
    "kappa2",
    "p1"
  )
  
  ##################################################
  ## Initial Values
  ##################################################
  
  Result[1,] <- c(
    0.035*pi,
    1.01*pi,
    10.3,
    10,
    0.1
  )
  
  ##################################################
  ## EM Algorithm
  ##################################################
  
  for(e in 2:h)
  {
    
    p <- c(Result[e-1,5],
           1-Result[e-1,5])
    
    mu <- Result[e-1,1:2]
    
    kappa <- Result[e-1,3:4]
    
    ################################################
    ## E-step
    ################################################
    
    f <- matrix(0,n,2)
    
    for(j in 1:2)
    {
      f[,j] <- dvm(theta,
                   mu[j],
                   kappa[j])
    }
    
    tt <- matrix(0,n,2)
    
    for(i in 1:n)
    {
      den <- p[1]*f[i,1] +
        p[2]*f[i,2]
      
      den <- max(
        den,
        .Machine$double.eps
      )
      
      tt[i,1] <- p[1]*f[i,1]/den
      tt[i,2] <- p[2]*f[i,2]/den
    }
    
    ################################################
    ## M-step : mu
    ################################################
    
    for(j in 1:2)
    {
      sorat <- sum(
        tt[,j]*sin(theta)
      )
      
      makhrj <- sum(
        tt[,j]*cos(theta)
      )
      
      mu[j] <- atan2(
        sorat,
        makhrj
      ) %% (2*pi)
    }
    
    ################################################
    ## M-step : kappa
    ################################################
    
    d <- numeric(2)
    
    for(j in 1:2)
    {
      
      weight_j <- sum(tt[,j])
      
      if(weight_j < 1e-8)
      {
        d[j] <- 0
        kappa[j] <- 0.01
        next
      }
      
      d[j] <-
        sum(
          tt[,j]*
            cos(theta-mu[j])
        )/
        weight_j
      
      d[j] <- min(d[j],0.999)
      d[j] <- max(d[j],0.001)
      
      kappa[j] <-
        (1.28 - 0.53*d[j]^2) *
        tan(pi*d[j]/2)
      
      ## Prevent numerical instability
      if(!is.finite(kappa[j]))
        kappa[j] <- 500
      
      kappa[j] <- min(kappa[j],500)
      kappa[j] <- max(kappa[j],0.01)
    }
    
    ################################################
    ## Mixing Proportion
    ################################################
    
    p1 <- sum(tt[,1])/n
    
    ################################################
    ## Label Switching Control
    ################################################
    
    if(any(is.na(mu)) ||
       any(is.na(kappa)))
    {
      stop(
        paste(
          "NA detected at iteration",
          e
        )
      )
    }
    if(mu[1] > mu[2])
    {
      mu <- mu[c(2,1)]
      kappa <- kappa[c(2,1)]
      p1 <- 1-p1
    }
    
    ################################################
    ## Save Iteration
    ################################################
    
    Result[e,] <- c(
      mu[1],
      mu[2],
      kappa[1],
      kappa[2],
      p1
    )
    
    ################################################
    ## Convergence
    ################################################
    
    if(
      sum(
        (Result[e,]-
         Result[e-1,])^2
      ) < tol
    )
    {
      cat(
        "Converged at iteration:",
        e,
        "\n"
      )
      break
    }
  }
  
  ##################################################
  ## Final Estimates
  ##################################################
  
  Final <- Result[e,]
  
  ##################################################
  ## Classification
  ##################################################
  
  zz <- max.col(tt)
  
  component1 <- which(zz==1)
  component2 <- which(zz==2)
  
  ##################################################
  ## Squared Errors
  ##################################################
  
  true.par <- c(
    meanobs1,
    meanobs2,
    kappaobs1,
    kappaobs2,
    pobs
  )
  
  SE <- (Final-true.par)^2
  
  names(SE) <- c(
    "SE.mu1",
    "SE.mu2",
    "SE.kappa1",
    "SE.kappa2",
    "SE.p1"
  )
  
  ##################################################
  ## Output
  ##################################################
  
  return(
    list(
      Estimates = Final,
      Squared_Error = SE,
      Iterations = e,
      Trace = Result[1:e,],
      Component1 = component1,
      Component2 = component2,
      Theta = theta,
      True_Parameters = true.par
    )
  )
}

out <- run_em_von_mises()
out$Estimates
out$Squared_Error

