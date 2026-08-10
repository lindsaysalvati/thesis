
library(mvtnorm)
library(MASS)

# singular test
singularity <- function(X){
  X <- X
  if (sum(is.nan(X)) == 0){
    tmp <- eigen(X)
    if ( sum(is.nan(tmp$values)) == 0 & sum(is.complex(tmp$values)) == 0){
      index <- sum(tmp$values <= 1e-8) 
      if (index != 0){ 
        singular <- TRUE
      } else {
        singular <- FALSE
      }
    } else {
      singular <- TRUE
    }
  } else {
    singular <- TRUE
  }
  return(singular)
}
singularity_new <- function(X) {
  if (any(is.nan(X)) || any(is.infinite(X))) return(TRUE)
  
  tmp <- eigen(X, only.values = TRUE)$values
  
  # 1. Check for complex numbers or NaNs in eigenvalues
  if (any(is.nan(tmp)) || !is.numeric(tmp)) return(TRUE)
  
  # 2. Check for "near-zero" (Absolute value threshold)
  # This stops the function from flagging your healthy negative values
  if (any(abs(tmp) < 1e-10)) return(TRUE)
  
  # 3. Check for non-negative eigenvalues 
  # (If they are > 0, you're at a minimum/saddle point, not a maximum)
  if (any(tmp > 0)) {
    warning("Hessian has positive eigenvalues; optimization may be unstable.")
    return(TRUE) 
  }
  
  return(FALSE)
}


# locate all parameters

# missing functions:
Emis <- function(y, mu, sigma){
  ## Replace missing observation to its conditional expectation under MVN ##
  mu <- mu
  sigma <- sigma
  y <- y
  if (length(y) > 1){
    misid <- which(is.na(y))
    ml <- length(misid)
    ol <- length(y) - ml
    if (ml*ol == 0){
      return(y)
    } else if (ml > 0){
      yobs <- y[-misid]
      ymis <- y[misid]
      Covinv <- ginv(sigma[-misid,-misid]) # Moore-Penrose inverse to avoid error during simulation 
      E <- matrix(mu[misid], ncol = 1) + matrix(sigma[misid,-misid],nrow = ml) %*% Covinv %*% matrix((yobs - mu[-misid]), ncol = 1)
      y[misid] <- as.vector(E)
      return(y)
    }
  } else {
    return(mu)
  }
}

Vmis <- function(y,sigma,index1,index2){
  ## Find variance-covariance metrix of Ymis given Yobs in individual-level ##
  sigma <- sigma
  y <- y
  misid <- which(is.na(y))
  ml <- length(misid)
  ol <- length(y) - ml
  SS <- matrix(0, length(y), length(y))
  if (ml*ol == 0){
    # Either all missing or all complete #
    return(0)
  } else if (ml > 0){
    # At least one is observed and one is missing # 
    Soo <- sigma[-misid,-misid]
    Smm <- sigma[misid,misid]
    Som <- sigma[-misid,misid]
    Smo <- sigma[misid,-misid]
    Covinv <- ginv(Soo) # Moore-Penrose inverse to avoid error during simulation
    E <- Smm - Smo %*% Covinv %*% Som
    SS[misid,misid] <- E
    return(SS[index1,index2])
  }
}

#normal density fn:
norm.density2 <- function(Y, mean, sigma){
  Y <- Y
  P <- length(Y)
  obs <- which(is.na(Y) == FALSE)
  if (sum(is.na(Y)) == P){
    tmp <- 1
  } else {
    Y.obs <- Y[obs] 
    mu <- matrix(mean, P, 1, byrow = TRUE)
    mu.obs <- mu[obs,]
    sigma.obs <- sigma[obs, obs]
    tmp <- exp( - t(Y.obs - mu.obs) %*% ginv(sigma.obs) %*% (Y.obs - mu.obs) / 2)
    if (is.null(dim(sigma.obs)) == TRUE){
      tmp <- (sigma.obs^(-1/2)) * tmp 
    } else { 
      if (det(sigma.obs) > 0){
        tmp <- (det(sigma.obs)^(-1/2)) * tmp
      } else {
        cat('Caution!! Covariance matrix of is singular','\n')
      } 
    }
  } 
  return(tmp)
}

#index functions

index.mu <- function(cls,t,param){
  if (param$mu.time == TRUE){
    nlvc <- model$nlvc
    t <- 1
  } else {
    nlvc <- model$nlvc
    t <- t
  }
  t <- t 
  cls <- cls
  tt <- 1:P[1]
  cls.effect <- P[1] * (cls - 1)
  time.effect <- P[1] * nlvc * (t-1)
  value <- tt + cls.effect + time.effect
  return(value) 
}
index.sigma <- function(cls,t){
  t <- t 
  cls <- cls
  tt <- 1:(P[1]*P[1])
  cls.effect <- P[1] * P[1] * (cls - 1)
  time.effect <- P[1] * P[1] * nlvc * (t-1)
  value <- tt + cls.effect + time.effect
  return(value)
}
index.rho <- function(p,cls,t){
  t <- t
  p <- p
  cls <- cls
  res.effect <- 1:(nrs[p]-1)
  if (p == 1){
    item.effect <- 0
  } else {
    item.effect <- numeric(P[2])
    for (item in 1:(p-1)){
      item.effect[item] <- nrs[item]-1
    }
  }
  cls.effect <- sum(nrs - 1) * (cls - 1)
  time.effect <- sum(nrs - 1)*nlvc*(t-1) 
  value <- res.effect + sum(item.effect) + cls.effect + time.effect
  return(value)
}
index.eta <- function(t,pf){
  t <- t 
  pf <- pf
  cls.effect <- 1:(nlvc - 1) 
  time.effect <- (nlvc - 1) * (t - 1)
  pf.effect <- (nlvc - 1) * nt * (pf - 1)
  value <- cls.effect + pf.effect + time.effect
  return(value)
}

index.beta <- function(pf){
  pf <- pf
  tt <- 1:(ncov + 1) 
  pf.effect <- (ncov + 1) * (pf - 1)
  value <- tt + pf.effect
  return(value)  
} 

index.delta <- function(pf){
  pf <- pf
  tt <- 1:(nsurvcov) 
  pf.effect <- (nsurvcov) * (pf - 1)
  value <- tt + pf.effect
  return(value)  
} 
index.lambda <- function(npf){
  value <- npf
  return(value)
}

param.invert <- function(param, model){
  # Unpack needed variables from the model object
  nrs <- model$nrs
  nlvc <- model$nlvc
  nt <- model$nt
  P <- model$P
  npf <- model$npf
  ncov <- if(is.null(model$ncov)) 0 else model$ncov
  nsurvcov <- if(is.null(model$nsurvcov)) 0 else model$nsurvcov
  index.prop <- 1:(npf-1)
  
  if (model$ncov > 0){
    index.beta <- function(pf){
      pf <- pf
      tt <- 1:(ncov + 1) 
      pf.effect <- (ncov + 1) * (pf - 1)
      value <- tt + pf.effect
      return(value)  
    }
    #surv params:
    index.lambda <- function(npf){
      value <- npf
      return(value)
    }
    
    index.delta <- function(pf){
      pf <- pf
      tt <- 1:(nsurvcov) 
      pf.effect <- (nsurvcov) * (pf - 1)
      value <- tt + pf.effect
      return(value)  
    } 
  } 
  param <- param
  mean <- param$mu
  sigma <- param$sigma 
  if (param$rho.time == TRUE){
    rho.length <- sum(nrs - 1) * nlvc
  } else { 
    rho.length <- sum(nrs - 1) * nt * nlvc
  } 
  if (param$mu.time == TRUE){
    mu.length <- dim(param$mu)[1]*nlvc
  } else { 
    mu.length <- dim(param$mu)[1]*nlvc * nt
  } 
  if (param$sigma.time == TRUE){
    sigma.length <- dim(param$mu)[1] * (dim(param$mu)[1] + 1)/2
  } else { 
    sigma.length <- dim(param$mu)[1] * (dim(param$mu)[1] + 1)/2 * nt
  } 
  if (is.null(param$beta) == TRUE){
    prop.length <- npf - 1
  } else {
    prop.length <- (ncov + 1) * (npf - 1) 
  }
  eta.length <- (nlvc - 1) * nt * npf
  #survival params:
  
  lambda.length <- npf 
  
  if (nsurvcov == 0){
    delta.length <- 0
  } else {
    delta.length <- (nsurvcov) * (npf)  
  }
  
  num.param <- prop.length + eta.length + mu.length + rho.length + lambda.length + delta.length
  theta <- rep(NA, num.param)
  if (is.null(param$beta) == TRUE){
    theta[index.prop] <- param$prop[2:npf]
  } else {
    for (pf in 2:npf){
      theta[index.beta(pf - 1)] <- param$beta[,pf]
    }
  }
  for (pf in 1:npf){
    for (t in 1:nt){
      theta[prop.length + index.eta(t,pf)] <- param$eta[1:(nlvc-1),t,pf] 
    } 
  }
  if (param$mu.time == FALSE){
    for (t in 1:nt){
      for (p in 1:P[1]){
        for (cls in 1:nlvc){
          theta[prop.length + eta.length + index.mu(cls,t,param)] <- param$mu[,cls,t]
        } 
      }
    } 
  } else {
    for (p in 1:P[1]){
      for (cls in 1:nlvc){
        theta[prop.length + eta.length + index.mu(cls,1,param)] <- param$mu[,cls,1]
      }   
    }
  }
  if (param$rho.time == FALSE){
    for (t in 1:nt){
      for (p in 1:P[2]){
        for (cls in 1:nlvc){
          theta[prop.length + eta.length + mu.length + index.rho(p,cls,t)] <- param$rho[p,1:(nrs[p]-1),cls,t]  
        } 
      }
    } 
  } else {
    for (p in 1:P[2]){
      for (cls in 1:nlvc){
        theta[prop.length + eta.length + mu.length + index.rho(p,cls,1)] <- param$rho[p,1:(nrs[p]-1),cls,1]  
      } 
    }
  }
  for (pf in 1:npf){
    theta[prop.length + eta.length + mu.length + rho.length + index.lambda(pf)] <- param$lambda0[pf]
  }
  if (nsurvcov > 0){
    for (pf in 1:npf){
      theta[prop.length + eta.length + mu.length + rho.length + lambda.length+ index.delta(pf)] <- param$delta[,pf]
    }
  }
  return(theta)
}

#convert vector to beta matrix
beta.convert <- function(vector){
  vector<- vector
  beta <- matrix(0, nrow=(ncov+1),ncol=npf)
  beta[,-1] <- vector[1:prop.length]
  return(beta)
}


Surv.MixLCPA.EM <- function(Y, X, W, param, model){
  
  Y <- Y
  X <- X
  W <- W
  param <- param  
  model <- model
  if (is.null(dim(Y)) == TRUE){
    Y <- matrix(Y,length(Y),1) #turn into correct form 
    N <- length(Y)
  } else {
    N <- dim(Y)[1]
  }
  ncov <- model$ncov 
  mean <- param$mu
  nlvc <- model$nlvc #number latent vars
  nt <- model$nt #number time pts
  sigma <- param$sigma 
  P <- model$P 
  npf <- model$npf #number profiles
  nrs <- model$nrs
  if(is.null(param$delta)==TRUE){
    nsurvcov <- 0
  } else {
    nsurvcov <- model$nsurvcov
  }
  q <- param$q
  
  # if (P[2] > 1){ #get length of each cat variable
  #   nrs <- apply(param$rho[,,1,1] > 0, 1, sum) #apply sum counts how many probs > 0
  # } else { # so if there was a categorical variable with only 2 levels but others with 4, the 2 level would only have probs in 1,2 and 3,4 would be 0
  #   nrs <- length(param$rho[,,1,1])
  # } 
  
  delta <- param$delta
  
  #convert vector to beta matrix
  beta.convert <- function(vector){
    vector<- vector
    beta <- matrix(0, nrow=(ncov+1),ncol=npf)
    beta[,-1] <- vector[1:prop.length]
    return(beta)
  }
  
  ##get lengths for parameters
  if (param$rho.time == TRUE){
    rho.length <- sum(nrs - 1) * nlvc 
  } else { 
    rho.length <- sum(nrs - 1) * nt * nlvc #for each time point - when rho.time = false
  } 
  if (param$mu.time == TRUE){
    mu.length <- dim(param$mu)[1]*nlvc
  } else { 
    mu.length <- dim(param$mu)[1]*nlvc * nt  #for each time point - when mu.time = false
  }  
  
  if (param$sigma.time == TRUE){
    sigma.length <- dim(param$mu)[1] * (dim(param$mu)[1] + 1)/2 
  } else { 
    sigma.length <- dim(param$mu)[1] * (dim(param$mu)[1] + 1)/2 * nt #for each time point - when sigma.time = false
  } 
  if (ncov == 0){
    prop.length <- npf - 1
  } else {
    prop.length <- (ncov + 1) * (npf - 1)  
  }
  
  eta.length <- (nlvc - 1) * nt * npf
  
  
  #survival params:
  
  lambda.length <- npf 
  
  if (nsurvcov == 0){
    delta.length <- 0
  } else {
    delta.length <- (nsurvcov) * (npf)  
  }
  
  num.param <- prop.length + mu.length + rho.length + eta.length + lambda.length + delta.length #total number of parameters
  
  # Index fuctions 
  index.prop <- 1:(npf-1) 
  
  index.mu <- function(cls,t,param){
    if (param$mu.time == TRUE){
      nlvc <- model$nlvc
      t <- 1
    } else {
      nlvc <- model$nlvc
      t <- t
    }
    t <- t 
    cls <- cls
    tt <- 1:P[1]
    cls.effect <- P[1] * (cls - 1)
    time.effect <- P[1] * nlvc * (t-1)
    value <- tt + cls.effect + time.effect
    return(value) 
  }
  index.sigma <- function(cls,t){
    t <- t 
    cls <- cls
    tt <- 1:(P[1]*P[1])
    cls.effect <- P[1] * P[1] * (cls - 1)
    time.effect <- P[1] * P[1] * nlvc * (t-1)
    value <- tt + cls.effect + time.effect
    return(value)
  }
  index.rho <- function(p,cls,t){
    t <- t
    p <- p
    cls <- cls
    res.effect <- 1:(nrs[p]-1)
    if (p == 1){
      item.effect <- 0
    } else {
      item.effect <- numeric(P[2])
      for (item in 1:(p-1)){
        item.effect[item] <- nrs[item]-1
      }
    }
    cls.effect <- sum(nrs - 1) * (cls - 1)
    time.effect <- sum(nrs - 1)*nlvc*(t-1) 
    value <- res.effect + sum(item.effect) + cls.effect + time.effect
    return(value)
  }
  index.eta <- function(t,pf){
    t <- t 
    pf <- pf
    cls.effect <- 1:(nlvc - 1) 
    time.effect <- (nlvc - 1) * (t - 1)
    pf.effect <- (nlvc - 1) * nt * (pf - 1)
    value <- cls.effect + pf.effect + time.effect
    return(value)
  }
  
  index.beta <- function(pf){
    pf <- pf
    tt <- 1:(ncov + 1) 
    pf.effect <- (ncov + 1) * (pf - 1)
    value <- tt + pf.effect
    return(value)  
  } 
  
  index.delta <- function(pf){
    pf <- pf
    tt <- 1:(nsurvcov) 
    pf.effect <- (nsurvcov) * (pf - 1)
    value <- tt + pf.effect
    return(value)  
  } 
  index.lambda <- function(npf){
    value <- npf
    return(value)
  }
  
  param.invert <- function(param, model){
    # Unpack needed variables from the model object
    nrs <- model$nrs
    nlvc <- model$nlvc
    nt <- model$nt
    P <- model$P
    npf <- model$npf
    ncov <- if(is.null(model$ncov)) 0 else model$ncov
    nsurvcov <- if(is.null(model$nsurvcov)) 0 else model$nsurvcov
    
    index.prop <- 1:(npf-1)
    if (model$ncov > 0){
      index.beta <- function(pf){
        pf <- pf
        tt <- 1:(ncov + 1) 
        pf.effect <- (ncov + 1) * (pf - 1)
        value <- tt + pf.effect
        return(value)  
      }
      #surv params:
      index.lambda <- function(npf){
        value <- npf
        return(value)
      }
      
      index.delta <- function(pf){
        pf <- pf
        tt <- 1:(nsurvcov) 
        pf.effect <- (nsurvcov) * (pf - 1)
        value <- tt + pf.effect
        return(value)  
      } 
    } 
    param <- param
    mean <- param$mu
    sigma <- param$sigma 
    if (param$rho.time == TRUE){
      rho.length <- sum(nrs - 1) * nlvc
    } else { 
      rho.length <- sum(nrs - 1) * nt * nlvc
    } 
    if (param$mu.time == TRUE){
      mu.length <- dim(param$mu)[1]*nlvc
    } else { 
      mu.length <- dim(param$mu)[1]*nlvc * nt
    } 
    if (param$sigma.time == TRUE){
      sigma.length <- dim(param$mu)[1] * (dim(param$mu)[1] + 1)/2
    } else { 
      sigma.length <- dim(param$mu)[1] * (dim(param$mu)[1] + 1)/2 * nt
    } 
    if (is.null(param$beta) == TRUE){
      prop.length <- npf - 1
    } else {
      prop.length <- (ncov + 1) * (npf - 1) 
    }
    eta.length <- (nlvc - 1) * nt * npf
    
    num.param <- prop.length + eta.length + mu.length + rho.length + lambda.length + delta.length
    theta <- rep(NA, num.param)
    if (is.null(param$beta) == TRUE){
      theta[index.prop] <- param$prop[2:npf]
    } else {
      for (pf in 2:npf){
        theta[index.beta(pf - 1)] <- param$beta[,pf]
      }
    }
    for (pf in 1:npf){
      for (t in 1:nt){
        theta[prop.length + index.eta(t,pf)] <- param$eta[1:(nlvc-1),t,pf] 
      } 
    }
    if (param$mu.time == FALSE){
      for (t in 1:nt){
        for (p in 1:P[1]){
          for (cls in 1:nlvc){
            theta[prop.length + eta.length + index.mu(cls,t,param)] <- param$mu[,cls,t]
          } 
        }
      } 
    } else {
      for (p in 1:P[1]){
        for (cls in 1:nlvc){
          theta[prop.length + eta.length + index.mu(cls,1,param)] <- param$mu[,cls,1]
        }   
      }
    }
    if (param$rho.time == FALSE){
      for (t in 1:nt){
        for (p in 1:P[2]){
          for (cls in 1:nlvc){
            theta[prop.length + eta.length + mu.length + index.rho(p,cls,t)] <- param$rho[p,1:(nrs[p]-1),cls,t]  
          } 
        }
      } 
    } else {
      for (p in 1:P[2]){
        for (cls in 1:nlvc){
          theta[prop.length + eta.length + mu.length + index.rho(p,cls,1)] <- param$rho[p,1:(nrs[p]-1),cls,1]  
        } 
      }
    }
    for (pf in 1:npf){
      theta[prop.length + eta.length + mu.length + rho.length + index.lambda(pf)] <- param$lambda0[pf]
    }
    if(nsurvcov > 0){
      for (pf in 1:npf){
        theta[prop.length + eta.length + mu.length + rho.length + lambda.length+ index.delta(pf)] <- param$delta[,pf]
      }
    }
    return(theta)
  }
  new.param <- param #make a copy
  output <- list()
  
  if (ncov == 0){ #update proportions
    prop <- matrix(param$prop, N, npf, byrow = TRUE)
  } else {
    xb <- exp(X %*% param$beta) 
    prop <- xb / apply(xb, 1, sum)
  }
  
  ## E-step ##
  
  # categorical probs
  rho.p <- array(1,c(N,P[2],nlvc,nt)) #intialize rho probs
  for (t in 1:nt){ #each time point
    for (cls in 1:nlvc){ #each class
      for (p in 1:P[2]){ #each variable in length of categorical probs
        for (k in 1:nrs[p]){
          id <- which(Y[,p,t,2] == k) #identify values
          rho.p[id,p,cls,t] <- param$rho[p,k,cls,t]  #use prior probabilities
        }
      }
    }
  } 
  rho.prod <- apply(rho.p, c(1,3,4), prod) #collapses p dimension (joint prob of all cat vars given [,class,time])
  
  #continuous variables
  norm.prod <- array(1,c(N,nlvc,nt))
  for (t in 1:nt){
    for (cls in 1:nlvc){
      if (P[1] == 1){
        id <- which(is.na(Y[,1,t,1]) == FALSE)
        norm.prod[id,cls,t] <- dnorm(Y[id,1,t,1], mean = param$mu[1,cls,t], sd = param$sigma[1,1,cls,t])
      } else { 
        norm.prod[,cls,t] <- a <- apply(Y[,1:P[1],t,1], 1, norm.density2, mean = param$mu[,cls,t], sigma = param$sigma[,,cls,t])
      } 
    }
  }   
  q<- param$q
  surv.prob <- array(1,c(N,npf))
  
  if (nsurvcov == 0){
    for (pf in 1:npf){
      baseline.hazard <- param$lambda0[pf]
      hazard <- (q*(baseline.hazard)^q)*(Y[, 1,1, 3])^(q-1)
      hazard_E <- hazard^(Y[, 2,1, 3])
      surv_p <- exp(-(baseline.hazard * Y[, 1,1, 3])^q)
      surv.prob[,pf] <- hazard_E*surv_p
    }
  }else{
    for (pf in 1:npf){
      baseline.hazard <- param$lambda0[pf]
      delta_u <- param$delta[,pf]
      lin.pred <- as.matrix(W) %*% delta_u   
      hazard <- (q*(baseline.hazard * exp(lin.pred) )^q)*(Y[, 1,1, 3])^(q-1)
      hazard_E <- hazard^(Y[, 2,1, 3])
      surv_p <- exp(-(baseline.hazard * Y[, 1,1, 3]*exp(lin.pred))^q)
      surv.prob[,pf] <- hazard_E*surv_p
    }
  }
  # Forward probability # = alpha
  npat <- nlvc**nt #number of possible combinations of latent variable profiles
  pat.mat <- matrix(0,npat,nt) # matrix of all possible combos
  for (t in 1:nt){
    pat.mat[,t] <- rep(1:nlvc, each = nlvc^(nt - t))
  } 
  
  alpha <- array(0, c(N, nlvc, nt, npf)) 
  
  #for time point one: eta*norm*rho
  for (pf in 1:npf){
    for (cls in 1:nlvc){
      eta.prod <- param$eta[cls,1,pf]
      res.prod <- norm.prod[,cls,1] * rho.prod[,cls,1]
      alpha[,cls,1,pf] <- eta.prod * res.prod
    } 
  }
  #for time points 2 - nt
  for (t in 2:nt){
    tmp <- apply(alpha[,,t-1,], c(1,3), sum) #sum over past time points
    for (pf in 1:npf){
      for (cls in 1:nlvc){
        eta.prod <- param$eta[cls,t,pf]  #eta is prob of class at certain time given profile
        res.prod <- norm.prod[,cls,t] * rho.prod[,cls,t]
        alpha[,cls,t,pf] <- tmp[,pf] * eta.prod * res.prod #eta*norm*rho * sum(alpha past time points)
      }
    }
  }
  num <- matrix(0, N, npf)
  for (pf in 1:npf){
    num[,pf] <- surv.prob[,pf] * prop[,pf] * apply(alpha[,,nt,pf], 1, sum) #surv*gamma * sum over each class for each time point
  }
  obslik <- apply(num, 1, sum) #sum over all profiles #use this in denominator 
  loglik <- sum(log(obslik))
  #post.pf <- num / obslik
  
  # Backward probability #
  lambda <- array(1,c(N, npf, nt)) #start with all=1 so that it leaves time=T as 1
  for (t in (nt-1):1){ 
    for (pf in 1:npf){ 
      lambda.tmp <- array(1,c(N,nlvc))
      for (cls in 1:nlvc){
        eta.prod <- param$eta[cls,t+1,pf]  #eta is prob of class at certain time given profile
        res.prod <- norm.prod[,cls,t+1] * rho.prod[,cls,t+1]
        lambda.tmp[,cls] <- lambda[,pf,t+1] * res.prod * eta.prod 
      }
      lambda[,pf,t] <- apply(lambda.tmp, 1, sum) #sum over all classes
    }
  }
  numer <- array(0,c(N,nlvc,nt,npf))
  for (t in 1:nt){
    for (pf in 1:npf){
      for (cls in 1:nlvc){
        numer[,cls,t,pf] <- surv.prob[,pf]*prop[,pf] * alpha[,cls,t,pf] * lambda[,pf,t] #surv*gamma*alhpa*lambda
      }
    }
  }
  
  #obslik from before
  theta.pf.cls.t <- numer / obslik #probability of latent class membership ct at a single time point t
  
  theta.cls.t <- apply(theta.pf.cls.t, c(1,2,3), sum)  #marginal prob of being in class at time t
  theta.cls <- apply(theta.cls.t, c(1,2), sum)  #marginal prob of being in class
  theta.pf <- matrix(0, N, npf) #marginal prob of being in profile
  for (pf in 1:npf){
    theta.pf[,pf] <- apply(theta.pf.cls.t[,,nt,pf], 1, sum)
  }
  
  rm(numer, alpha, lambda)
  
  ## Score function ##
  score <- rep(NA, prop.length + eta.length + mu.length + rho.length + lambda.length + delta.length)
  if (ncov == 0){
    prop.element <- rep(NA, npf)  
    for (pf in 1:npf){
      prop.element[pf] <- sum(theta.pf[,pf]) / param$prop[pf] #sum theta_u / gamma_u
    }
    const <- cbind(diag(1,npf-1),rep(-1,npf-1))    
    score[1:(npf - 1)] <- const %*% prop.element
  } else { #when there are covariates
    beta.element <- array(0,c(ncov+1, npf)) 
    for (p in 1:(ncov + 1)){
      for (pf in 1:npf){
        beta.element[p,pf] <- sum( X[,p]*(theta.pf[,pf] - prop[,pf])) #sum x_ip(theta_u - gamma_u)
      } 
    }  
    for (pf in 2:npf){ 
      score[index.beta(pf - 1)] <- beta.element[,pf] #do we impose constraints ? 
    }  
  } 
  eta.element <- array(NA,c(nlvc,nt,npf))
  for (pf in 1:npf){
    for (t in 1:nt){
      for (cls in 1:nlvc){
        eta.element[cls,t,pf] <- sum(theta.pf.cls.t[,cls,t,pf]) / param$eta[cls,t,pf] #sum theta_u,ct / eta
      }
    }
  }  
  for (t in 1:nt){ #constraints to reduce dimensionality
    constr <- cbind(diag(1,nlvc-1),rep(-1,nlvc-1))
    for (pf in 1:npf){
      score[prop.length + index.eta(t,pf)] <- constr %*% matrix(eta.element[,t,pf], nlvc, 1)
    }
  }
  mu.element <- array(0, c(P[1], nlvc, nt))
  Y.imp <- Y
  if (param$mu.time == FALSE){
    for (t in 1:nt){
      obs <- which(apply(is.na(Y[,,t,1]), 1, sum) != P[1])
      for (cls in 1:nlvc){
        if (P[1] == 1){ 
          id <- which(is.na(Y[,1,t,1])) 
          Y.imp[id,1,t,1] <- param$mu[1,cls,t]
        } else {
          Y.imp[,1:P[1],t,1] <- t(apply(Y[,1:P[1],t,1], 1, Emis, mu = param$mu[,cls,t], sigma= param$sigma[,,cls,t]))
        }  
        for (p in 1:P[1]){
          tmp <- (Y.imp[obs,p,t,1] - param$mu[p,cls,t]) / param$sigma[p,p,cls,t]  
          mu.element[p,cls,t] <- sum(theta.cls.t[obs,cls,t] * tmp)
        }
        score[prop.length + eta.length + index.mu(cls,t,param)] <- mu.element[,cls,t]
      }
    }  
  } else {
    for (t in 1:nt){
      obs <- which(apply(is.na(Y[,,t,1]), 1, sum) != P[1])
      for (cls in 1:nlvc){
        if (P[1] == 1){ 
          id <- which(is.na(Y[,1,t,1])) 
          Y.imp[id,1,t,1] <- param$mu[1,cls,t]
        } else {
          Y.imp[,1:P[1],t,1] <- t(apply(Y[,1:P[1],t,1], 1, Emis, mu = param$mu[,cls,t], sigma= param$sigma[,,cls,t]))
        }
        for (p in 1:P[1]){
          tmp <- (Y.imp[obs,p,t,1] - param$mu[p,cls,t]) / param$sigma[p,p,cls,t]  
          mu.element[p,cls,t] <- sum(theta.cls.t[obs,cls,t] * tmp)
        }
      }
    }  #this part is what changes when mu constraint=true
    for (t in 1:nt){
      obs <- which(apply(is.na(Y[,,t,1]), 1, sum) != P[1])
      for (cls in 1:nlvc){
        if (P[1] > 1){ 
          score[prop.length + eta.length + index.mu(cls,t,param)] <- apply(mu.element[,cls,], 1, sum) 
        } else { # mu.element[,cls,] is a matrix where rows are variable and columns are time for each class
          # then it sums over each row so output is a sum of all the times for each variable
          score[prop.length + eta.length + index.mu(cls,t,param)] <- sum(mu.element[1,cls,])
        }  
      }
    }  
  }
  rm(tmp)   
  rho.element <- array(0, c(P[2], max(nrs), nlvc, nt))
  for (t in 1:nt){
    for (p in 1:(P[2])){
      for (k in 1:nrs[p]){        
        id1 <- is.na(Y[,p,t,2]) == FALSE
        id2 <- Y[,p,t,2] == k
        obs <- id1 & id2 
        for (cls in 1:nlvc){
          rho.element[p,k,cls,t] <- sum(theta.cls.t[obs,cls,t]) / param$rho[p,k,cls,t]   #sum theta_c_t * I(Zipt=k)/rho
        } 
      }
    }
  } 
  if (param$rho.time == TRUE){
    rho.element <- apply(rho.element, c(1,2,3), sum)
    for (cls in 1:nlvc){
      for (p in 1:P[2]){
        conmat <- cbind(diag(1,nrs[p]-1),rep(-1,nrs[p]-1))
        score[prop.length + eta.length + mu.length + index.rho(p,cls,1)] <- conmat %*% matrix(rho.element[p,1:nrs[p],cls], nrs[p], 1)
      }
    } 
  } else {
    for (t in 1:nt){
      for (cls in 1:nlvc){
        for (p in 1:P[2]){
          conmat <- cbind(diag(1,nrs[p]-1),rep(-1,nrs[p]-1))
          score[prop.length + eta.length + mu.length + index.rho(p,cls,t)] <- conmat %*% matrix(rho.element[p,1:nrs[p],cls,t], nrs[p], 1)
        }
      }
    } 
  }
  #surv elements: 
  
  #define shorthand for easier notation:
  E_i  <- Y[,2,1,3] 
  D_i <- Y[,1,1,3]
  # Exponential 
  q<- param$q
  
  if (nsurvcov == 0){
    lambda.element <- rep(NA, npf)  
    for (pf in 1:npf){
      lambda.element[pf] <- (sum(theta.pf[,pf]*E_i*q) / param$lambda0[pf]) - (sum(theta.pf[,pf]*q*(param$lambda0[pf])^(q-1)*(D_i)^q))
      score[prop.length + eta.length + mu.length + rho.length + index.lambda(pf)] <- lambda.element[pf]
    }
  } else {
    lambda.element <- rep(NA, npf)  
    for (pf in 1:npf){
      exp_xdelta <- exp(W %*% param$delta[,pf])
      lambda.element[pf] <- (sum(theta.pf[,pf]*E_i*q) / param$lambda0[pf]) - (sum(theta.pf[,pf]*q*(param$lambda0[pf])^(q-1)*(D_i*exp_xdelta)^q))  
      score[prop.length + eta.length + mu.length + rho.length + index.lambda(pf)] <- lambda.element[pf]
    }
    
    # delta.element <- matrix(NA, npf, ncol(X) - 1)
    # for (pf in 1:npf){
    #   exp_xdelta <- exp(W %*% param$delta[pf])
    #   delta.element[pf] <- colSums(theta.pf[,pf]*(E_i * W*q - (param$lambda0[pf] * D_i)^q * (exp(W %*% param$delta[pf]*q)) * W*q))
    #   score[prop.length + eta.length + mu.length + lambda.length + rho.length + index.delta(pf)] <- delta.element[pf]
    # }
    q<- param$q
    delta.element <- matrix(NA, npf, ncol(W)) 
    for (pf in 1:npf){
      for (s in 1:ncol(W)){
        exp_xdelta <- exp(W %*% param$delta[,pf])
        delta.element[pf,s] <- sum( theta.pf[,pf]*q*(E_i*W[,s] - (param$lambda0[pf]*D_i)^q * (exp(q*W%*%param$delta[,pf]))*W[,s]) )
      }
      score[prop.length + eta.length + mu.length + lambda.length + rho.length + index.delta(pf)] <- delta.element[pf,]
    }
  }
  
  ## M-step ##
  if (ncov == 0){ 
    new.param$prop <- apply(theta.pf, 2, mean) 
    output$singular <- FALSE
  } else{
    beta.beta.mat <- array(0, c((ncov+1),(ncov+1),npf,npf))
    for (q in 1:(ncov+1)){
      for (s in 1:(ncov+1)){
        for (pf1 in 1:npf){
          for (pf2 in 1:npf){
            if (pf1 == pf2){
              beta.beta.mat[q,s,pf1,pf2] <- sum( X[,s]*X[,q]*( theta.pf[,pf1]*(1 - theta.pf[,pf2]) - prop[,pf1]*(1 - prop[,pf2]) ) )
            } else {
              beta.beta.mat[q,s,pf1,pf2] <- sum( -X[,s]*X[,q]*( theta.pf[,pf1]*theta.pf[,pf2] - prop[,pf1]*prop[,pf2] ) )
            }
          }     
        }
      }  
    }
    beta.beta <- matrix(0,prop.length,prop.length)
    for (pf1 in 2:npf){
      for (pf2 in 2:npf){
        beta.beta[index.beta(pf1 - 1),index.beta(pf2 - 1)] <- beta.beta.mat[,,pf1,pf2]
      }
    }
    thetas <- param.invert(param,model)[1:prop.length] 
    singular.test <- singularity(-beta.beta)
    if (singular.test == FALSE){ 
      cat('NR success!!')
      up.thetas <- thetas - solve(beta.beta) %*% score[1:prop.length]
      up.beta <- beta.convert(up.thetas) 
      new.param$beta <- up.beta
      new.param$beta.hessian <- beta.beta
      xb <- exp(X %*% up.beta)
      xb <- xb / apply(xb, 1, sum)
      new.param$prop <- apply(xb, 2, mean)
      output$singular <- singular.test
    } else {
      cat('NR failed...')
      new.param <- param
      new.param$beta.hessian <- beta.beta
      output$singular <- singular.test
    }
  }
  for (t in 1:nt){
    for (pf in 1:npf){
      for (cls in 1:nlvc){
        new.param$eta[cls,t,pf] <- sum(theta.pf.cls.t[,cls,t,pf]) / sum(theta.pf[,pf]) #sum theta_u_ct / sum theta_u
      }
    }
  }
  new.param$rho <- array(0,c(P[2], max(nrs), nlvc, nt))
  tmp.rho.numo <- array(NA,c(P[2], max(nrs), nlvc, nt)) 
  for (t in 1:nt){
    for (p in 1:P[2]){
      for (k in 1:nrs[p]){
        obs <- which(Y[,p,t,2] == k)
        mis <- which(is.na(Y[,p,t,2]) == TRUE) 
        for (cls in 1:nlvc){ #sum observed (theta_ct * I(zipt=k)) + sum missing (theta_ct rho (m))
          tmp.rho.numo[p,k,cls,t] <- sum(theta.cls.t[obs,cls,t], theta.cls.t[mis,cls,t]*param$rho[p,k,cls,t])
        }
      }
    }
  }
  for (cls in 1:nlvc){
    for (p in 1:P[2]){
      for (k in 1:nrs[p]){
        new.param$rho[p,k,cls,] <- sum(tmp.rho.numo[p,k,cls,]) / sum(theta.cls[,cls]) #sum of sum over time whih is theta.cls
      }
    }
  }
  if (param$mu.time == FALSE){ 
    for (t in 1:nt){
      for (cls in 1:nlvc){
        if (P[1] == 1){ 
          id <- which(is.na(Y[,1,t,1])) 
          Y.imp[id,1,t,1] <- param$mu[1,cls,t]
        } else {
          Y.imp[,1:P[1],t,1] <- t(apply(Y[,1:P[1],t,1], 1, Emis, mu = param$mu[,cls,t], sigma = param$sigma[,,cls,t]))
        } 
        for (p in 1:P[1]){
          obs <- which(is.na(Y.imp[,p,t,1]) == FALSE) 
          new.param$mu[p,cls,t] <- sum(theta.cls.t[obs,cls,t]*Y.imp[obs,p,t,1]) / sum(theta.cls.t[obs,cls,t])
        }  
      }
    }
  } else {
    ## M step for mu and sigma should be fixed -> Y.imp should be fixed!
    tmp.mu.numo <- array(NA,c(P[1], nlvc, nt))
    tmp.denomo <- array(NA,c(nlvc, nt))
    for (t in 1:nt){
      obs <- which(apply(is.na(Y[,,t,1]), 1, sum) != P[1])
      for (cls in 1:nlvc){
        if (P[1] == 1){ 
          id <- which(is.na(Y[,1,t,1])) 
          Y.imp[id,1,t,1] <- param$mu[1,cls,t]
        } else {
          Y.imp[,1:P[1],t,1] <- t(apply(Y[,1:P[1],t,1], 1, Emis, mu = param$mu[,cls,t], sigma = param$sigma[,,cls,t]))
        }  
        for (p in 1:P[1]){
          # obs <- which(is.na(Y.imp[,p,t,1]) == FALSE) 
          tmp.mu.numo[p,cls,t] <- sum(theta.cls.t[obs,cls,t]*Y.imp[obs,p,t,1])
        }  
      }
    }
    for (t in 1:nt){
      obs <- which(apply(is.na(Y[,,t,1]), 1, sum) != P[1])
      for (cls in 1:nlvc){
        tmp.denomo[cls,t] <- sum(theta.cls.t[obs,cls,t])
      }
    }
    for (cls in 1:nlvc){
      for (p in 1:P[1]){
        new.param$mu[p,cls,] <- sum(tmp.mu.numo[p,cls,]) / sum(tmp.denomo[cls,])
      }
    }
  }
  
  # Vmis(y, sigma, index1, index2) #
  tmpcov <- array(0,c(N,P[1],P[1],nlvc,nt))
  for (t in 1:nt){  
    for (cls in 1:nlvc){
      for (p in 1:P[1]){
        for (q in 1:P[1]){
          mis <- which(is.na(Y[,p,t,1]) & is.na(Y[,q,t,1]))
          if (length(mis) > 1){
            if (P[1] > 1){
              tmpcov[mis,p,q,cls,t] <- apply(Y[mis,1:P[1],t,1], 1, Vmis, sigma = param$sigma[1:P[1],1:P[1],cls,t], index1 = p, index2 = q)
            } else {
              cat('?!?!?!?!','\n') 
            }
          } else if (length(mis) == 1){
            tmpcov[mis,p,q,cls,t] <- Vmis(y = Y[mis,1:P[1],t,1], sigma = param$sigma[1:P[1],1:P[1],cls,t], index1 = p, index2 = q)
          }           
        } 
      }
    }
  }
  tmp <- array(0,c(N,P[1],P[1]))
  if (param$sigma.time == FALSE){
    for (t in 1:nt){  
      for (cls in 1:nlvc){
        Y.imp[,1:P[1],t,1] <- t(apply(Y[,1:P[1],t,1], 1, Emis, mu = param$mu[,cls,t], sigma= param$sigma[,,cls,t]))
        yy <- Y.imp[,1:P[1],t,1] - matrix(new.param$mu[,cls,t], N, P[1], byrow = TRUE)
        for (p in 1:P[1]){
          for (q in 1:P[1]){
            obs <- which(is.na(yy[,p]) == FALSE & is.na(yy[,q]) == FALSE)
            tmp[obs,p,q] <- yy[obs,p] * yy[obs,q] * theta.cls.t[obs,cls,t]
          }
        } 
        for (p in 1:P[1]){
          for (q in 1:P[1]){
            obs <- which(is.na(yy[,p]) == FALSE & is.na(yy[,q]) == FALSE)
            mis <- which(is.na(Y[,p,t,1]) & is.na(Y[,q,t,1]))
            new.param$sigma[p,q,cls,t] <- sum(tmp[obs,p,q], tmpcov[mis,p,q,cls,t]*theta.cls.t[mis,cls,t]) / sum(theta.cls.t[obs,cls,t])
          } #when constraint = false no double sum
        } 
      }
    }
    rm(tmp,yy,tmpcov)
  } else {
    sigma.numo <- array(0, c(P[1], P[1], nlvc, nt))
    tmp.denomo <- array(NA,c(nlvc, nt))
    for (t in 1:nt){  
      for (cls in 1:nlvc){
        Y.imp[,1:P[1],t,1] <- t(apply(Y[,1:P[1],t,1], 1, Emis, mu = param$mu[,cls,t], sigma= param$sigma[,,cls,t]))
        yy <- Y.imp[,1:P[1],t,1] - matrix(new.param$mu[,cls,t], N, P[1], byrow = TRUE)
        for (p in 1:P[1]){
          for (q in 1:P[1]){
            obs <- which(is.na(yy[,p]) == FALSE & is.na(yy[,q]) == FALSE)
            tmp[obs,p,q] <- yy[obs,p] * yy[obs,q] * theta.cls.t[obs,cls,t]
          }
        } 
        for (p in 1:P[1]){
          for (q in 1:P[1]){
            obs <- which(is.na(yy[,p]) == FALSE & is.na(yy[,q]) == FALSE)
            mis <- which(is.na(Y[,p,t,1]) & is.na(Y[,q,t,1]))
            sigma.numo[p,q,cls,t] <- sum(tmp[obs,p,q], tmpcov[mis,p,q,cls,t]*theta.cls.t[mis,cls,t])
          }#num = sum sum theta_ict{(Y_ipt - mu p|c)*(Y_iqt - mu q|c) + C_hat}
        }
      }
    }
    for (t in 1:nt){
      obs <- which(apply(is.na(Y[,,t,1]), 1, sum) != P[1])
      for (cls in 1:nlvc){
        tmp.denomo[cls,t] <- sum(theta.cls.t[obs,cls,t]) #sum sum theta_ict
      }
    }
    for (cls in 1:nlvc){
      for (p in 1:P[1]){
        for (q in 1:P[1]){
          new.param$sigma[p,q,cls,] <- sum(sigma.numo[p,q,,]) / sum(tmp.denomo)
        }
      } 
    }
  }
  #surv params:
  score_mat <- matrix(0, 1 + nsurvcov, npf)
  hessian_mat <- array(0, c(1 + nsurvcov, 1 + nsurvcov, npf))
  output$singular.delta <- rep(FALSE, npf)
  
  lamba_delta_mat <- matrix(0, 1 + nsurvcov, npf)
  lambda_delta_old <- matrix(0, 1 + nsurvcov, npf)
  lambda_delta_old[1,] <- param$lambda0
  if(nsurvcov > 0){
    lambda_delta_old[2:(nsurvcov+1),] <- param$delta
    
    # Parameters: 
    # W: Covariate matrix (N x p)
    # D_i: Duration/Time vector
    # E_i: Event indicator
    # theta.pf: Posterior probabilities (N x npf)
    
    # Inside your M-step for (pf in 1:npf) { ... }
    
    for (pf in 1:npf) {
      q <- param$q 
      
      # Reparameterize: optimize psi0 instead of lambda0 directly
      p0 <- log(param$lambda0[pf]) 
      d_pf <- param$delta[, pf] 
      w_theta <- theta.pf[, pf] 
      
      #full exponential hazard term: exp(psi_0 + W %*% delta)
      lambda_i <- exp(p0 + as.numeric(W %*% d_pf))
      term_common <- (lambda_i * D_i)^q 
      
      # --- Score Vector ---
      s_p0 <- sum(w_theta * E_i * q) - sum(w_theta * q * term_common)
      s_delta <- colSums(as.vector(w_theta * q * (E_i - term_common)) * W)
      score_mat[, pf] <- c(s_p0, s_delta)
      
      # --- Hessian Matrix ---
      # The shared term for all partials
      V_i <- as.vector(w_theta * q^2 * term_common)
      
      h_pp <- -sum(V_i)
      h_pd <- -colSums(V_i * W)
      h_dd <- -t(W) %*% (V_i * W) 
      
      # Fill Hessian
      H <- matrix(0, 1 + nsurvcov, 1 + nsurvcov)
      H[1, 1] <- h_pp
      H[1, 2:(nsurvcov+1)] <- h_pd
      H[2:(nsurvcov+1), 1] <- t(h_pd) 
      H[2:(nsurvcov+1), 2:(nsurvcov+1)] <- h_dd
      
      hessian_mat[,,pf] <- H
      
      is_singular <- singularity_new(H)
      output$singular.delta[pf] <- is_singular
      
      if (!is_singular) {
        # Extract the old parameters on the log scale
        old_params <- c(log(lambda_delta_old[1, pf]), lambda_delta_old[2:(nsurvcov+1), pf])
        
        # Newton-Raphson update
        step <- MASS::ginv(H) %*% score_mat[, pf]
        new_params <- old_params - step
        
        # Exponentiate gamma0 back to lambda0 for storage
        lamba_delta_mat[1, pf] <- exp(new_params[1])
        lamba_delta_mat[2:(nsurvcov+1), pf] <- new_params[2:(nsurvcov+1)]
      } else {
        lamba_delta_mat[, pf] <- lambda_delta_old[, pf]
        warning(paste("Profile", pf, "Survival Hessian is singular. Skipping update."))
      }
    }
    
    new.param$lambda0 <- lamba_delta_mat[1,]
    new.param$delta <- matrix(lamba_delta_mat[2:(nsurvcov+1),],
                              nrow = nsurvcov,
                              ncol = npf
    )
  } else{
    for (pf in 1:npf) {
      q <- param$q # Shape parameter (assumed fixed for now)
      # Setup current profile params
      l0 <- param$lambda0[pf] #lambda0
      w_theta <- theta.pf[, pf] # Posterior probabilities for profile pf (N x 1)
      # Note: q is the shape parameter -> treated as fixed
      term_common <- (l0 * D_i)^q # This is [lambda_iu * d_i]^q
      
      # --- Score Vector ---
      s_l0 <- (sum(w_theta * E_i * q) / l0) - sum(w_theta * q * l0^(q-1) * (D_i)^q)
      
      score_mat[, pf] <- s_l0
      
      # --- Hessian Matrix ---
      # Lambda-Lambda
      h_ll <- -(sum(w_theta * E_i * q) / l0^2) - sum(w_theta * q * (q-1) * l0^(q-2) * (D_i)^q)
      
      # Fill Hessian
      H <- matrix(0, 1 + nsurvcov, 1 + nsurvcov)
      H[1, 1] <- h_ll
      
      hessian_mat[,,pf] <- H
      
      #Run singularity test
      is_singular <- singularity_new(H)
      output$singular.delta[pf] <- is_singular
      
      if (!is_singular) {
        # 2. Proceed with standard Newton-Raphson if stable
        step <- MASS::ginv(H) %*% score_mat[, pf]
        lamba_delta_mat[, pf] <- lambda_delta_old[, pf] - step
      } else {
        # If singular, the Hessian isn't invertible - Stay at the old value (no update for this M-step)
        lamba_delta_mat[, pf] <- lambda_delta_old[, pf]
        warning(paste("Profile", pf, "Survival Hessian is singular. Skipping update."))
      }
    }
    new.param$lambda0 <- lamba_delta_mat[1,]
  }
  
  
  output$param <- new.param
  output$loglik <- loglik   
  output$score <- score
  output$theta.pf.cls.t <- theta.pf.cls.t
  output$theta.pf <- theta.pf
  return(output)
}


Surv.MixLCPA.EM.iteration <- function(Y, X, W, param, model){
  ## Variance component of Normal distribution is common for all latent classes
  ## The special case of MixLCPA.EM.iteration
  Y <- Y
  X <- X
  W <- W
  param <- param  
  model <- model
  if (is.null(dim(Y)) == TRUE){
    N <- length(Y) 
    Y <- matrix(Y, N, 1) #turn into correct form 
  } else {
    N <- dim(Y)[1]
  }
  ncov <- model$ncov 
  mean <- param$mu
  nlvc <- model$nlvc #number latent vars
  nt <- model$nt #number time pts
  sigma <- param$sigma 
  P <- model$P 
  npf <- model$npf #number profiles
  nrs <- model$nrs
  eps <- model$eps
  max.iter <- model$max.iter
  rho.length <- model$rho.length
  prop.length <- model$prop.length
  eta.length <- model$eta.length
  sigma.length <- model$sigma.length
  lambda.length <- model$lambda.length
  delta.length <- model$delta.length
  num.param <- model$num.param
  
  
  
  iter <- 1
  dif <- 1
  loglik <- 0
  new.param <- param
  output <- list()
  output$redflag <- FALSE  
  while (dif >= eps & iter != (max.iter + 1)){
    tmp <- Surv.MixLCPA.EM(Y, X, W, param, model)
    if (tmp$singular == TRUE){
      new.param <- param  
      break
    } else {
      new.param <- tmp$param
      new.loglik <- tmp$loglik 
      dif.loglik <- new.loglik - loglik
      #if ((dif.loglik < 0) & (iter > 2)){ ### Jung Edit 
      #  cat('...Loglik decreased...something is wrong', '\n') 
      #  output$redflag <- TRUE
      #  break
      #} else {
      a <- param.invert(param,model)
      b <- param.invert(new.param,model)
      dif <- max(abs(b - a), na.rm = TRUE)
      cat(iter,'th iteration...',new.loglik, dif, '\n') 
      iter <- iter + 1
      param <- new.param 
      loglik <- new.loglik
      # }
    }
  }
  if (ncov > 0){
    output$beta.hessian <- tmp$beta.hessian
  }
  output$singular <- tmp$singular # Need to quit algorithm when Hessian matrix is singular
  output$param <- new.param
  output$loglik <- new.loglik
  output$BIC <- (-2*new.loglik + num.param*log(N))
  output$score <- tmp$score
  output$class_probs <- tmp$theta.pf.cls.t
  output$profile_probs <- tmp$theta.pf
  return(output)
}


MixLCPA.generate.data.surv <- function(N, X = NULL, W, param,model){
  N <- N
  X <- X 
  W <- W
  param <- param
  P <- c(dim(param$mu)[1],dim(param$rho)[1]) 
  nlvc <- dim(param$mu)[2]
  nt <- dim(param$mu)[3]
  npf <- length(param$prop)
  nrs <- apply(param$rho[,,1,1] > 0, 1, sum)
  rho.length <- sum(nrs - 1) * nt * nlvc[2]
  mu.length <- prod(dim(param$mu))
  sigma.length <- prod(dim(param$sigma))
  if (is.null(X) & is.null(param$beta)){ 
    ncov <- 0
  } else {
    ncov <- dim(param$beta)[1] - 1
  } 
  prop.length <- (ncov + 1) * (npf - 1) 
  eta.length <- (nlvc - 1) * nt * npf
  num.param <- prop.length + eta.length + mu.length + rho.length
  if (is.null(X) & (is.null(param$beta) == FALSE)){ 
    X <- matrix(1,N,ncov+1)
    for (q in 2:(ncov+1)){
      X[,q] <- rnorm(N,1,1)  
    }
  }
  if (ncov == 0){
    prop <- matrix(param$prop, N, npf, byrow = TRUE)
  } else {
    prop <- exp(X %*% param$beta) / apply(exp(X %*% param$beta),1,sum)
  }
  eta <- array(0,c(N, nlvc, nt, npf))
  for (t in 1:nt){
    for (pf in 1:npf){
      eta[,,t,pf] <- matrix(param$eta[,t,pf], nrow = N, , ncol = nlvc, byrow = TRUE)  
    }
  }
  
  # Generate profile #
  profile <- rep(0,N)
  if (ncov == 0){
    id <- rmultinom(N, 1, prop[1,])
    profile <- apply(id, 2, which.max)
  } else {
    for (i in 1:N){
      ran <- t(rmultinom(1, 1, prop[i,]))
      profile[i] <- which(ran == 1)
    }
  }
  
  # Generate class #
  class <- array(0, c(N, nt, npf))
  for (pf in 1:npf){
    w.pf <- profile == pf
    if (sum(w.pf) >= 1){ 
      for (t in 1:nt){
        ran <- rmultinom(sum(w.pf), size=1, prob=eta[1,,t,pf])
        class[w.pf, t, pf] <- apply(ran, 2, which.max)
      }
    }
  }
  ## class[id,t]
  class <- apply(class, c(1,2), sum) 
  
  Y1 <- array(0, c(N, P[1], nt))
  for (t in 1:nt){
    for (cls in 1:nlvc){
      tmp <- class[,t] == cls
      if (sum(tmp) != 0){
        tmp.dat <- rmvnorm(n=sum(tmp), param$mu[,cls,t], param$sigma[,,cls,t])
      }
      Y1[tmp,1:P[1],t] <- tmp.dat
    }
  }
  R <- array(0, c(N, P[2], nt))
  for (t in 1:nt){
    for (cls in 1:nlvc){
      tmp <- class[,t] == cls
      if (sum(tmp) > 1){
        Rtmp <- R[tmp,,t]  
        for (p in 1:P[2]){
          ran <- runif(sum(tmp), 0, 1)
          w.cum <- rep(F, sum(tmp))
          for (k in 1:nrs[p]){
            w <- param$rho[p,k,cls,t] >= ran
            if (sum(w) > 0){ 
              Rtmp[w,p] <- k
            }  
            w.cum <- w | w.cum
            ran[w.cum] <- 100
            ran[!w.cum] <- ran[!w.cum] - param$rho[p,k,cls,t]
          }
        }
        R[tmp,,t] <- Rtmp
      }
    }
  }
  
  # Build final Y array: (N, max(P), nt, 3) where slice 1=continuous, 2=categorical, 3=survival info
  maxP <- max(P)
  Y <- array(0, c(N, maxP, nt, 3))
  Y[, 1:P[1], , 1] <- Y1
  Y[, 1:P[2], , 2] <- R
  
  # Survival model
  lambda0 <- param$lambda0  # λ_{0u}
  delta   <- param$delta    # delta_u
  q <- param$q
  
  # profile-specific baseline hazard
  lambda0_u <- lambda0[profile]   # lambda_{0u}
  
  if(!is.null(W)){
    Xeff <- rep(NA, N)
    for (i in 1:N) {
      # Extract the true profile for patient i
      pf_i <- profile[i]
      
      # W[i, ] is a vector of length p. delta[, pf_i] is a vector of length p.
      # sum(a * b) safely computes the dot product (W %*% delta) for this specific patient
      lin_pred <- sum(W[i, ] * delta[, pf_i])
      
      # Exponentiate to get the hazard multiplier
      Xeff[i] <- exp(lin_pred)
    }
  } else {
    Xeff <- 1
  }
  
  # lambda_{iu} = lambda_{0u} exp(W*delta_u)
  lambda_vec <- lambda0_u * Xeff
  
  if(param$q==1){
    # Event times: d_i* ~ Exp(rate = lambda_{iu})
    d_star <- rexp(N, rate = lambda_vec)  
  } else {
    if(!param$q==1){
      # Generate V ~ Exp(1)
      # v <- rexp(N, rate = 1)  
      # Transform to Weibull: d_i* = (v^(1/q)) / lambda_vec
      # bc S(d) = exp(-(lambda_iu * d_i)^q)
      # and S(d) ~ Uni(0,1) => -log(S(d)) ~ Exp(1) => (lambda_iu * d_i)^q ~ Exp(1) = V => d_i = (v^(1/q)) / lambda_iu
      # d_star <- (v^(1/q)) / lambda_vec
      d_star <- rep(0, N)
      for (i in 1:N){
        ## Jung's edit  
        d_star[i] <- rweibull(1, shape = q, scale = 1/lambda_vec[i])
      }
    } else {
      stop("Unsupported survival distribution specified in model$surv_dist. Use 'exponential' or 'weibull'.")
    }
  }
  
  # Censoring times: uniform(0, censoring_max)
  C <- runif(N, 0, param$censoring_max)
  d_obs <- pmin(C, d_star)
  
  # E_i = 0 = censored, 1 = event
  E <- as.integer(d_star <= C) 
  
  # Put survival info into Y[,,,3] - store d_obs and E there in two rows:
  Y[, 1, , 3] <- matrix(d_obs, nrow = N, ncol = nt) #event time
  Y[, 2, , 3] <- matrix(E, nrow = N, ncol = nt) #event indicator
  
  # death_time <- rep(NA_integer_, N)
  # death_time <- ceiling(d_obs)
  # # Mask outcomes after drop out (only if death_time < nt)
  # for (i in 1:N){
  #   if (!is.na(death_time[i]) && death_time[i] < nt){
  #     to_mask <- (death_time[i]+1):nt
  #     Y[i, 1:P[1], to_mask, 1] <- NA
  #     Y[i, 1:P[2], to_mask, 2] <- NA
  #   }
  # }
  
  Surv_info <- list(
    D = d_obs,
    E = E
  )
  
  return(list(
    Y = Y,
    X = X,
    W = W,
    class = class,
    profile = profile,
    Surv_info=Surv_info,
    P = P,
    param = param
  ))
}


#data set up
MixedLCA.data.set.surv <- function(data, time, id, classes, profiles, continuous_variables,
                                   categorical_variables, categories, x_predictors,
                                   x_preddata, tte, surv_predictors, surv_preddata, stopcrit, reps, iters){
  # --- SAFETY CHECK: Ensure perfect sorting so array assignment aligns by ID ---
  data <- data[order(data[[id]], data[[time]]), ]
  surv_data <- surv_data[order(surv_data[[id]]), ]
  
  if(!is.null(x_predictors)) x_preddata <- x_preddata[order(x_preddata[[id]]), ]
  if(!is.null(surv_predictors)) surv_preddata <- surv_preddata[order(surv_preddata[[id]]), ]
  # -----------------------------------------------------------------------------
  model <- list()
  model$P <- c(length(continuous_variables),length(categorical_variables))
  model$nlvc <- as.numeric(classes)
  model$npf <- as.numeric(profiles)
  model$nrs <- categories
  model$eps <- stopcrit
  model$nrep <- reps
  model$max.iter <- iters
  model$ncovt <- 0
  
  N<- length(unique(data[[id]]))
  model$nt<-max(table(data[[id]]))
  
  Y_cont <-data[,c(time,continuous_variables)]
  Y_cat <- data[,c(time,categorical_variables)]
  Y_tte <- surv_data[,tte]
  Y_event <- surv_data[,event]
  
  Y <- array(0, c(N, max(model$P), model$nt, 3))
  
  for (i in 1:model$nt) {
    Y[,1:(model$P[1]), i, 1] <- as.matrix(Y_cont[Y_cont[[time]] == i, continuous_variables])
    Y[,1:(model$P[2]), i, 2] <- as.matrix(Y_cat[Y_cat[[time]] == i, categorical_variables])
    Y[,1, i, 3] <- as.matrix(Y_tte)
    Y[,2, i, 3] <- as.matrix(Y_event)
  }
  
  if(is.null(x_predictors)) { 
    X <- NULL
    model$ncov <- 0
  } else{
    preds <- as.matrix(x_preddata[,x_predictors])
    ones <-  array(1, N)
    X <- cbind(ones,preds)
    model$ncov <- dim(X)[2] - 1
  }
  
  if(is.null(surv_predictors)) { 
    W <- NULL
    model$nsurvcov <- 0
  } else{
    W <- as.matrix(surv_preddata[,surv_predictors])
    model$nsurvcov <- dim(W)[2]
  }
  
  
  model$rho.length <- sum(model$nrs - 1) * model$nlvc 
  model$mu.length <- (model$P[1])*model$nlvc
  model$sigma.length <- (model$P[1]) * ((model$P[1]) + 1)/2 
  model$prop.length <- ifelse(model$ncov == 0, model$npf - 1, (model$ncov + 1) * (model$npf - 1))
  model$eta.length <- (model$nlvc - 1) * model$nt * model$npf
  model$lambda.length <- model$npf 
  model$delta.length <- ifelse(model$nsurvcov == 0, 0, (model$nsurvcov) * (model$npf))
  model$num.param <- model$prop.length + model$eta.length + model$mu.length + model$rho.length + model$lambda.length + model$delta.length
  
  output <- list(Y=Y, X=X, W=W, model=model)
  return(output)
}

MixLCPA.ran.start.surv <- function(Y, model){
  Y <- Y
  N <- dim(Y)[1]
  model <- model
  max.iter <- model$max.iter
  nrep <- model$nrep
  nt <- model$nt
  P <- model$P
  nlvc <- model$nlvc
  npf <- model$npf   
  index.prop <- 1:(npf-1) 
  nrs <- model$nrs
  ncov <- model$ncov
  nsurvcov <- model$nsurvcov
  rep <- 1
  flag <- 0
  inival <- list()
  inival$mu.time <- TRUE
  inival$rho.time <- TRUE
  inival$sigma.time <- TRUE
  inival$mu <- array(1, c(P[1], nlvc, nt))
  inival$sigma <- array(0,c(P[1],P[1],nlvc,nt))
  output <- logliks <- list()
  
  while (rep != (nrep + 1)){
    #set.seed(rep + flag)
    cat(rep,'th random starting value....','\n')
    for (t in 1:nt){
      Ytmp <- na.omit(Y[,1:P[1],t,1])
      kms <- kmeans(Ytmp, nlvc)
      for (cls in 1:nlvc){
        inival$sigma[,,cls,t] <- cov(Ytmp[which(kms$cluster == cls),1:P[1]])
        inival$mu[,cls,t] <- as.vector(rmvnorm(1, kms$centers[cls,], inival$sigma[,,cls,t])) 
      }
    }
    inival$rho <- array(0, c(P[2],max(nrs),nlvc,nt))
    for (p in 1:P[2]){
      for (cls in 1:nlvc){
        tmprho <- runif(nrs[p])
        inival$rho[p,1:nrs[p],cls,1] <- tmprho / sum(tmprho)
      } 
    }
    inival$rho[,,,-1] <- inival$rho[,,,1]
    inival$eta <- array(0,c(nlvc,nt,npf))
    for (t in 1:nt){
      for (pf in 1:npf){
        tmpeta <- runif(nlvc)
        inival$eta[,t,pf] <- tmpeta / sum(tmpeta)
      }
    }
    tmpprop <- runif(npf)
    inival$prop <- tmpprop / sum(tmpprop)
    ncov <- 0
    
    #surv initial vals
    
    # categorical probs
    rho.p <- array(1,c(N,P[2],nlvc,nt)) #intialize rho probs
    for (t in 1:nt){ #each time point
      for (cls in 1:nlvc){ #each class
        for (p in 1:P[2]){ #each variable in length of categorical probs
          for (k in 1:nrs[p]){
            id <- which(Y[,p,t,2] == k) #identify values
            rho.p[id,p,cls,t] <- inival$rho[p,k,cls,t]  #use prior probabilities
          }
        }
      }
    } 
    rho.prod <- apply(rho.p, c(1,3,4), prod) #collapses p dimension (joint prob of all cat vars given [,class,time])
    
    #continuous variables
    norm.prod <- array(1,c(N,nlvc,nt))
    for (t in 1:nt){
      for (cls in 1:nlvc){
        if (P[1] == 1){
          id <- which(is.na(Y[,1,t,1]) == FALSE)
          norm.prod[id,cls,t] <- dnorm(Y[id,1,t,1], mean = inival$mu[1,cls,t], sd = inival$sigma[1,1,cls,t])
        } else { 
          norm.prod[,cls,t] <- a <- apply(Y[,1:P[1],t,1], 1, norm.density2, mean = inival$mu[,cls,t], sigma = inival$sigma[,,cls,t])
        } 
      }
    }   
    
    # Forward probability # = alpha
    npat <- nlvc**nt #number of possible combinations of latent variable profiles
    pat.mat <- matrix(0,npat,nt) # matrix of all possible combos
    for (t in 1:nt){
      pat.mat[,t] <- rep(1:nlvc, each = nlvc^(nt - t))
    } 
    
    alpha <- array(0, c(N, nlvc, nt, npf)) 
    
    #for time point one: eta*norm*rho
    for (pf in 1:npf){
      for (cls in 1:nlvc){
        eta.prod <- inival$eta[cls,1,pf]
        res.prod <- norm.prod[,cls,1] * rho.prod[,cls,1]
        alpha[,cls,1,pf] <- eta.prod * res.prod
      } 
    }
    #for time points 2 - nt
    for (t in 2:nt){
      tmp <- apply(alpha[,,t-1,], c(1,3), sum) #sum over past time points
      for (pf in 1:npf){
        for (cls in 1:nlvc){
          eta.prod <- inival$eta[cls,t,pf]  #eta is prob of class at certain time given profile
          res.prod <- norm.prod[,cls,t] * rho.prod[,cls,t]
          alpha[,cls,t,pf] <- tmp[,pf] * eta.prod * res.prod #eta*norm*rho * sum(alpha past time points)
        }
      }
    }
    num <- matrix(0, N, npf)
    for (pf in 1:npf){
      num[,pf] <- inival$prop[pf] * apply(alpha[,,nt,pf], 1, sum) #gamma * sum over each class for each time point
    }
    obslik <- apply(num, 1, sum) #sum over all profiles #use this in denominator 
    loglik <- sum(log(obslik))
    #post.pf <- num / obslik
    
    # Backward probability #
    lambda <- array(1,c(N, npf, nt)) #start with all=1 so that it leaves time=T as 1
    for (t in (nt-1):1){ 
      for (pf in 1:npf){ 
        lambda.tmp <- array(1,c(N,nlvc))
        for (cls in 1:nlvc){
          eta.prod <- inival$eta[cls,t+1,pf]  #eta is prob of class at certain time given profile
          res.prod <- norm.prod[,cls,t+1] * rho.prod[,cls,t+1]
          lambda.tmp[,cls] <- lambda[,pf,t+1] * res.prod * eta.prod 
        }
        lambda[,pf,t] <- apply(lambda.tmp, 1, sum) #sum over all classes
      }
    }
    numer <- array(0,c(N,nlvc,nt,npf))
    for (t in 1:nt){
      for (pf in 1:npf){
        for (cls in 1:nlvc){
          numer[,cls,t,pf] <- inival$prop[pf] * alpha[,cls,t,pf] * lambda[,pf,t] #gamma*alhpa*lambda
        }
      }
    }
    
    #obslik from before
    theta.pf.cls.t <- numer / obslik #probability of latent class membership ct at a single time point t
    
    theta.cls.t <- apply(theta.pf.cls.t, c(1,2,3), sum)  #marginal prob of being in class at time t
    theta.cls <- apply(theta.cls.t, c(1,2), sum)  #marginal prob of being in class
    theta.pf <- matrix(0, N, npf) #marginal prob of being in profile
    for (pf in 1:npf){
      theta.pf[,pf] <- apply(theta.pf.cls.t[,,nt,pf], 1, sum)
    }
    
    #assign which # column per id is max value of columns to be profile membership:
    profile_assignments <- max.col(theta.pf, ties.method = "first")
    
    E_i  <- Y[,2,1,3] 
    D_i <- Y[,1,1,3]
    starting_profiles <- data.frame( 
      Profile = profile_assignments,
      Event = E_i,
      Time = D_i
    )
    
    
    #calculate empirical hazard (events/time) for each profile
    prof_summary <- starting_profiles %>%
      group_by(Profile) %>%
      summarize(
        events = sum(Event, na.rm = TRUE),
        time = sum(Time, na.rm = TRUE),
        lambda = events / time,
        .groups = "drop"
      )
    
    #nitialize all profiles with a small default hazard to prevent 0s
    inival$lambda0 <- rep(0.001, npf)
    
    # 3. Map the calculated hazards to the correct profiles
    for(i in 1:nrow(prof_summary)) {
      p_id <- prof_summary$Profile[i]
      emp_lambda <- prof_summary$lambda[i]
      
      # Only assign if it's a valid, positive number
      if(!is.na(emp_lambda) && emp_lambda > 0) {
        inival$lambda0[p_id] <- emp_lambda
      }
    }
    
    # #run cox model on profile and get hazard for each profile:
    # cox_model <- coxph(Surv(Time, Event) ~ factor(Profile), data = starting_profiles)
    # # 1. Get the baseline hazard for the reference group (Profile 1)
    # # basehaz returns cumulative hazard; we convert to a rate
    # bh <- survival::basehaz(cox_model, centered = FALSE)
    # lambda_ref <- max(bh$hazard) / max(bh$time)
    # 
    # # 2. Initialize the lambda vector in your inival object
    # inival$lambda0 <- numeric(npf)
    # inival$lambda0[1] <- lambda_ref
    # 
    # # 3. Fill in the rest of the profiles using the model coefficients
    # # coef(cox_model) gives the log-hazard ratios for Profile 2, 3... npf
    # if (npf > 1) {
    #   inival$lambda0[2:npf] <- lambda_ref * exp(coef(cox_model))
    # }
    # 
    # # 4. Handle edge cases (e.g., if a profile has 0 hazard)
    # inival$lambda0[is.na(inival$lambda0) | inival$lambda0 <= 0] <- 0.001
    # 
    inival$q <- 1
    
    # --- ADDED PROTECTION FOR THE INITIALIZATION EM RUN ---
    tmp <- tryCatch({
      Surv.MixLCPA.EM.iteration(Y = Y, X = NULL, W = NULL, param = inival, model)
    }, error = function(e) {
      cat("  -> Random starting value test-run threw an error:", e$message, "\n")
      return(NULL) # Hand back NULL so we can catch the failure safely
    })
    
    # If it failed or threw a redflag, skip and increment the flag to get a new seed step
    if (!is.null(tmp) && tmp$redflag == FALSE) {
      output[[rep]] <- tmp$param
      logliks[[rep]] <- tmp$loglik
      rep <- rep + 1
    } else { 
      cat("  -> Starting value was numerically unstable. Retrying a new random draw...\n")
      flag <- flag + 1 
    }
  }  
  max.num <- which.max(unlist(logliks))[1] 
  param <- output[[max.num]]
  return(param)
}


