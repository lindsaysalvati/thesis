##################
# Inner function #
##################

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
    k <- length(Y.obs) 
    mu <- matrix(mean, P, 1, byrow = TRUE)
    mu.obs <- mu[obs,]
    sigma.obs <- sigma[obs, obs]
    tmp <- exp( - t(Y.obs - mu.obs) %*% ginv(sigma.obs) %*% (Y.obs - mu.obs) / 2)
    if (is.null(dim(sigma.obs)) == TRUE){
      tmp <- (sigma.obs^(-1/2)) * tmp / sqrt((2*pi)^k) 
    } else { 
      if (det(sigma.obs) > 0){
        tmp <- (det(sigma.obs)^(-1/2)) * tmp / sqrt((2*pi)^k)
      } else {
        cat('Caution!! Covariance matrix of is singular','\n')
      } 
    }
  } 
  return(tmp)
}

#####################
# MixLCPA functions #
#####################

#for self-generated data:
MixLCPA.generate.data <- function(N, X = NULL, Xt = NULL, param){
  N <- N
  X <- X 
  Xt <- Xt
  param <- param
  P <- c(dim(param$mu)[1],dim(param$rho)[1]) 
  nlvc <- dim(param$mu)[2]
  nt <- dim(param$mu)[3]
  npf <- length(param$prop)
  nrs <- apply(param$rho[,,1,1] > 0, 1, sum)
  rho.length <- sum(nrs - 1) * nt * nlvc[2]
  mu.length <- prod(dim(param$mu))
  sigma.length <- prod(dim(param$sigma))
  if (is.null(Xt) & is.null(param$alpha)){ 
    ncovt <- 0
  } else {
    ncovt <- dim(param$alpha)[1]
  }
  if (is.null(X) & is.null(param$beta)){ 
    ncov <- 0
  } else {
    ncov <- dim(param$beta)[1] - 1
  } 
  prop.length <- (ncov + 1) * (npf - 1) 
  eta.length <- (ncovt + 1) * (nlvc - 1) * nt * npf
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
  if (ncovt == 0){
    for (t in 1:nt){
      for (pf in 1:npf){
        eta[,,t,pf] <- matrix(param$eta[,t,pf], nrow = N, , ncol = nlvc, byrow = TRUE)  
      }
    }
  } else {
    eta <- array(0,c(N, nlvc, nt, npf))
    for (t in 1:nt){
      for (pf in 1:npf){
        tmp <- exp(Xt[,,t] %*% param$alpha[,,pf]) / apply(exp(Xt[,,t] %*% param$alpha[,,pf]),1,sum)    
        eta[,,t,pf] <- exp(Xt[,,t] %*% param$alpha[,,pf]) / apply(exp(Xt[,,t] %*% param$alpha[,,pf]),1,sum)    
      }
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
        if (ncovt == 0){ 
          ran <- rmultinom(sum(w.pf), size=1, prob=eta[1,,t,pf])
          class[w.pf, t, pf] <- apply(ran, 2, which.max)
        } else {
          id.w.pf <- which(w.pf)
          for (id in id.w.pf){ 
            tt <- t(rmultinom(n=1, size=1, prob=eta[id,,t,pf]))
            class[id, t, pf] <- which(tt == 1)
          }
        }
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
  Y <- array(0, c(N, max(P), nt, 2))
  Y[,1:P[1],,1] <- Y1 
  Y[,1:P[2],,2] <- R 
  output <- list()
  output$Y <- Y
  output$Xt <- Xt
  output$X <- X
  output$class <- class
  output$profile <- profile
  return(output) 
}

MixLCPA.EM <- function(Y, X, Xt, param, model, constraint = NULL){
  Y <- Y
  X <- X
  Xt <- Xt 
  param <- param  
  model <- model
  if (is.null(dim(Y)) == TRUE){
    Y <- matrix(Y,length(Y),1) #turn into correct form 
    N <- length(Y)
  } else {
    N <- dim(Y)[1]
  }
  ncov <- model$ncov 
  ncovt <- model$ncovt 
  mean <- param$mu
  nlvc <- model$nlvc #number latent vars
  nt <- model$nt #number time pts
  sigma <- param$sigma 
  P <- model$P 
  npf <- model$npf #number profiles
  nrs <- model$nrs
  if (is.null(constraint) == TRUE){
    constraint <- list()
    constraint$mu <- array(NA,c(model$P[1], model$nlvc, model$nt))
    constraint$rho <- array(NA,c(model$P[2], max(model$nrs), model$nlvc, model$nt))
    constraint$eta <- array(NA,c(model$nlvc, model$nt, model$npf))
    constraint$prop <- rep(NA, model$npf)
    constraint$beta <- matrix(NA, model$ncov + 1, model$npf)
  } else {
    constraint <- constraint
  }
  
  # conversion fns
  alpha.convert <- function(vector){ 
    alpha <- array(0, c(ncovt+1, ncls, npf))
    for (pf in 1:npf){
      for (cls in 2:ncls){
        alpha[,cls,pf] <- vector[index.alpha(cls-1,pf)]
      }
    }
    return(alpha)
  }
  
  beta.convert <- function(vector){
    vector<- vector
    beta <- matrix(0, nrow=(ncov+1),ncol=npf)
    beta[,-1] <- vector[1:prop.length]
    return(beta)
  }
  
  # calculate score difference - not used in this code.
  mu.score.dff <- function(y, param){
    y <- matrix(y, 1, dim(param$mu)[1])
    obs <- which(is.na(y) == FALSE)
    for (t in 1:nt){
      for (cls in 1:nlvc){
        tmp <- y - matrix(param$mu[,cls,t], 1, P[1], byrow = TRUE)
      }
    }
    return(tmp)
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
  if (ncovt == 0){
    eta.length <- (nlvc - 1) * nt * npf
  } else {
    eta.length <- (ncovt + 1) * (nlvc - 1) * npf
  }  
  num.param <- prop.length + eta.length + mu.length + rho.length #total number of parameters
  
  # Index fuctions 
  index.prop <- 1:(npf-1) 
  index.mu <- function(cls,t){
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
  index.alpha <- function(cls,pf){
    pf <- pf 
    cls <- cls
    tt <- 1:(ncovt + 1) 
    cls.effect <- (ncovt + 1) * (cls - 1)
    pf.effect <- (ncovt + 1) * (nlvc - 1) * (pf - 1)
    value <- tt + cls.effect + pf.effect
    return(value)
  }
  index.beta <- function(pf){
    pf <- pf
    tt <- 1:(ncov + 1) 
    pf.effect <- (ncov + 1) * (pf - 1)
    value <- tt + pf.effect
    return(value)  
  } 
  param.invert <- function(param, constraint = NULL){
    param <- param
    if (is.null(constraint) == TRUE){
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
      prop.length <- (ncov + 1) * (npf - 1) 
      if (is.null(param$alpha) == TRUE){
        eta.length <- (nlvc - 1) * nt * npf
      } else {
        eta.length <- (ncovt + 1) * (nlvc - 1) * nt * npf
      }  
      num.param <- prop.length + eta.length + mu.length + rho.length
      theta <- rep(NA, num.param)
      if (ncov == 0){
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
          for (cls in 1:nlvc){
            theta[prop.length + eta.length + index.mu(cls,t)] <- param$mu[,cls,t]
          }
        } 
      } else {
        for (p in 1:P[1]){
          for (cls in 1:nlvc){
            theta[prop.length + eta.length + index.mu(cls,1)] <- param$mu[,cls,1]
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
    } else {
      constraint <- constraint
      rho.length <- 0
      if (param$rho.time == FALSE){
        for (t in 1:nt){
          for (cls in 1:nlvc){
            for (p in 1:P[2]){
              aa <- sum(is.na(constraint$rho[p,,cls,t]))
              rho.length <- rho.length + aa - 1 
            }
          }
        }
      } else { 
        for (cls in 1:nlvc){
          for (p in 1:P[2]){
            aa <- sum(is.na(constraint$rho[p,,cls,1]))
            if (aa !=0 ){
              rho.length <- rho.length + aa - 1 
            }
          }
        }
      } 
      eta.length <- 0
      for (pf in 1:npf){
        for (t in 1:nt){
          aa <- sum(is.na(constraint$eta[,t,pf]))
          if (aa !=0 ){
            eta.length <- eta.length + aa - 1 
          }   
        }
      }
      if (param$mu.time == TRUE){
        mu.length <- dim(param$mu)[1]*nlvc
      } else { 
        mu.length <- dim(param$mu)[1]*nlvc * nt
      } 
      prop.length <- (ncov + 1) * (npf - 1) 
      num.param <- prop.length + eta.length + mu.length + rho.length
      if (ncov == 0){
        prop.vec <- param$prop[2:npf]
      } else {
        prop.vec <- 0
        for (pf in 2:npf){
          prop.vec <- c(prop.vec, param$beta[,pf])
        }
        prop.vec <- prop.vec[-1]
      }
      eta.vector <- 0
      for (pf in 1:npf){
        for (t in 1:nt){
          id <- is.na(constraint$eta[,t,pf])
          if (sum(id) > 0){
            eta.vector <- c(eta.vector, param$eta[which(id)[-sum(id)],t,pf])
          }
        }
      }
      eta.vector <- eta.vector[-1]
      if (param$mu.time == FALSE){
        mu.vector <- as.vector(param$mu)
      } else {
        mu.vector <- as.vector(param$mu[,,1])
      }
      rho.vector <- 0
      if (param$rho.time == FALSE){
        for (t in 1:nt){
          for (cls in 1:nlvc){
            for (p in 1:P[2]){
              id <- is.na(constraint$rho[p,1:nrs[p],cls,t])
              if (sum(id) > 0){
                rho.vector <- c(rho.vector, param$rho[p,which(id)[-sum(id)],cls,t])
              }
            } 
          }
        } 
      } else {
        for (cls in 1:nlvc){
          for (p in 1:P[2]){
            id <- is.na(constraint$rho[p,1:nrs[p],cls,1])
            if (sum(id) > 0){
              rho.vector <- c(rho.vector, param$rho[p,which(id)[-sum(id)],cls,1])
            }
          } 
        }
      }
      rho.vector <- rho.vector[-1]
      theta <- c(prop.vec, eta.vector, mu.vector, rho.vector)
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
        norm.prod[,cls,t] <- apply(Y[,1:P[1],t,1], 1, norm.density2, mean = param$mu[,cls,t], sigma = param$sigma[,,cls,t])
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
    num[,pf] <- prop[,pf] * apply(alpha[,,nt,pf], 1, sum) #gamma * sum over each class for each time point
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
        numer[,cls,t,pf] <- prop[,pf] * alpha[,cls,t,pf] * lambda[,pf,t] #gamma*alhpa*lambda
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
  score <- rep(NA, prop.length + eta.length + mu.length + rho.length)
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
        score[prop.length + eta.length + index.mu(cls,t)] <- mu.element[,cls,t]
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
          score[prop.length + eta.length + index.mu(cls,t)] <- apply(mu.element[,cls,], 1, sum) 
        } else { # mu.element[,cls,] is a matrix where rows are variable and columns are time for each class
          # then it sums over each row so output is a sum of all the times for each variable
          score[prop.length + eta.length + index.mu(cls,t)] <- sum(mu.element[1,cls,])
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
  
  ## M-step ##
  if (ncov == 0){ 
    new.param$prop <- apply(theta.pf, 2, mean) #notes mean theta_u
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
    thetas <- param.invert(param)[1:prop.length] 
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
      output$loglik <- loglik   
      new.param$beta <- param$beta
      new.param$beta.hessian <- beta.beta
      output$singular <- singular.test
    }
  }
  for (t in 1:nt){
    for (pf in 1:npf){
      free <- which(is.na(constraint$eta[,t,pf]))
      const <- sum(constraint$eta[-free,t,pf])
      if (length(free) == 0){ # all elements are constrainted
        new.param$eta[,t,pf] <- constraint$eta[,t,pf]
      } else {
        for (cls in 1:nlvc){
          if (is.na(constraint$eta[cls,t,pf])){
            new.param$eta[cls,t,pf] <- (1 - const)*sum(theta.pf.cls.t[,cls,t,pf]) / sum(theta.pf.cls.t[,free,t,pf]) #sum theta_u_ct / sum theta_u
          } else {
            new.param$eta[cls,t,pf] <- constraint$eta[cls,t,pf]
          }
        }
      }
    }
  }
  new.param$rho <- array(0,c(P[2], max(nrs), nlvc, nt))
  tmp.rho.numo <- array(0,c(P[2], max(nrs), nlvc, nt)) 
  if (param$rho.time == TRUE){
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
    for (p in 1:P[2]){
      for (cls in 1:nlvc){ #sum observed (theta_ct * I(zipt=k)) + sum missing (theta_ct rho (m))
        free <- which(is.na(constraint$rho[p,,cls,1])) # index of free parameters
        if (length(free) == 0){ # all elements are constrainted
          new.param$rho[p,,cls,] <- constraint$rho[p,,cls,1]
        } else {       
          const <- sum(constraint$rho[p,-free,cls,1])
          for (k in free){
            new.param$rho[p,k,cls,] <- (1 - const)*sum(tmp.rho.numo[p,k,cls,]) / sum(theta.cls.t[,cls,]) #sum of sum over time whih is theta.cls
          } 
          for (k in (1:nrs[p])[-free]){
            new.param$rho[p,k,cls,] <- constraint$rho[p,k,cls,1]
          }  
        }
      }
    }
  } else {
    for (t in 1:nt){
      for (p in 1:P[2]){
        for (cls in 1:nlvc){ #sum observed (theta_ct * I(zipt=k)) + sum missing (theta_ct rho (m))
          free <- which(is.na(constraint$rho[p,,cls,t])) # index of free parameters
          const <- sum(constraint$rho[p,-free,cls,t])
          if (length(free) == 0){ # all elements are constrainted
            new.param$rho[p,,cls,t] <- constraint$rho[p,,cls,t]
          } else {       
            for (k in free){
              obs <- which(Y[,p,t,2] == k)
              mis <- which(is.na(Y[,p,t,2]) == TRUE) 
              tmp.rho.numo[p,k,cls,t] <- sum(theta.cls.t[obs,cls,t], theta.cls.t[mis,cls,t]*param$rho[p,k,cls,t])
            }
            for (k in free){
              new.param$rho[p,k,cls,t] <- (1 - const)*sum(tmp.rho.numo[p,k,cls,t]) / sum(theta.cls.t[,cls,t])  #sum of sum over time whih is theta.cls
            } 
            for (k in (1:nrs[p])[-free]){
              new.param$rho[p,k,cls,t] <- constraint$rho[p,k,cls,t]
            } 
          }  
        }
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
  # mu-constraint #
  for (p in 1:(P[1])){
    for (t in 1:nt){
      for (cls in 1:nlvc){
        if (is.na(constraint$mu[p,cls,t]) == FALSE){
          new.param$mu[p,cls,t] <- constraint$mu[p,cls,t]
        }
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
          new.param$sigma[p,q,cls,] <- sum(sigma.numo[p,q,cls,]) / sum(tmp.denomo[cls,])
        }
      } 
    }
  }
  output$param <- new.param
  output$loglik <- loglik   
  output$score <- score
  output$theta.pf.cls.t <- theta.pf.cls.t
  output$theta.pf <- theta.pf
  return(output)
}

MixLCPA.EM.iteration <- function(Y, X, Xt, param, model, constraint = NULL){
  ## Variance component of Normal distribution is common for all latent classes
  ## The special case of MixLCPA.EM.iteration
  Y <- Y
  X <- X
  Xt <- Xt 
  param <- param  
  model <- model
  if (is.null(dim(Y)) == TRUE){
    N <- length(Y) 
    Y <- matrix(Y, N, 1) #turn into correct form 
  } else {
    N <- dim(Y)[1]
  }
  ncov <- model$ncov 
  ncovt <- model$ncovt 
  mean <- param$mu
  nlvc <- model$nlvc #number latent vars
  nt <- model$nt #number time pts
  sigma <- param$sigma 
  P <- model$P 
  npf <- model$npf #number profiles
  nrs <- model$nrs
  eps <- model$eps
  max.iter <- model$max.iter
  if (is.null(constraint) == TRUE){
    constraint <- list()
    constraint$mu <- array(NA,c(model$P[1], model$nlvc, model$nt))
    constraint$rho <- array(NA,c(model$P[2], max(model$nrs), model$nlvc, model$nt))
    constraint$eta <- array(NA,c(model$nlvc, model$nt, model$npf))
    constraint$prop <- rep(NA, model$npf)
    constraint$beta <- matrix(NA, model$ncov + 1, model$npf)
  } else {
    constraint <- constraint
  }
  
  iter <- 1
  dif <- 1
  loglik <- 0
  new.param <- param
  output <- list()
  output$redflag <- FALSE
  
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
  if (ncovt == 0){
    eta.length <- (nlvc - 1) * nt * npf
  } else {
    eta.length <- (ncovt + 1) * (nlvc - 1) * npf
  }  
  num.param <- prop.length + eta.length + mu.length + rho.length #total number of parameters
  # Index fuctions 
  index.prop <- 1:(npf-1) 
  index.mu <- function(cls,t){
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
  index.alpha <- function(cls,pf){
    pf <- pf 
    cls <- cls
    tt <- 1:(ncovt + 1) 
    cls.effect <- (ncovt + 1) * (cls - 1)
    pf.effect <- (ncovt + 1) * (nlvc - 1) * (pf - 1)
    value <- tt + cls.effect + pf.effect
    return(value)
  }  
  index.beta <- function(pf){
    pf <- pf
    tt <- 1:(ncov + 1) 
    pf.effect <- (ncov + 1) * (pf - 1)
    value <- tt + pf.effect
    return(value)  
  } 
  param.invert <- function(param, constraint = NULL){
    param <- param
    if (is.null(constraint) == TRUE){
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
      prop.length <- (ncov + 1) * (npf - 1) 
      if (is.null(param$alpha) == TRUE){
        eta.length <- (nlvc - 1) * nt * npf
      } else {
        eta.length <- (ncovt + 1) * (nlvc - 1) * nt * npf
      }  
      num.param <- prop.length + eta.length + mu.length + rho.length
      theta <- rep(NA, num.param)
      if (ncov == 0){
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
          for (cls in 1:nlvc){
            theta[prop.length + eta.length + index.mu(cls,t)] <- param$mu[,cls,t]
          }
        } 
      } else {
        for (p in 1:P[1]){
          for (cls in 1:nlvc){
            theta[prop.length + eta.length + index.mu(cls,1)] <- param$mu[,cls,1]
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
    } else {
      constraint <- constraint
      rho.length <- 0
      if (param$rho.time == FALSE){
        for (t in 1:nt){
          for (cls in 1:nlvc){
            for (p in 1:P[2]){
              aa <- sum(is.na(constraint$rho[p,,cls,t]))
              rho.length <- rho.length + aa - 1 
            }
          }
        }
      } else { 
        for (cls in 1:nlvc){
          for (p in 1:P[2]){
            aa <- sum(is.na(constraint$rho[p,,cls,1]))
            if (aa !=0 ){
              rho.length <- rho.length + aa - 1 
            }
          }
        }
      } 
      eta.length <- 0
      for (pf in 1:npf){
        for (t in 1:nt){
          aa <- sum(is.na(constraint$eta[,t,pf]))
          if (aa !=0 ){
            eta.length <- eta.length + aa - 1 
          }   
        }
      }
      if (param$mu.time == TRUE){
        mu.length <- dim(param$mu)[1]*nlvc
      } else { 
        mu.length <- dim(param$mu)[1]*nlvc * nt
      } 
      prop.length <- (ncov + 1) * (npf - 1) 
      num.param <- prop.length + eta.length + mu.length + rho.length
      if (ncov == 0){
        prop.vec <- param$prop[2:npf]
      } else {
        prop.vec <- 0
        for (pf in 2:npf){
          prop.vec <- c(prop.vec, param$beta[,pf])
        }
        prop.vec <- prop.vec[-1]
      }
      eta.vector <- 0
      for (pf in 1:npf){
        for (t in 1:nt){
          id <- is.na(constraint$eta[,t,pf])
          if (sum(id) > 0){
            eta.vector <- c(eta.vector, param$eta[which(id)[-sum(id)],t,pf])
          }
        }
      }
      eta.vector <- eta.vector[-1]
      if (param$mu.time == FALSE){
        mu.vector <- as.vector(param$mu)
      } else {
        mu.vector <- as.vector(param$mu[,,1])
      }
      rho.vector <- 0
      if (param$rho.time == FALSE){
        for (t in 1:nt){
          for (cls in 1:nlvc){
            for (p in 1:P[2]){
              id <- is.na(constraint$rho[p,1:nrs[p],cls,t])
              if (sum(id) > 0){
                rho.vector <- c(rho.vector, param$rho[p,which(id)[-sum(id)],cls,t])
              }
            } 
          }
        } 
      } else {
        for (cls in 1:nlvc){
          for (p in 1:P[2]){
            id <- is.na(constraint$rho[p,1:nrs[p],cls,1])
            if (sum(id) > 0){
              rho.vector <- c(rho.vector, param$rho[p,which(id)[-sum(id)],cls,1])
            }
          } 
        }
      }
      rho.vector <- rho.vector[-1]
      theta <- c(prop.vec, eta.vector, mu.vector, rho.vector)
    }
    return(theta)
  }
  output$redflag <- FALSE  
  while (dif >= eps & iter != (max.iter + 1)){
    tmp <- MixLCPA.EM(Y, X, Xt, param, model, constraint)
    new.loglik <- tmp$loglik 
    if (tmp$singular == TRUE){
      new.param <- param  
      output$redflag <- TRUE  
      break
    } else {
      new.param <- tmp$param
      dif.loglik <- new.loglik - loglik
      if ((dif.loglik < 0) & (iter > 2)){
        cat('...Loglik decreased...something is wrong', '\n') 
        output$redflag <- TRUE
        break
      } else {
        a <- param.invert(param)
        b <- param.invert(new.param)
        dif <- max(abs(b - a), na.rm = TRUE)
        cat(iter,'th iteration...',new.loglik, dif, '\n') 
        iter <- iter + 1
        param <- new.param 
        loglik <- new.loglik
      }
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

# Random starting function #
MixLCPA.ran.start <- function(Y, model, constraint){
  Y <- Y
  model <- model
  max.iter <- model$max.iter
  nrep <- model$nrep
  nt <- model$nt
  P <- model$P
  nlvc <- model$nlvc
  npf <- model$npf   
  nrs <- model$nrs
  ncov <- model$ncov
  if (is.null(constraint) == TRUE){
    constraint <- list()
    constraint$rho <- array(NA,c(model$P[2], max(model$nrs), model$nlvc, model$nt))
    constraint$eta <- array(NA,c(model$nlvc, model$nt, model$npf))
  } else{
    constraint <- constraint
  }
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
    set.seed(rep + flag)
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
    ncovt <- 0
    ncov <- 0
    tmp <- MixLCPA.EM.iteration(Y = Y, X = NULL, Xt = NULL, param = inival, model, constraint)
    if (tmp$redflag == FALSE){
      output[[rep]] <- tmp$param
      logliks[[rep]] <- tmp$loglik
      rep <- rep + 1
    } else { 
      flag <- flag + 1 
    }
  }  
  max.num <- which.max(unlist(logliks))[1] # choose the result with the highest likelihood function
  param <- output[[max.num]]
  return(param)
}

##############################
# Hessian matrix for MixLCPA #
##############################

MixLCPA.Hessian <- function(Y, X, param, model, constraint){
  Y <- Y
  X <- X
  param <- param  
  model <- model
  if (is.null(dim(Y)) == TRUE){
    Y <- matrix(Y,length(Y),1)
    N <- length(Y) 
  } else {
    N <- dim(Y)[1]    
  }
  mean <- param$mu
  ncov <- model$ncov 
  ncovt <- model$ncovt 
  mean <- param$mu
  nlvc <- model$nlvc #number latent vars
  nt <- model$nt #number time pts
  sigma <- param$sigma 
  P <- model$P 
  npf <- model$npf #number profiles
  nrs <- model$nrs
  eps <- model$eps
  max.iter <- model$max.iter
  if (is.null(constraint) == TRUE){
    constraint <- list()
    constraint$rho <- array(NA,c(model$P[2], max(model$nrs), model$nlvc, model$nt))
    constraint$eta <- array(NA,c(model$nlvc, model$nt, model$npf))
  } else{
    constraint <- constraint
  }
  
  sigma <- param$sigma 
  P <- c(dim(param$mu)[1],dim(param$rho)[1]) 
  npf <- length(param$prop)
  
  # conversion fns
  alpha.convert <- function(vector){ 
    alpha <- array(0, c(ncovt+1, ncls, npf))
    for (pf in 1:npf){
      for (cls in 2:ncls){
        alpha[,cls,pf] <- vector[index.alpha(cls-1,pf)]
      }
    }
    return(alpha)
  }
  beta.convert <- function(vector){
    vector<- vector
    beta <- matrix(0, nrow=(ncov+1),ncol=npf)
    beta[,-1] <- vector[1:prop.length]
    return(beta)
  }
  # calculate score difference - not used in this code.
  mu.score.dff <- function(y, param){
    y <- matrix(y, 1, dim(param$mu)[1])
    obs <- which(is.na(y) == FALSE)
    for (t in 1:nt){
      for (cls in 1:nlvc){
        tmp <- y - matrix(param$mu[,cls,t], 1, P[1], byrow = TRUE)
      }
    }
    return(tmp)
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
  if (ncovt == 0){
    eta.length <- (nlvc - 1) * nt * npf
  } else {
    eta.length <- (ncovt + 1) * (nlvc - 1) * npf
  }  
  num.param <- prop.length + eta.length + mu.length + rho.length #total number of parameters
  index.prop <- 1:(npf-1) 
  index.mu <- function(cls,t){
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
  index.alpha <- function(cls,pf){
    pf <- pf 
    cls <- cls
    tt <- 1:(ncovt + 1) 
    cls.effect <- (ncovt + 1) * (cls - 1)
    pf.effect <- (ncovt + 1) * (nlvc - 1) * (pf - 1)
    value <- tt + cls.effect + pf.effect
    return(value)
  }
  index.beta <- function(pf){
    pf <- pf
    tt <- 1:(ncov + 1) 
    pf.effect <- (ncov + 1) * (pf - 1)
    value <- tt + pf.effect
    return(value)  
  } 
  param.invert <- function(param, constraint = NULL){
    param <- param
    if (is.null(constraint) == TRUE){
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
      prop.length <- (ncov + 1) * (npf - 1) 
      if (is.null(param$alpha) == TRUE){
        eta.length <- (nlvc - 1) * nt * npf
      } else {
        eta.length <- (ncovt + 1) * (nlvc - 1) * nt * npf
      }  
      num.param <- prop.length + eta.length + mu.length + rho.length
      theta <- rep(NA, num.param)
      if (ncov == 0){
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
          for (cls in 1:nlvc){
            theta[prop.length + eta.length + index.mu(cls,t)] <- param$mu[,cls,t]
          }
        } 
      } else {
        for (p in 1:P[1]){
          for (cls in 1:nlvc){
            theta[prop.length + eta.length + index.mu(cls,1)] <- param$mu[,cls,1]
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
    } else {
      constraint <- constraint
      rho.length <- 0
      if (param$rho.time == FALSE){
        for (t in 1:nt){
          for (cls in 1:nlvc){
            for (p in 1:P[2]){
              aa <- sum(is.na(constraint$rho[p,,cls,t]))
              rho.length <- rho.length + aa - 1 
            }
          }
        }
      } else { 
        for (cls in 1:nlvc){
          for (p in 1:P[2]){
            aa <- sum(is.na(constraint$rho[p,,cls,1]))
            if (aa !=0 ){
              rho.length <- rho.length + aa - 1 
            }
          }
        }
      } 
      eta.length <- 0
      for (pf in 1:npf){
        for (t in 1:nt){
          aa <- sum(is.na(constraint$eta[,t,pf]))
          if (aa !=0 ){
            eta.length <- eta.length + aa - 1 
          }   
        }
      }
      if (param$mu.time == TRUE){
        mu.length <- dim(param$mu)[1]*nlvc
      } else { 
        mu.length <- dim(param$mu)[1]*nlvc * nt
      } 
      prop.length <- (ncov + 1) * (npf - 1) 
      num.param <- prop.length + eta.length + mu.length + rho.length
      if (ncov == 0){
        prop.vec <- param$prop[2:npf]
      } else {
        prop.vec <- 0
        for (pf in 2:npf){
          prop.vec <- c(prop.vec, param$beta[,pf])
        }
        prop.vec <- prop.vec[-1]
      }
      eta.vector <- 0
      for (pf in 1:npf){
        for (t in 1:nt){
          id <- is.na(constraint$eta[,t,pf])
          if (sum(id) > 0){
            eta.vector <- c(eta.vector, param$eta[which(id)[-sum(id)],t,pf])
          }
        }
      }
      eta.vector <- eta.vector[-1]
      if (param$mu.time == FALSE){
        mu.vector <- as.vector(param$mu)
      } else {
        mu.vector <- as.vector(param$mu[,,1])
      }
      rho.vector <- 0
      if (param$rho.time == FALSE){
        for (t in 1:nt){
          for (cls in 1:nlvc){
            for (p in 1:P[2]){
              id <- is.na(constraint$rho[p,1:nrs[p],cls,t])
              if (sum(id) > 0){
                rho.vector <- c(rho.vector, param$rho[p,which(id)[-sum(id)],cls,t])
              }
            } 
          }
        } 
      } else {
        for (cls in 1:nlvc){
          for (p in 1:P[2]){
            id <- is.na(constraint$rho[p,1:nrs[p],cls,1])
            if (sum(id) > 0){
              rho.vector <- c(rho.vector, param$rho[p,which(id)[-sum(id)],cls,1])
            }
          } 
        }
      }
      rho.vector <- rho.vector[-1]
      theta <- c(prop.vec, eta.vector, mu.vector, rho.vector)
    }
    return(theta)
  }
  
  new.param <- param
  output <- list()
  if (ncov == 0){
    prop <- matrix(param$prop, N, npf, byrow = TRUE)
  } else {
    xb <- exp(X %*% param$beta)
    prop <- xb / apply(xb, 1, sum)
  }
  index.beta <- function(pf){
    pf <- pf
    tt <- 1:(ncov + 1) 
    pf.effect <- (ncov + 1) * (pf - 1)
    value <- tt + pf.effect
    return(value)  
  } 
  
  ## Full-dimensional complete data likelihood ##
  rho.p <- array(1,c(N,P[2],nlvc,nt))
  for (t in 1:nt){
    for (cls in 1:nlvc){
      for (p in 1:P[2]){
        for (k in 1:nrs[p]){
          id <- which(Y[,p,t,2] == k) 
          rho.p[id,p,cls,t] <- param$rho[p,k,cls,t]  
        }
      }
    }
  } 
  rho.prod <- apply(rho.p, c(1,3,4), prod) 
  norm.prod <- array(1,c(N,nlvc,nt))
  for (t in 1:nt){
    for (cls in 1:nlvc){
      if (P[1] == 1){
        id <- which(is.na(Y[,1,t,1]) == FALSE)
        norm.prod[id,cls,t] <- dnorm(Y[id,1,t,1], mean = param$mu[1,cls,t], sd = param$sigma[1,1,cls,t])
      } else { 
        norm.prod[,cls,t] <- apply(Y[,1:P[1],t,1], 1, norm.density2, mean = param$mu[,cls,t], sigma = param$sigma[,,cls,t])
      } 
    }
  }   
  npat <- nlvc**nt #number of possible time combos
  pat.mat <- matrix(0,npat,nt)
  for (t in 1:nt){
    pat.mat[,t] <- rep(1:nlvc, each = nlvc^(nt - t)) #all possible time combos in matrix form
  }
  comlik <- array(0, c(N, npat, npf)) #initialize complete likelihood, each person, each possible combo, given pf number
  for (pf in 1:npf){
    for (pat in 1:npat){
      pe <- rep(1, nt)
      rp <- matrix(1, N, nt)
      for (t in 1:nt){
        cls <- pat.mat[pat,t] #each possible class at specific time point  
        pe[t] <- param$eta[cls,t,pf]  #get prob of being in class cls at time t given pf 
        rp[,t] <- rho.prod[,cls,t] * norm.prod[,cls,t] #item response prob given class and prob of continuous outcomes given class at time t
      } 
      comlik[,pat,pf]  <- prop[,pf] * prod(pe) * apply(rp,1,prod) #gamma(u) * prod t=1^T eta * phi * rho prod
    }
  } #com lik[,pat,pf] -> rows are people column is possible combo of classes over time and 3rd dim is pf 
  obslik <- apply(comlik, 1, sum) #obs likelihood is sum over all classes
  post.pf <- apply(comlik, c(1,3), sum) / obslik #collapses pat dimension and divides by observed. prob of profile
  post.cls.t.pf <- array(0, c(N, nlvc, nt, npf)) 
  for (pf in 1:npf){
    for (t in 1:nt){
      for (cls in 1:nlvc){
        colist <- which(pat.mat[,t] == cls) #identify which columns in comlik correspond to each cls 
        post.cls.t.pf[,cls,t,pf] <- apply(comlik[,colist,pf], 1, sum) / obslik #sum over all of the probs corresponding to that class for a certain time
      } #prob of each class at each time pt given each pf
    }
  }
  post.cls1.t1.cls2.t2.pf <- array(0, c(N, nlvc, nt, nlvc, nt, npf)) #row each person for comparing class1 time 1 and class 2 time 2 for each profile
  for (pf in 1:npf){
    for (t1 in 1:nt){
      for (t2 in 1:nt){
        if (t1 != t2){ 
          for (cls1 in 1:nlvc){
            for (cls2 in 1:nlvc){
              colist <- which(pat.mat[,t1] == cls1 & pat.mat[,t2] == cls2) #same as above but now doing it for sequence of classes?
              post.cls1.t1.cls2.t2.pf[,cls1,t1,cls2,t2,pf] <- apply(comlik[,colist,pf], 1, sum) / obslik
            } 
          }
        }
      }
    }
  }
  post.cls1.t1.cls2.t2 <- apply(post.cls1.t1.cls2.t2.pf, c(1,2,3,4,5), sum) #collapse pf
  post.cls.t <- apply(post.cls.t.pf, c(1,2,3), sum) #collapse pf (prob of each class at each time pt)
  
  
  ## Score function ## -> same as in EM fn
  score <- rep(NA, prop.length + eta.length + mu.length + rho.length)
  if (ncov == 0){
    prop.element <- rep(NA, npf)  
    for (pf in 1:npf){
      prop.element[pf] <- sum(post.pf[,pf]) / param$prop[pf]
    }
    const <- cbind(diag(1,npf-1),rep(-1,npf-1))    
    score[1:(npf - 1)] <- const %*% prop.element
  } else {
    beta.element <- array(0,c(ncov+1, npf)) 
    for (p in 1:(ncov + 1)){
      for (pf in 1:npf){
        beta.element[p,pf] <- sum( X[,p]*(post.pf[,pf] - prop[,pf]))  
      } 
    }  
    for (pf in 2:npf){
      score[index.beta(pf - 1)] <- beta.element[,pf]
    }  
  } 
  eta.element <- array(NA,c(nlvc,nt,npf))
  for (pf in 1:npf){
    for (t in 1:nt){
      for (cls in 1:nlvc){
        eta.element[cls,t,pf] <- sum(post.cls.t.pf[,cls,t,pf]) / param$eta[cls,t,pf]
      }
    }
  }  
  for (t in 1:nt){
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
          mu.element[p,cls,t] <- sum(post.cls.t[obs,cls,t] * tmp)
        }
        score[prop.length + eta.length + index.mu(cls,t)] <- mu.element[,cls,t]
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
          mu.element[p,cls,t] <- sum(post.cls.t[obs,cls,t] * tmp)
        }
      }
    }  
    for (t in 1:nt){
      obs <- which(apply(is.na(Y[,,t,1]), 1, sum) != P[1])
      for (cls in 1:nlvc){
        if (P[1] > 1){ 
          score[prop.length + eta.length + index.mu(cls,t)] <- apply(mu.element[,cls,], 1, sum)
        } else {
          score[prop.length + eta.length + index.mu(cls,t)] <- sum(mu.element[1,cls,])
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
          rho.element[p,k,cls,t] <- sum(post.cls.t[obs,cls,t]) / param$rho[p,k,cls,t]     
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
  
  ################################### 
  # Beginning of the Hessian matrix #
  ################################### 
  if (ncov > 0){
    # Hessian matrix : beta-mu block #
    beta.mu.element <- array(0, c(ncov + 1, npf, P[1], nlvc, nt))
    for (pf in 1:npf){
      for (q in 1:(ncov + 1)){
        for (t in 1:nt){
          for (cls in 1:nlvc){
            invS <- ginv(param$sigma[,,cls,t])
            obs <- which(apply(is.na(Y[,1:P[1],t,1]) == FALSE, 1, sum) == P[1])
            tmp <- (Y[obs,1:P[1],t,1] - param$mu[1:P[1],cls,t]) %*% invS
            tmp1 <- matrix(X[obs,q]*(post.cls.t.pf[obs,cls,t,pf] - post.pf[obs,pf]*post.cls.t[obs,cls,t]), ncol = 1) 
            beta.mu.element[q, pf, ,cls, t] <- t(tmp) %*% tmp1           
          }
        }
      }
    }
    beta.mu <- matrix(0, prop.length, mu.length)
    if (param$mu.time == FALSE){
      for (pf in 2:npf){
        for (t in 1:nt){
          for (cls in 1:nlvc){
            beta.mu[index.beta(pf - 1), index.mu(cls,t)] <-  beta.mu.element[,pf,,cls,t]
          }
        }
      }
    } else {
      for (pf in 2:npf){
        for (cls in 1:nlvc){
          beta.mu[index.beta(pf - 1), index.mu(cls,1)] <-  apply(beta.mu.element[,pf,,cls,], c(1,2), sum)
        }
      }
    }
    beta.beta.element <- array(0, c(ncov + 1, ncov + 1, npf - 1, npf - 1))
    for (s in 1:(ncov + 1)){
      for (q in 1:(ncov + 1)){
        for (pf1 in 2:npf){ 
          for (pf2 in 2:npf){ 
            if (pf1 == pf2){
              beta.beta.element[s, q, pf1 - 1, pf2 - 1] <- sum(X[,s]*X[,q]*(post.pf[,pf1]*(1 - post.pf[,pf2]) - prop[,pf1]*(1-prop[,pf2])))
            } else {
              beta.beta.element[s, q, pf1 - 1, pf2 - 1] <- sum(-X[,s]*X[,q]*(post.pf[,pf1]*post.pf[,pf2] - prop[,pf1]*prop[,pf2]))
            }
          }
        }
      }
    }
    beta.beta <- matrix(0, prop.length, prop.length)
    for (pf1 in 2:npf){
      for (pf2 in 2:npf){ 
        beta.beta[index.beta(pf1 - 1), index.beta(pf2 - 1)] <- beta.beta.element[,,pf1 - 1,pf2 - 1]
      }
    }
    
    # Hessian matrix : beta-rho block #
    beta.rho.element <- array(NA, c(ncov+1, npf - 1, P[2], max(nrs), nlvc, nt))
    for (t in 1:nt){
      for (q in 1:(ncov+1)){ 
        for (pf in 2:npf){
          for (cls in 1:nlvc){   
            for (p in 1:P[2]){ 
              for (k in 1:nrs[p]){ 
                obs <- which(Y[,p,t,2] == k)
                beta.rho.element[q, pf - 1, p, k, cls, t] <- sum(X[obs,q]*(post.cls.t.pf[obs,cls,t,pf] - post.pf[obs,pf]*post.cls.t[obs,cls,t])) / param$rho[p,k,cls,t]
              }
            }
          }
        }
      }
    }
    beta.rho <- matrix(NA,prop.length, rho.length)
    for (pf in 2:npf){
      for (cls in 1:nlvc){
        for (p in 1:P[2]){
          if (param$rho.time == FALSE){
            for (t in 1:nt){
              c2 <- is.na(constraint$rho[p,,cls,t])
              nlvc2 <- sum(c2)
              if (nlvc2 != 0){
                const.2 <- cbind(diag(1, nlvc2-1), rep(-1, nlvc2-1)) #### HERE
                beta.rho[index.beta(pf - 1), index.rho(p,cls,t)[which(c2)[-nlvc2]]] <- beta.rho.element[,pf - 1,p,which(c2),cls,t] %*% t(const.2)     
              }   
            }  
          } else {
            c2 <- is.na(constraint$rho[p,,cls,1])
            nlvc2 <- sum(c2)
            if (nlvc2 != 0){
              const.2 <- cbind(diag(1, nlvc2-1), rep(-1, nlvc2-1)) #### HERE
              beta.rho[index.beta(pf - 1), index.rho(p,cls,1)[which(c2)[-nlvc2]]] <- apply(beta.rho.element[,pf - 1,p,which(c2),cls,], c(1,2), sum) %*% t(const.2)      
            }   
          }
        }
      }
    }
    rhoid <- 0 
    for (col in 1:dim(beta.rho)[2]){
      rowid <- is.na(beta.rho[,col]) == FALSE
      if (sum(rowid) > 0){
        rhoid <- c(rhoid, col)      
      }
    }
    rhoid <- rhoid[-1]
    beta.rho <- beta.rho[,rhoid]
    
    # Hessian matrix : beta-eta block #
    beta.eta.element <- array(0, c(ncov+1, npf - 1, nlvc, nt, npf))
    for (q in 1:(ncov+1)){
      for (t in 1:nt){
        for (cls in 1:nlvc){
          for (pf1 in 2:npf){
            for (pf2 in 1:npf){
              if (pf1 == pf2){       
                beta.eta.element[q, pf1 - 1, cls, t, pf2] <- sum(X[,q]*post.cls.t.pf[,cls,t,pf1]*(1 - post.pf[,pf1])) / param$eta[cls,t,pf2] 
              } else {
                beta.eta.element[q, pf1 - 1, cls, t, pf2] <- sum(-X[,q]*post.cls.t.pf[,cls,t,pf2]*post.pf[,pf1]) / param$eta[cls,t,pf2] 
              }
            }
          }
        }
      }
    }
    beta.eta <- matrix(NA, prop.length, eta.length)   
    for (t in 1:nt){
      for (pf1 in 2:npf){
        for (pf2 in 1:npf){ 
          c2 <- is.na(constraint$eta[,t,pf2])
          nlvc2 <- sum(c2)
          if (nlvc2 != 0){
            const.2 <- cbind(diag(1, nlvc2-1), rep(-1, nlvc2-1)) #### HERE
            beta.eta[index.beta(pf1 - 1), index.eta(t,pf2)[which(c2)[-nlvc2]]] <- beta.eta.element[,pf1 - 1,which(c2),t,pf2] %*% t(const.2)
          }    
        }
      }
    }
    etaid <- 0 
    for (col in 1:dim(beta.eta)[2]){
      rowid <- is.na(beta.eta[,col]) == FALSE
      if (sum(rowid) > 0){
        etaid <- c(etaid, col)      
      }
    }
    etaid <- etaid[-1]
    beta.eta <- beta.eta[,etaid]
  } else {
    # Hessian matrix : gamma-mu block #
    gamma.mu.element <- array(0, c(npf, P[1], nlvc, nt))
    for (pf in 1:npf){
      for (t in 1:nt){
        for (cls in 1:nlvc){
          invS <- ginv(param$sigma[,,cls,t])
          obs <- which(apply(is.na(Y[,1:P[1],t,1]) == FALSE, 1, sum) == P[1])
          tmp <- (Y[obs,1:P[1],t,1] - param$mu[1:P[1],cls,t]) %*% invS
          tmp1 <- matrix(post.cls.t.pf[obs,cls,t,pf] - post.pf[obs,pf]*post.cls.t[obs,cls,t], ncol = 1) 
          gamma.mu.element[pf, ,cls, t] <- t(tmp) %*% tmp1           
        }
      }
    }
    gamma.mu <- matrix(NA, prop.length, mu.length)
    if (param$mu.time == FALSE){
      for (t in 1:nt){
        for (cls in 1:nlvc){
          gamma.mu[1:(npf-1), index.mu(cls,t)] <- gamma.mu.element[pf, ,cls, t]
        }
      }
    } else {
      for (cls in 1:nlvc){
        gamma.mu[1:(npf-1), index.mu(cls,1)] <- apply(gamma.mu.element[pf,,cls,], 1, sum)
      }
    }
    
    # Hessian matrix : gamma-gamma block #
    gamma.gamma.element <- array(0, c(npf, npf))
    for (pf1 in 1:npf){
      for (pf2 in 1:npf){
        gamma.gamma.element[pf1, pf2] <- sum(-post.pf[,pf1]*post.pf[,pf2]) / (param$prop[pf1]*param$prop[pf2])
      }
    }
    constr <- cbind(diag(1, npf - 1), rep(-1, npf - 1))
    gamma.gamma <- constr %*% gamma.gamma.element %*% t(constr)
    
    gamma.eta.element <- array(0, c(npf, nlvc, nt, npf)) 
    for (pf1 in 1:npf){   
      for (cls in 1:nlvc){     
        for (t in 1:nt){
          for (pf2 in 1:npf){
            if (pf1 == pf2){ 
              gamma.eta.element[pf1, cls, t, pf2] <- sum(post.cls.t.pf[,cls,t,pf2]*(1 - post.pf[,pf1]) / (param$prop[pf1]*param$eta[cls,t,pf2]))
            } else {
              gamma.eta.element[pf1, cls, t, pf2] <- sum(-post.cls.t.pf[,cls,t,pf2]*post.pf[,pf1] / (param$prop[pf1]*param$eta[cls,t,pf2]))
            }
          }
        }
      }
    } 
    gamma.eta <- matrix(NA, prop.length, eta.length)
    for (t in 1:nt){
      for (pf in 1:npf){
        const.1 <- cbind(diag(1, npf - 1), rep(-1, npf - 1)) 
        c2 <- is.na(constraint$eta[,t,pf])
        nlvc2 <- sum(c2)
        if (nlvc2 != 0){
          const.2 <- cbind(diag(1, nlvc2-1), rep(-1, nlvc2-1)) #### HERE
          gamma.eta[index.prop, index.eta(t,pf)[which(c2)[-nlvc2]]] <- const.1 %*% gamma.eta.element[,which(c2),t,pf] %*% t(const.2)       
        }
      }
    } 
    etaid <- 0 
    for (col in 1:dim(gamma.eta)[2]){
      rowid <- is.na(gamma.eta[,col]) == FALSE
      if (sum(rowid) > 0){
        etaid <- c(etaid, col)      
      }
    }
    etaid <- etaid[-1]
    gamma.eta <- gamma.eta[,etaid]
    
    gamma.rho.element <- array(0, c(npf, P[2], max(nrs), nlvc, nt)) 
    for (pf in 1:npf){
      for (t in 1:nt){
        for (cls in 1:nlvc){     
          for (p in 1:P[2]){
            for (k in 1:nrs[p]){
              obs <- which(Y[,p,t,2] == k)
              gamma.rho.element[pf, p, k, cls, t] <- sum(post.cls.t.pf[obs,cls,t,pf] - post.pf[obs,pf]*post.cls.t[obs,cls,t]) / (param$prop[pf]*param$rho[p,k,cls,t])
            }
          }
        }
      }
    } 
    gamma.rho <- matrix(NA, prop.length, rho.length)
    const.1 <- cbind(diag(1, npf - 1), rep(-1, npf - 1)) 
    if (param$rho.time == FALSE){
      for (t in 1:nt){
        for (cls in 1:nlvc){     
          for (p in 1:P[2]){
            c2 <- is.na(constraint$rho[p,,cls,t])
            nlvc2 <- sum(c2)
            if (nlvc2 != 0){
              const.2 <- cbind(diag(1, nlvc2 - 1), rep(-1, nlvc2 - 1)) 
              gamma.rho[index.prop, index.rho(p,cls,t)[which(c2)[-nlvc2]]] <- const.1 %*% gamma.rho.element[,p,which(c2),cls,t] %*% t(const.2)
            }  
          }
        }
      }
    } else {
      for (cls in 1:nlvc){     
        for (p in 1:P[2]){
          c2 <- is.na(constraint$rho[p,,cls,t])
          nlvc2 <- sum(c2)
          if (nlvc2 != 0){
            const.2 <- cbind(diag(1, nlvc2 - 1), rep(-1, nlvc2 - 1)) 
            gamma.rho[index.prop, index.rho(p,cls,1)[which(c2)[-nlvc2]]] <- const.1 %*% apply(gamma.rho.element[,p,which(c2),cls,], c(1,2), sum) %*% t(const.2)
          }   
        }
      }
    } 
    rhoid <- 0 
    for (col in 1:dim(gamma.rho)[2]){
      rowid <- is.na(gamma.rho[,col]) == FALSE
      if (sum(rowid) > 0){
        rhoid <- c(rhoid, col)      
      }
    }
    rhoid <- rhoid[-1]
    gamma.rho <- gamma.rho[,rhoid]
  }
  
  # Hessian matrix : mu-mu block #
  mu.mu.element <- array(0, c(P[1], nlvc, nt, P[1], nlvc, nt))
  for (t1 in 1:nt){
    for (t2 in 1:nt){
      if (t1 == t2){
        for (cls1 in 1:nlvc){
          for (cls2 in 1:nlvc){
            if (cls1 == cls2){
              for (p1 in 1:P[1]){
                for (p2 in 1:P[1]){
                  obs <- which(is.na(Y[,p1,t1,1]) == FALSE & is.na(Y[,p2,t2,1]) == FALSE)
                  if (p1 == p2){
                    mu.mu.element[p1,cls1,t1,p2,cls2,t2] <- sum(post.cls.t[obs,cls1,t1]*(1 - post.cls.t[obs,cls2,t2])*(Y[obs,p1,t1,1]-param$mu[p1,cls1,t1])*(Y[obs,p2,t2,1]-param$mu[p2,cls2,t2])) / (param$sigma[p1,p1,cls1,t1]*param$sigma[p2,p2,cls2,t2]) - sum(post.cls.t[obs,cls1,t1])/param$sigma[p1,p1,cls1,t1]    
                  } else {
                    mu.mu.element[p1,cls1,t1,p2,cls2,t2] <- sum(-post.cls.t[obs,cls1,t1]*post.cls.t[obs,cls2,t2]*(Y[obs,p1,t1,1]-param$mu[p1,cls1,t1])*(Y[obs,p2,t2,1]-param$mu[p2,cls2,t2])) / (param$sigma[p1,p1,cls1,t1]*param$sigma[p2,p2,cls2,t2])    
                  }
                }
              }
            } else {
              for (p1 in 1:P[1]){
                for (p2 in 1:P[1]){
                  obs <- which(is.na(Y[,p1,t1,1]) == FALSE & is.na(Y[,p2,t2,1]) == FALSE)
                  mu.mu.element[p1,cls1,t1,p2,cls2,t2] <- sum(-post.cls.t[obs,cls1,t1]*post.cls.t[obs,cls2,t2]*(Y[obs,p1,t1,1]-param$mu[p1,cls1,t1])*(Y[obs,p2,t2,1]-param$mu[p2,cls2,t2])) / (param$sigma[p1,p1,cls1,t1]*param$sigma[p2,p2,cls2,t2])    
                }
              }
            }
          }
        }
      } else {
        for (cls1 in 1:nlvc){
          for (cls2 in 1:nlvc){
            for (p1 in 1:P[1]){
              for (p2 in 1:P[1]){
                obs <- which(is.na(Y[,p1,t1,1]) == FALSE & is.na(Y[,p2,t2,1]) == FALSE)
                mu.mu.element[p1,cls1,t1,p2,cls2,t2] <- sum((post.cls1.t1.cls2.t2[obs,cls1,t1,cls2,t2] - post.cls.t[obs,cls1,t1]*post.cls.t[obs,cls2,t2])*(Y[obs,p1,t1,1]-param$mu[p1,cls1,t1])*(Y[obs,p2,t2,1]-param$mu[p2,cls2,t2])) / (param$sigma[p1,p1,cls1,t1]*param$sigma[p2,p2,cls2,t2])    
              }
            }
          }
        }
      } 
    }
  } 
  mu.mu <- matrix(NA, mu.length, mu.length)
  if (param$mu.time == FALSE){
    for (t1 in 1:nt){
      for (t2 in 1:nt){
        for (cls1 in 1:nlvc){
          for (cls2 in 1:nlvc){
            mu.mu[index.mu(cls1,t1), index.mu(cls2,t2)] <- mu.mu.element[,cls1,t1,,cls2,t2]
          }
        }
      }
    }
  } else {        
    for (cls1 in 1:nlvc){
      for (cls2 in 1:nlvc){
        mu.mu[index.mu(cls1,1), index.mu(cls2,1)] <- apply(mu.mu.element[,cls1,,,cls2,], c(1,3), sum)
      }
    }
  }
  
  # Hessian matrix : rho-mu block #
  rho.mu.element <- array(0, c(P[2], max(nrs), nlvc, nt, P[1], nlvc, nt))
  for (t1 in 1:nt){
    for (t2 in 1:nt){
      for (cls2 in 1:nlvc){
        for (cls1 in 1:nlvc){ 
          if (cls1 == cls2 & t1 == t2){
            for (p2 in 1:P[1]){
              for (p1 in 1:P[2]){
                for (k in 1:nrs[p1]){ 
                  obs <- which(is.na(Y[,p2,t2,1]) == FALSE, Y[,p1,t1,2] == k) 
                  rho.mu.element[p1,k,cls1,t1,p2,cls2,t2] <- sum( post.cls.t[obs,cls1,t1]*(1 - post.cls.t[obs,cls2,t2])*(Y[obs,p2,t2,1]-param$mu[p2,cls2,t2])) / (param$rho[p1,k,cls1,t1]*param$sigma[p2,p2,cls2,t2])
                }
              }
            }
          } else if (cls1 != cls2 & t1 == t2){
            for (p2 in 1:P[1]){
              for (p1 in 1:P[2]){
                for (k in 1:nrs[p1]){ 
                  obs <- which(is.na(Y[,p2,t2,1]) == FALSE, Y[,p1,t1,2] == k) 
                  rho.mu.element[p1,k,cls1,t1,p2,cls2,t2] <- sum( -post.cls.t[obs,cls1,t1]*post.cls.t[obs,cls2,t2]*(Y[obs,p2,t2,1]-param$mu[p2,cls2,t2]) ) / (param$rho[p1,k,cls1,t1]*param$sigma[p2,p2,cls2,t2])
                }
              }
            }
          } else {
            for (p2 in 1:P[1]){
              for (p1 in 1:P[2]){
                for (k in 1:nrs[p1]){ 
                  obs <- which(is.na(Y[,p2,t2,1]) == FALSE, Y[,p1,t1,2] == k) 
                  rho.mu.element[p1,k,cls1,t1,p2,cls2,t2] <- sum( (post.cls1.t1.cls2.t2[obs,cls1,t1,cls2,t2] - post.cls.t[obs,cls1,t1]*post.cls.t[obs,cls2,t2])*(Y[obs,p2,t2,1]-param$mu[p2,cls2,t2]) ) / (param$rho[p1,k,cls1,t1]*param$sigma[p2,p2,cls2,t2])
                }
              }
            }
          }
        }          
      }
    }
  }
  rho.mu <- matrix(NA, rho.length, mu.length)
  if (param$rho.time == FALSE & param$mu.time == FALSE){
    for (t1 in 1:nt){
      for (t2 in 1:nt){
        for (cls2 in 1:nlvc){
          for (cls1 in 1:nlvc){ 
            for (p in 1:P[2]){      
              c1 <- is.na(constraint$rho[p,,cls1,t1])
              nlvc1 <- sum(c1)            
              if (nlvc1 != 0){
                const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) 
                rho.mu[index.rho(p, cls1, t1)[which(c1)[-nlvc1]], index.mu(cls2,t2)] <- const.1 %*% rho.mu.element[p,which(c1),cls1,t1,,cls2,t2]
              }  
            }
          }
        }
      }
    }
  } else if (param$rho.time == FALSE & param$mu.time == TRUE){
    for (t1 in 1:nt){
      for (cls2 in 1:nlvc){
        for (cls1 in 1:nlvc){ 
          for (p in 1:P[2]){      
            c1 <- is.na(constraint$rho[p,,cls1,t1])
            nlvc1 <- sum(c1)            
            if (nlvc1 != 0){
              const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) 
              rho.mu[index.rho(p, cls1, t1)[which(c1)[-nlvc1]], index.mu(cls2,1)] <- const.1 %*% apply(rho.mu.element[p,which(c1),cls1,t1,,cls2,], c(1,2), sum)
            }  
          }
        }
      }
    }
  } else if (param$rho.time == TRUE & param$mu.time == FALSE){
    for (t2 in 1:nt){
      for (cls2 in 1:nlvc){
        for (cls1 in 1:nlvc){ 
          for (p in 1:P[2]){    
            c1 <- is.na(constraint$rho[p,,cls1,1])
            nlvc1 <- sum(c1)            
            if (nlvc1 != 0){
              const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) 
              rho.mu[index.rho(p1,cls1,t1)[which(c1)[-nlvc1]], index.mu(cls2,t2)] <- const.1 %*% apply(rho.mu.element[p,which(c1),cls1,,,cls2,t2], c(1,3), sum)
            }  
          }
        }
      }
    }
  } else {
    for (cls2 in 1:nlvc){
      for (cls1 in 1:nlvc){ 
        for (p in 1:P[2]){    
          c1 <- is.na(constraint$rho[p,,cls1,1])
          nlvc1 <- sum(c1)            
          if (nlvc1 != 0){
            const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) 
            rho.mu[index.rho(p, cls1, 1), index.mu(cls2,1)] <- const.1 %*% apply(rho.mu.element[p,which(c1),cls1,,,cls2,], c(1,3), sum)
          }
        }
      }
    }
  }  
  rhoid <- 0 
  for (row in 1:dim(rho.mu)[1]){
    id <- is.na(rho.mu[row,]) == FALSE
    if (sum(id) > 0){
      rhoid <- c(rhoid, row)      
    }
  }
  rhoid <- rhoid[-1]
  rho.mu <- rho.mu[rhoid,]
  
  eta.mu.element <- array(0, c(nlvc, nt, npf, P[1], nlvc, nt))
  for (pf in 1:npf){
    for (t1 in 1:nt){
      for (t2 in 1:nt){
        for (p in 1:P[1]){
          obs <- which(is.na(Y[,p,t2,1]) == FALSE) 
          for (cls1 in 1:nlvc){
            for (cls2 in 1:nlvc){
              if (cls1 == cls2 & t1 == t2){
                eta.mu.element[cls1,t1,pf,p,cls2,t2] <- sum( post.cls.t.pf[obs,cls1,t1,pf]*(1 - post.cls.t[obs,cls2,t2])*(Y[obs,p,t2,1] - param$mu[p,cls2,t2]) ) / (param$sigma[p,p,cls2,t2]*param$eta[cls1,t1,pf])
              } else if (cls1 != cls2 & t1 == t2){
                eta.mu.element[cls1,t1,pf,p,cls2,t2] <- sum( -post.cls.t.pf[obs,cls1,t1,pf]*post.cls.t[obs,cls2,t2]*(Y[obs,p,t2,1] - param$mu[p,cls2,t2]) ) / (param$sigma[p,p,cls2,t2]*param$eta[cls1,t1,pf])
              } else {
                eta.mu.element[cls1,t1,pf,p,cls2,t2] <- sum( (post.cls1.t1.cls2.t2.pf[obs,cls1,t1,cls2,t2,pf]-post.cls.t.pf[obs,cls1,t1,pf]*post.cls.t[obs,cls2,t2])*(Y[obs,p,t2,1] - param$mu[p,cls2,t2]) ) / (param$sigma[p,p,cls2,t2]*param$eta[cls1,t1,pf])
              } 
            }
          }
        }          
      }
    }
  }
  eta.mu <- matrix(NA, eta.length, mu.length)
  for (pf in 1:npf){
    for (t1 in 1:nt){
      c1 <- is.na(constraint$eta[,t1,pf])
      nlvc1 <- sum(c1)
      if (nlvc1 != 0){
        const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) #### HERE
        for (t2 in 1:nt){
          for (cls2 in 1:nlvc){
            if (param$mu.time == FALSE){
              eta.mu[index.eta(t1,pf)[which(c1)[-nlvc1]], index.mu(cls2,t2)] <- const.1 %*% eta.mu.element[which(c1),t1,pf,,cls2,t2] 
            } else {
              eta.mu[index.eta(t1,pf)[which(c1)[-nlvc1]], index.mu(cls2,1)] <- const.1 %*% apply(eta.mu.element[which(c1),t1,pf,,cls2,], c(1,2), sum) 
            }    
          }
        }
      }
    }
  }
  etaid <- 0 
  for (row in 1:dim(eta.mu)[1]){
    rowid <- is.na(eta.mu[row,]) == FALSE
    if (sum(rowid) > 0){
      etaid <- c(etaid, row)      
    }
  }
  etaid <- etaid[-1]
  eta.mu <- eta.mu[etaid,]
  
  # Hessian matrix : eta-eta block # 
  eta.eta.element <- array(NA, c(nlvc, nlvc, nt, nt, npf, npf))
  for (t1 in 1:nt){
    for (t2 in 1:nt){
      if (t1 == t2){
        for (cls1 in 1:nlvc){
          for (cls2 in 1:nlvc){
            for (pf1 in 1:npf){
              for (pf2 in 1:npf){
                eta.eta.element[cls1,cls2,t1,t2,pf1,pf2] <- sum( -post.cls.t.pf[,cls1,t1,pf1]*post.cls.t.pf[,cls2,t2,pf2] ) / (param$eta[cls1,t1,pf1]*param$eta[cls2,t2,pf2]) 
              }
            }
          } 
        }
      } else {
        for (cls1 in 1:nlvc){
          for (cls2 in 1:nlvc){
            for (pf1 in 1:npf){
              for (pf2 in 1:npf){
                if (pf1 == pf2){
                  eta.eta.element[cls1,cls2,t1,t2,pf1,pf2] <- sum(post.cls1.t1.cls2.t2.pf[,cls1,t1,cls2,t2,pf1] - post.cls.t.pf[,cls1,t1,pf1]*post.cls.t.pf[,cls2,t2,pf2] ) / (param$eta[cls1,t1,pf1]*param$eta[cls2,t2,pf2]) 
                } else {
                  eta.eta.element[cls1,cls2,t1,t2,pf1,pf2] <- sum( -post.cls.t.pf[,cls1,t1,pf1]*post.cls.t.pf[,cls2,t2,pf2] )/ (param$eta[cls1,t1,pf1]*param$eta[cls2,t2,pf2])
                }
              }
            }
          } 
        } 
      }
    }
  }
  eta.eta <- matrix(NA, eta.length, eta.length)
  for (t1 in 1:nt){
    for (t2 in 1:nt){
      for (pf1 in 1:npf){
        for (pf2 in 1:npf){
          c1 <- is.na(constraint$eta[,t1,pf1])
          c2 <- is.na(constraint$eta[,t2,pf2]) #### HERE
          nlvc1 <- sum(c1) ; nlvc2 <- sum(c2)
          if (nlvc1*nlvc2 != 0){
            const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) #### HERE
            const.2 <- cbind(diag(1, nlvc2-1), rep(-1, nlvc2-1))
            eta.eta[index.eta(t1, pf1)[which(c1)[-nlvc1]], index.eta(t2, pf2)[which(c2)[-nlvc2]]] <- const.1 %*% eta.eta.element[which(c1),which(c2),t1,t2,pf1,pf2] %*% t(const.1)
          } 
        }
      }
    }
  }
  etaid <- 0 
  for (col in 1:dim(eta.eta)[1]){
    colid <- is.na(eta.eta[,col]) == FALSE
    if (sum(colid) > 0){
      etaid <- c(etaid, col)      
    }
  }
  etaid <- etaid[-1]
  eta.eta <- eta.eta[etaid,etaid]
  
  eta.rho.element <- array(0, c(nlvc, nt, npf, P[2], max(nrs), nlvc, nt))  
  for (pf in 1:npf){
    for (t1 in 1:nt){
      for (t2 in 1:nt){
        if (t1 == t2){
          for (p in 1:P[2]){
            for (k in 1:nrs[p]){
              obs <- which(Y[,p,t,2] == k)
              for (cls1 in 1:nlvc){
                for (cls2 in 1:nlvc){
                  if (cls1 == cls2){
                    eta.rho.element[cls1,t1,pf,p,k,cls2,t2] <- sum( post.cls.t.pf[obs,cls1,t1,pf]*(1 - post.cls.t[obs,cls2,t2]) ) / (param$eta[cls1,t1,pf]*param$rho[p,k,cls2,t2]) 
                  } else {
                    eta.rho.element[cls1,t1,pf,p,k,cls2,t2] <- sum( -post.cls.t.pf[obs,cls1,t1,pf]*post.cls.t[obs,cls2,t2] ) / (param$eta[cls1,t1,pf]*param$rho[p,k,cls2,t2]) 
                  }
                }
              }
            }
          }
        } else {
          for (p in 1:P[2]){
            for (k in 1:nrs[p]){
              obs <- which(Y[,p,t,2] == k)
              for (cls1 in 1:nlvc){
                for (cls2 in 1:nlvc){
                  eta.rho.element[cls1,t1,pf,p,k,cls2,t2] <- sum(post.cls1.t1.cls2.t2.pf[obs,cls1,t1,cls2,t2,pf] - post.cls.t.pf[obs,cls1,t1,pf]*post.cls.t[obs,cls2,t2]) / (param$eta[cls1,t1,pf]*param$rho[p,k,cls2,t2]) 
                }
              }
            }
          }
        }
      }
    }
  }
  eta.rho <- matrix(NA, eta.length, rho.length) 
  if (param$rho.time == FALSE){
    for (pf in 1:npf){
      for (t1 in 1:nt){
        c1 <- is.na(constraint$eta[,t1,pf])
        nlvc1 <- sum(c1)
        for (t2 in 1:nt){
          for (cls in 1:nlvc){
            for (p in 1:P[2]){
              c2 <- is.na(constraint$rho[p,,cls,t2]) 
              nlvc2 <- sum(c2)
              if (nlvc1*nlvc2 != 0){
                const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) 
                const.2 <- cbind(diag(1, nlvc2-1), rep(-1, nlvc2-1))
                eta.rho[index.eta(t1, pf)[which(c1)[-nlvc1]], index.rho(p,cls,t2)[which(c2)[-nlvc2]]] <- const.1 %*% eta.rho.element[which(c1),t1,pf,p,which(c2),cls2,t2] %*% t(const.2)
              }    
            }
          }
        }
      }
    }  
  } else {
    for (pf in 1:npf){
      for (t1 in 1:nt){
        c1 <- is.na(constraint$eta[,t1,pf])
        nlvc1 <- sum(c1)
        for (cls in 1:nlvc){
          for (p in 1:P[2]){
            c2 <- is.na(constraint$rho[p,,cls,1]) 
            nlvc2 <- sum(c2)
            if (nlvc1*nlvc2 != 0){
              const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) 
              const.2 <- cbind(diag(1, nlvc2-1), rep(-1, nlvc2-1))
              eta.rho[index.eta(t1, pf)[which(c1)[-nlvc1]], index.rho(p,cls,1)[which(c2)[-nlvc2]]] <- const.1 %*% apply(eta.rho.element[which(c1),t1,pf,p,which(c2),cls,], c(1,2), sum) %*% t(const.2)
            }   
          }
        }
      }
    }  
  }
  etaid <- 0 
  for (row in 1:dim(eta.rho)[1]){
    id <- is.na(eta.rho[row,]) == FALSE
    if (sum(id) > 0){
      etaid <- c(etaid, row)      
    }
  }
  etaid <- etaid[-1]
  rhoid <- 0 
  for (row in 1:dim(eta.rho)[2]){
    id <- is.na(eta.rho[,row]) == FALSE
    if (sum(id) > 0){
      rhoid <- c(rhoid, row)      
    }
  }
  rhoid <- rhoid[-1]
  eta.rho <- eta.rho[etaid,rhoid]
  
  eta.eta <- matrix(NA, eta.length, eta.length)
  for (t1 in 1:nt){
    for (t2 in 1:nt){
      for (pf1 in 1:npf){
        for (pf2 in 1:npf){
          c1 <- is.na(constraint$eta[,t1,pf1])
          c2 <- is.na(constraint$eta[,t2,pf2]) #### HERE
          nlvc1 <- sum(c1) ; nlvc2 <- sum(c2)
          if (nlvc1*nlvc2 != 0){
            const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) #### HERE
            const.2 <- cbind(diag(1, nlvc2-1), rep(-1, nlvc2-1))
            eta.eta[index.eta(t1, pf1)[which(c1)[-nlvc1]], index.eta(t2, pf2)[which(c2)[-nlvc2]]] <- const.1 %*% eta.eta.element[which(c1),which(c2),t1,t2,pf1,pf2] %*% t(const.1)
          } 
        }
      }
    }
  }
  etaid <- 0 
  for (col in 1:dim(eta.eta)[1]){
    colid <- is.na(eta.eta[,col]) == FALSE
    if (sum(colid) > 0){
      etaid <- c(etaid, col)      
    }
  }
  etaid <- etaid[-1]
  eta.eta <- eta.eta[etaid,etaid]
  
  ## Hessian matrix: Rho-Rho block ##		
  rho.rho.element <- array(NA,c(P[2],max(nrs),nlvc,nt,P[2],max(nrs),nlvc,nt))
  for (t1 in 1:nt){
    for (t2 in 1:nt){ 
      if (t1 == t2){
        for (cls1 in 1:nlvc){
          for (cls2 in 1:nlvc){
            for (p1 in 1:P[2]){
              for (p2 in 1:P[2]){
                for (k1 in 1:nrs[p1]){
                  for (k2 in 1:nrs[p2]){
                    obs <- which(Y[,p1,t1,2] == k1 & Y[,p2,t2,2] == k2)
                    if (cls1 == cls2){
                      if (p1 == p2){
                        rho.rho.element[p1,k1,cls1,t1,p2,k2,cls2,t2] <- sum( -post.cls.t[obs,cls1,t1]*post.cls.t[obs,cls2,t2]) / (param$rho[p1,k1,cls1,t1]*param$rho[p2,k2,cls2,t2])
                      } else {
                        rho.rho.element[p1,k1,cls1,t1,p2,k2,cls2,t2] <- sum( post.cls.t[obs,cls1,t1]*(1 - post.cls.t[obs,cls2,t2])) / (param$rho[p1,k1,cls1,t1]*param$rho[p2,k2,cls2,t2])
                      }
                    } else {
                      rho.rho.element[p1,k1,cls1,t1,p2,k2,cls2,t2] <- sum( -post.cls.t[obs,cls1,t1]*post.cls.t[obs,cls2,t2]) / (param$rho[p1,k1,cls1,t1]*param$rho[p2,k2,cls2,t2])
                    } 
                  }
                }
              }
            }
          }
        }
      } else {
        for (cls1 in 1:nlvc){
          for (cls2 in 1:nlvc){
            for (p1 in 1:P[2]){
              for (p2 in 1:P[2]){
                for (k1 in 1:nrs[p1]){
                  for (k2 in 1:nrs[p2]){
                    obs <- which(Y[,p1,t1,2] == k1 & Y[,p2,t2,2] == k2)
                    rho.rho.element[p1,k1,cls1,t1,p2,k2,cls2,t2] <- sum( post.cls1.t1.cls2.t2[obs,cls1,t1,cls2,t2] - post.cls.t[obs,cls1,t1]*post.cls.t[obs,cls2,t2] ) / (param$rho[p1,k1,cls1,t1]*param$rho[p2,k2,cls2,t2]) 
                  }
                }
              }
            }
          }
        }
      }
    }  
  }
  rho.rho <- matrix(NA, rho.length, rho.length)
  if (param$rho.time == FALSE){
    for (t1 in 1:nt){
      for (t2 in 1:nt){
        for (p1 in 1:P[2]){     
          for (p2 in 1:P[2]){
            for (cls1 in 1:nlvc){
              for (cls2 in 1:nlvc){
                c1 <- is.na(constraint$rho[p1,,cls1,t1])
                c2 <- is.na(constraint$rho[p2,,cls2,t2]) 
                nlvc1 <- sum(c1) ; nlvc2 <- sum(c2)
                if (nlvc1*nlvc2 != 0){
                  const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) 
                  const.2 <- cbind(diag(1, nlvc2-1), rep(-1, nlvc2-1))
                  rho.rho[index.rho(p1,cls1,t1)[which(c1)[-nlvc1]], index.rho(p2,cls2,t2)[which(c2)[-nlvc2]]] <- const.1 %*% rho.rho.element[p1,which(c1),cls1,t1,p2,which(c2),cls2,t2] %*% t(const.2)         
                }        
              }
            } 
          }
        }
      }
    }
  } else {
    for (p1 in 1:P[2]){     
      for (p2 in 1:P[2]){
        for (cls1 in 1:nlvc){
          for (cls2 in 1:nlvc){
            c1 <- is.na(constraint$rho[p1,,cls1,t1])
            c2 <- is.na(constraint$rho[p2,,cls2,t2]) 
            nlvc1 <- sum(c1) ; nlvc2 <- sum(c2)
            if (nlvc1*nlvc2 != 0){
              const.1 <- cbind(diag(1, nlvc1-1), rep(-1, nlvc1-1)) 
              const.2 <- cbind(diag(1, nlvc2-1), rep(-1, nlvc2-1))
              rho.rho[index.rho(p1,cls1,1)[which(c1)[-nlvc1]], index.rho(p2,cls2,1)[which(c2)[-nlvc2]]] <- const.1 %*% apply(rho.rho.element[p1,which(c1),cls1,,p2,which(c2),cls2,], c(1,3), sum) %*% t(const.2)         
            }   
          }
        }
      }
    }
  }
  rhoid <- 0 
  for (row in 1:dim(rho.rho)[2]){
    id <- is.na(rho.rho[,row]) == FALSE
    if (sum(id) > 0){
      rhoid <- c(rhoid, row)      
    }
  }
  rhoid <- rhoid[-1]
  rho.rho <- rho.rho[rhoid,rhoid]
  
  output <- list()
  output$score <- score
  output$redflag <- FALSE
  
  ## Dimension check ##
  rho.rho.d <- dim(rho.rho)[1]
  rho.mu.r <- dim(rho.mu)[1]
  eta.rho.c <- dim(eta.rho)[2]
  if (ncov == 0){
    prop.rho.c <- dim(gamma.rho)[2]
  } else{
    prop.rho.c <- dim(beta.rho)[2]
  }
  c1 <- rho.rho.d != rho.mu.r # Must be false
  c2 <- rho.mu.r != eta.rho.c # Must be false
  c3 <- eta.rho.c != prop.rho.c # Must be false
  if (c1 + c2 + c3 > 0){ # at least one mismatch
    output$redflag <- TRUE
  }
  eta.eta.d <- dim(eta.eta)[1]
  eta.mu.r <- dim(eta.mu)[1]
  eta.rho.r <- dim(eta.rho)[1]
  if (ncov == 0){
    prop.eta.c <- dim(gamma.eta)[2]
  } else{
    prop.eta.c <- dim(beta.eta)[2]
  }
  c1 <- eta.eta.d != eta.mu.r # Must be false
  c2 <- eta.mu.r != eta.rho.r # Must be false
  c3 <- eta.rho.r != prop.eta.c # Must be false
  if (c1 + c2 + c3 > 0){ # at least one mismatch
    output$redflag <- TRUE
  }
  if (output$redflag == FALSE){ # Return result only if there is no mismatch
    if (ncov == 0){
      output$Hessian <- rbind(cbind(gamma.gamma, gamma.eta, gamma.mu, gamma.rho),
                              cbind(t(gamma.eta), eta.eta, eta.mu, eta.rho),
                              cbind(t(gamma.mu), t(eta.mu), mu.mu, t(rho.mu)),
                              cbind(t(gamma.rho), t(eta.rho), rho.mu, rho.rho))
      output$Hessian2$prop.prop <- gamma.gamma
    } else {
      output$Hessian <- rbind(cbind(beta.beta, beta.eta, beta.mu, beta.rho),
                              cbind(t(beta.eta), eta.eta, eta.mu, eta.rho),
                              cbind(t(beta.mu), t(eta.mu), mu.mu, t(rho.mu)),
                              cbind(t(beta.rho), t(eta.rho), rho.mu, rho.rho))
      output$Hessian2$prop.prop <- beta.beta
    }
    output$Hessian2$eta.eta <- eta.eta
    output$Hessian2$mu.mu <- mu.mu
    output$Hessian2$rho.rho <- rho.rho
  } else{
    output$Hessian <- "Invalid: please adjust constraint"
  }
  return(output)
}

MixLCPA.coverage <- function(N, param, X = NULL, model, constraint = NULL, nrep = 250, seed = 0){
  N <- N
  param <- param
  model <- model 
  if (is.null(constraint) == TRUE){
    constraint <- list()
    constraint$mu <- array(NA,c(model$P[1], model$nlvc, model$nt))
    constraint$rho <- array(NA,c(model$P[2], max(model$nrs), model$nlvc, model$nt))
    constraint$eta <- array(NA,c(model$nlvc, model$nt, model$npf))
    constraint$prop <- rep(NA, model$npf)
    constraint$beta <- matrix(NA, model$ncov + 1, model$npf)
  } else {
    constraint <- constraint
  }
  max.iter <- model$max.iter
  nrep <- nrep
  ncovt <- model$ncovt
  ncov <- model$ncov
  X <- X
  if (ncov >0){
    index.beta <- function(pf){
      pf <- pf
      tt <- 1:(ncov + 1) 
      pf.effect <- (ncov + 1) * (pf - 1)
      value <- tt + pf.effect
      return(value)  
    }
  }
  P <- model$P
  nlvc <- model$nlvc 
  nrs <- model$nrs
  nt <- model$nt
  npf <- model$npf
  mean <- param$mu
  sigma <- param$sigma 
  if (is.null(constraint) == TRUE){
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
    prop.length <- (ncov + 1) * (npf - 1) 
    if (is.null(param$alpha) == TRUE){
      eta.length <- (nlvc - 1) * nt * npf
    } else {
      eta.length <- (ncovt + 1) * (nlvc - 1) * nt * npf
    }  
    num.param <- prop.length + eta.length + mu.length + rho.length
  } else {
    constraint <- constraint
    rho.length <- 0
    if (param$rho.time == FALSE){
      for (t in 1:nt){
        for (cls in 1:nlvc){
          for (p in 1:P[2]){
            aa <- sum(is.na(constraint$rho[p,,cls,t]))
            rho.length <- rho.length + aa - 1 
          }
        }
      }
    } else { 
      for (cls in 1:nlvc){
        for (p in 1:P[2]){
          aa <- sum(is.na(constraint$rho[p,,cls,1]))
          if (aa !=0 ){
            rho.length <- rho.length + aa - 1 
          }
        }
      }
    } 
    eta.length <- 0
    for (pf in 1:npf){
      for (t in 1:nt){
        aa <- sum(is.na(constraint$eta[,t,pf]))
        if (aa !=0 ){
          eta.length <- eta.length + aa - 1 
        }   
      }
    }
    if (param$mu.time == TRUE){
      mu.length <- dim(param$mu)[1]*nlvc
    } else { 
      mu.length <- dim(param$mu)[1]*nlvc * nt
    } 
    prop.length <- (ncov + 1) * (npf - 1) 
    num.param <- prop.length + eta.length + mu.length + rho.length
  }
  prop.index <- 1:((npf - 1)*(ncov + 1))
  eta.index <- length(prop.index) + 1:eta.length
  mu.index <- length(prop.index) + length(eta.index) + 1:mu.length
  rho.index <- length(prop.index) + length(eta.index) + length(mu.index) + 1:rho.length
  
  # Index fuctions 
  index.prop <- 1:(npf-1) 
  index.mu <- function(cls,t){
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
  param.invert <- function(param, constraint = NULL){
    param <- param
    if (is.null(constraint) == TRUE){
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
      prop.length <- (ncov + 1) * (npf - 1) 
      if (is.null(param$alpha) == TRUE){
        eta.length <- (nlvc - 1) * nt * npf
      } else {
        eta.length <- (ncovt + 1) * (nlvc - 1) * nt * npf
      }  
      num.param <- prop.length + eta.length + mu.length + rho.length
      theta <- rep(NA, num.param)
      if (ncov == 0){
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
          for (cls in 1:nlvc){
            theta[prop.length + eta.length + index.mu(cls,t)] <- param$mu[,cls,t]
          }
        } 
      } else {
        for (p in 1:P[1]){
          for (cls in 1:nlvc){
            theta[prop.length + eta.length + index.mu(cls,1)] <- param$mu[,cls,1]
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
    } else {
      constraint <- constraint
      rho.length <- 0
      if (param$rho.time == FALSE){
        for (t in 1:nt){
          for (cls in 1:nlvc){
            for (p in 1:P[2]){
              aa <- sum(is.na(constraint$rho[p,,cls,t]))
              rho.length <- rho.length + aa - 1 
            }
          }
        }
      } else { 
        for (cls in 1:nlvc){
          for (p in 1:P[2]){
            aa <- sum(is.na(constraint$rho[p,,cls,1]))
            if (aa !=0 ){
              rho.length <- rho.length + aa - 1 
            }
          }
        }
      } 
      eta.length <- 0
      for (pf in 1:npf){
        for (t in 1:nt){
          aa <- sum(is.na(constraint$eta[,t,pf]))
          if (aa !=0 ){
            eta.length <- eta.length + aa - 1 
          }   
        }
      }
      if (param$mu.time == TRUE){
        mu.length <- dim(param$mu)[1]*nlvc
      } else { 
        mu.length <- dim(param$mu)[1]*nlvc * nt
      } 
      prop.length <- (ncov + 1) * (npf - 1) 
      num.param <- prop.length + eta.length + mu.length + rho.length
      if (ncov == 0){
        prop.vec <- param$prop[2:npf]
      } else {
        prop.vec <- 0
        for (pf in 2:npf){
          prop.vec <- c(prop.vec, param$beta[,pf])
        }
        prop.vec <- prop.vec[-1]
      }
      eta.vector <- 0
      for (pf in 1:npf){
        for (t in 1:nt){
          id <- is.na(constraint$eta[,t,pf])
          if (sum(id) > 0){
            eta.vector <- c(eta.vector, param$eta[which(id)[-sum(id)],t,pf])
          }
        }
      }
      eta.vector <- eta.vector[-1]
      if (param$mu.time == FALSE){
        mu.vector <- as.vector(param$mu)
      } else {
        mu.vector <- as.vector(param$mu[,,1])
      }
      rho.vector <- 0
      if (param$rho.time == FALSE){
        for (t in 1:nt){
          for (cls in 1:nlvc){
            for (p in 1:P[2]){
              id <- is.na(constraint$rho[p,1:nrs[p],cls,t])
              if (sum(id) > 0){
                rho.vector <- c(rho.vector, param$rho[p,which(id)[-sum(id)],cls,t])
              }
            } 
          }
        } 
      } else {
        for (cls in 1:nlvc){
          for (p in 1:P[2]){
            id <- is.na(constraint$rho[p,1:nrs[p],cls,1])
            if (sum(id) > 0){
              rho.vector <- c(rho.vector, param$rho[p,which(id)[-sum(id)],cls,1])
            }
          } 
        }
      }
      rho.vector <- rho.vector[-1]
      theta <- c(prop.vec, eta.vector, mu.vector, rho.vector)
    }
    return(theta)
  }
  true.val <- param.invert(param, constraint)
  param.mat <- coverage.mat <- matrix(0, nrep, num.param)
  rep <- 1
  seed  <- seed
  while (rep != nrep + 1){
    cat(rep,'th coverage calculation starts','\n')
    set.seed(rep + seed)
    dat <- MixLCPA.generate.data(N, X = NULL, Xt = NULL, param)
    Y <- dat$Y
    Xind <- dat$X
    tmp1 <- MixLCPA.EM.iteration(Y, X = Xind, Xt = NULL, param, model, constraint)
    if (tmp1$redflag == FALSE){
      tmp <- MixLCPA.Hessian(Y, X = Xind, tmp1$param, model, constraint) 
      if (tmp$redflag == FALSE){ # Error due to boundary solution
        if (singularity(-tmp$Hessian) == FALSE){
          S <- solve(-tmp$Hessian)
          se <- sqrt(diag(S))
          param.mat[rep,] <- param.invert(tmp1$param, constraint)
          coverage.mat[rep,] <- abs(param.mat[rep,] - true.val)/se <= 1.96
          cat('Success!!','\n')
          rep <- rep + 1
        } else {
          cat('Coverage calculation at', rep,'th sample fail','\n')
          seed <- seed + 1
        }
      } else {
        cat('Model fit', rep,'th sample fail','\n')
        seed <- seed + 1
      }  
    } else{
      cat('Model fit', rep,'th sample fail','\n')
      seed <- seed + 1
    }
  }
  output <- list()
  output$param.mat <- param.mat 
  output$ave.param <- apply(param.mat, 2, mean) 
  output$coverage <- apply(coverage.mat, 2, mean) 
  output$SD <- sqrt(apply(param.mat, 2, var))
  output$RMSE <- sqrt(apply((param.mat - matrix(true.val, dim(param.mat)[1], dim(param.mat)[2], byrow=TRUE))^2, 2, mean))
  output$Sbias <- (apply(param.mat, 2, mean) - true.val) / output$SD
  return(output)
}


#############################
###### REAL DATA FUNCTION ###
#############################

MixedLCA.data.set <- function(data, time, id, classes, profiles, continuous_variables,
                              categorical_variables, categories, predictors,
                              preddata, stopcrit, reps, iters){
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
  model$nt<-max(table(data[id]))
  
  Y_cont <-data[,c(time,continuous_variables)]
  Y_cat <- data[,c(time,categorical_variables)]
  
  Y <- array(0, c(N, max(model$P), model$nt, 2))
  
  for (i in 1:model$nt) {
    Y[,1:(model$P[1]), i, 1] <- as.matrix(Y_cont[Y_cont[[time]] == i, continuous_variables])
    Y[,1:(model$P[2]), i, 2] <- as.matrix(Y_cat[Y_cat[[time]] == i, categorical_variables])
  }
  
  if(is.null(predictors)) { 
    X <- NULL
    model$ncov <- 0
  } else{
    preds <- as.matrix(preddata[,predictors])
    ones <-  array(1, N)
    X <- cbind(ones,preds)
    model$ncov <- dim(X)[2] - 1
  }
  
  output <- list(Y=Y, X=X, model=model)
  return(output)
  
}



