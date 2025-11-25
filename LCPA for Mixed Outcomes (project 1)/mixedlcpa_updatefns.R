###this code is the same as our original EM function, except we have constraints in order to reduce dimensionality
##when we know some params should = 0 we force them to be, so there are less params to estimate


MixLCPA.EM.update <- function(Y, X, Xt, param, model,constraint){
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
  # if (P[2] > 1){ #get length of each cat variable
  #   nrs <- apply(param$rho[,,1,1] > 0, 1, sum) #apply sum counts how many probs > 0
  # } else { # so if there was a categorical variable with only 2 levels but others with 4, the 2 level would only have probs in 1,2 and 3,4 would be 0
  #   nrs <- length(param$rho[,,1,1])
  # } 
  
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
  param.invert <- function(param){
    if (ncov > 0){
      index.beta <- function(pf){
        pf <- pf
        tt <- 1:(ncov + 1) 
        pf.effect <- (ncov + 1) * (pf - 1)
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
    if (is.null(param$alpha) == TRUE){
      eta.length <- (nlvc - 1) * nt * npf
    } else {
      eta.length <- (ncovt + 1) * (nlvc - 1) * nt * npf
    }  
    num.param <- prop.length + eta.length + mu.length + rho.length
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
            theta[prop.length + eta.length + index.mu(cls,t)] <- param$mu[,cls,t]
          } 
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
      new.param <- param
      new.param$beta.hessian <- beta.beta
      output$singular <- singular.test
    }
  }
  for (t in 1:nt){
    for (pf in 1:npf){
      for (cls in 1:nlvc){
        ##adding in constraint for eta
        #only update if constraint = NA & make sure they sum to 1
        if(is.na(constraint$eta[cls,t,pf]) == TRUE){
          new.param$eta[cls,t,pf] <- sum(theta.pf.cls.t[,cls,t,pf]) / sum(theta.pf[,pf]) #sum theta_u_ct / sum theta_u
        } else{new.param$eta[cls,t,pf] <- param$eta[cls,t,pf] 
        }
      }
      ## Normalize eta so column sums to 1 (if needed)
      new.param$eta[, t, pf] <- new.param$eta[, t, pf] / sum(new.param$eta[, t, pf])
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
        #only estimate if constraint = NA
        if(is.na(constraint$rho[p,k,cls,1]) == TRUE){
          new.param$rho[p,k,cls,] <- sum(tmp.rho.numo[p,k,cls,]) / sum(theta.cls[,cls]) #sum of sum over time whih is theta.cls
        } else{
          new.param$rho[p,k,cls,] <- param$rho[p,k,cls,] 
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
  output$param <- new.param
  output$loglik <- loglik   
  output$score <- score
  output$theta.pf.cls.t <- theta.pf.cls.t
  output$theta.pf <- theta.pf
  return(output)
}


MixLCPA.EM.iteration.update <- function(Y, X, Xt, param, model, constraint){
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
  param.invert <- function(param){
    if (is.null(param$beta) == TRUE){
      ncov <- 0
    } else {
      ncov <- dim(param$beta)[1] - 1
      index.beta <- function(pf){
        pf <- pf
        tt <- 1:(ncov + 1) 
        pf.effect <- (ncov + 1) * (pf - 1)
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
    if (is.null(param$alpha) == TRUE){
      eta.length <- (nlvc - 1) * nt * npf
    } else {
      eta.length <- (ncovt + 1) * (nlvc - 1) * nt * npf
    }  
    num.param <- prop.length + eta.length + mu.length + rho.length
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
            theta[prop.length + eta.length + index.mu(cls,t)] <- param$mu[,cls,t]
          } 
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
    return(theta)
  }
  output$redflag <- FALSE  
  while (dif >= eps & iter != (max.iter + 1)){
    tmp <- MixLCPA.EM.update(Y, X, Xt, param, model,constraint)
    if (tmp$singular == TRUE){
      new.param <- param  
      break
    } else {
      new.param <- tmp$param
      new.loglik <- tmp$loglik 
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