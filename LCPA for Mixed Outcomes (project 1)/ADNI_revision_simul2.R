#simulation testings: 
#case one original parameters

rm(list = ls()[!ls() %in% c("dat", "Y", "param.true")])
source('mixedlcpa_lrs_v110526.R')
save.image("ADNI_revision_111126.RData")

N <- dim(Y)[1]
model <- list()
model$P <- c(4,3)
model$nrs <- c(2,2,2) 
model$nlvc <- 5
model$npf <- 6
model$nt <- 6
model$ncov <- 2
model$ncovt <- 0
model$eps <- 1/100000
model$max.iter <- 200

constraint <- list()
constraint$rho <- array(NA,c(model$nsi,max(model$nrs),model$nlvc,1,model$nt))
constraint$eta <- array(NA,c(max(model$nlvc),1,model$nt,model$npf))
constraint$gamma <- rep(NA,model$npf) 
ran.restrict<- list()
ran.restrict$rho <- NULL
ran.restrict$eta <- NULL
ran.restrict$gamma <- NULL

best <- MLCPA.ran.start.function(response = Y2, model, constraint, ran.restrict, nstart = 50, niter = 50)
best2 <- best 
best2$rho <- array(NA,c(model$nsi,max(model$nrs),model$nlvc,1,model$nt))
best2$rho[,,,1,] <- best$rho
best2$eta <- array(NA,c(max(model$nlvc),1,model$nt,model$npf))
best2$eta[,1,,] <- best$eta 
mod.56 <- MLCPA.RE.iteration(response = Y2, X = NULL, Xt = NULL, model, best2, constraint)
save.image("QLE_Analysis.RData")


param <- param.true
constraint <- param
constraint$mu <- array(NA,c(model$P[1], model$nlvc, model$nt))
constraint$rho <- array(NA,c(model$P[2], max(model$nrs), model$nlvc, model$nt))
constraint$eta <- array(NA,c(model$nlvc, model$nt, model$npf))
constraint$prop <- rep(NA, model$npf)
constraint$beta <- matrix(NA, model$ncov + 1, model$npf)

constraint$eta[1,,1] <- 1
constraint$eta[2,,1] <- 0
constraint$eta[3,,1] <- 0
constraint$eta[4,,1] <- 0
constraint$eta[5,,1] <- 0
constraint$eta[1,,2] <- 0
constraint$eta[2,,2] <- 1
constraint$eta[3,,2] <- 0
constraint$eta[4,,2] <- 0
constraint$eta[5,,2] <- 0
constraint$eta[1,,3] <- 0
constraint$eta[2,,3] <- 0
constraint$eta[3,,3] <- 1
constraint$eta[4,,3] <- 0
constraint$eta[5,,3] <- 0
constraint$eta[1,,4] <- 0
constraint$eta[2,,4] <- 0
constraint$eta[3,3:6,4] <- 0
constraint$eta[4,3:5,4] <- 1
constraint$eta[5,1:5,4] <- 0

constraint$eta[1,,5] <- 0
constraint$eta[2,,5] <- 0
constraint$eta[3,,5] <- 0
constraint$eta[4,1:3,5] <- 1 ; constraint$eta[4,c(5,6),5] <- 0
constraint$eta[5,1:3,5] <- 0 ; constraint$eta[5,5:6,5] <- 1

constraint$eta[1,,6] <- 0
constraint$eta[2,,6] <- 0
constraint$eta[3,3:6,6] <- 0
constraint$eta[4,,6] <- 0
constraint$eta[5,3:6,6] <- 1

constraint$rho[2,,2,] <- c(0,1)
constraint$rho[2,,3,] <- c(0,1)
constraint$rho[3,,5,] <- c(0,1)

  ## TRUE simulation setup ##
param$eta <- round(param$eta,2)
param$eta[,,1] <- constraint$eta[,,1]
param$eta[,,2] <- constraint$eta[,,2]
param$eta[,,3] <- constraint$eta[,,3]
param$eta[1,1,4] <- 0
param$eta[3:4,3:4,4] <- c(0,1,0,1)
param$eta[3:5,6,4] <- c(0.0,0.9,0.1)
param$eta[3:4,2:3,5] <- c(0,1,0,1)
param$eta[4:5,4,5] <- c(0.2,0.8)

param$rho <- round(param$rho,2)
param$mu <- round(param$mu,2)
param$sigma <- round(param$sigma,3)
param$prop <- round(param$prop,3)
param$beta <- round(param$beta,2)

## Temporarily simulate X ##
set.seed(1)
Xid <- matrix(1,N,model$ncov + 1)
Xid[,2] <- round(runif(N,-30,30), 0)  
Xid[,3] <- rbinom(N,1,0.5)

Xt <- NULL 
model$ncovt <- 0
source('mixedlcpa_lrs_v110526.R')
P <- model$P
nlvc <- model$nlvc 
nrs <- model$nrs
nt <- model$nt
npf <- model$npf
mean <- param$mu
sigma <- param$sigma 
ncov <- model$ncov
ncovt <- model$ncovt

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
seed  <- 1
nrep <- 1000
true.val <- param.invert(param, constraint)
num.param <- length(true.val)
param.mat <- coverage.mat <- matrix(0, nrep, num.param)
rep <- 1
while (rep != nrep + 1){
  cat(rep,'th coverage calculation starts','\n')
  set.seed(rep + seed) 
  dat <- MixLCPA.generate.data(N, X = NULL, Xt = NULL, param)
  Y <- dat$Y 
  Xind <- dat$X
  # generate MAR missingness based on X 
  for (t in 2:nt){
    Xy <- 5 - 0.8*t 
    Py <- exp(Xy) / (1 + exp(Xy))
    tmp <- rbinom(N, 1, Py)
    id <- which(tmp == 1)
    idd <- sample(id, floor(sum(tmp == 1)/2), replace = FALSE)
    Y[idd,,t,1] <- NA
    Y[setdiff(id, idd),,t,2] <- NA
  }
  tmp1 <- MixLCPA.EM.iteration(Y, X = Xind, Xt = NULL, param, model, constraint)
  if (tmp1$redflag == FALSE){
    tmp <- MixLCPA.Hessian(Y, X = Xind, tmp1$param, model, constraint) 
    save.image("ADNI_revision_111626.RData")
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
      cat('Hessian Beta at', rep,'th sample fail','\n')
      seed <- seed + 1
    }  
  } else{
    cat('Error due to boundary solution at', rep,'th sample fail','\n')
    seed <- seed + 1
  }
}
save.image("ADNI_revision_112926.RData")
apply(coverage.mat, 2, mean)
RMSE <- sqrt(apply((param.mat - matrix(true.val, dim(param.mat)[1], dim(param.mat)[2], byrow=TRUE))^2, 2, mean))



