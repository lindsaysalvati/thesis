#####simulation testings########

rm(list=ls())
# Specify the details of the model 
model <- list()
model$nt <- 3 #number of time periods
model$P <- c(3,4) # Three continuous, four categorical outcomes
model$nrs <- c(2,2,2,2) # Four "binary" outcomes
model$nlvc <- 4 # Number of latent classes 
model$npf <- 2 # Number of latent trajectories
model$max.iter <- 100 # Number of iterations per starting value
model$nrep <- 300 # Number of starting values
model$ncov <- 1 # Number of covariate - usually 0 in this step
model$ncovt <- 0 # Number of time-varying covariates -> 0 for all MLCPA analyses
model$eps <- 1/100000 # Convergence criterion

# Generate parameters for data generation
P <- c(3,4)
nt <- 3
nlvc <- 4 # number of classes for continuous and categorical outcomes
nrs <- c(2,2,2,2)
npf <- 2 # number of latent trajectory group
N <- 1000
eps <- 1/100000

param <- list()
param$mu <- array(c(1,0,0, -1,0,0, 0,1,1, 0,1,-1, 0,-1,1, 1,0,1), c(P[1], nlvc, nt))
param$mu <- param$mu*4
param$sigma <- array(0,c(P[1],P[1],nlvc,nt))
param$sigma[,,1,] <- diag(1,P[1])
param$sigma[,,2,] <- diag(2,P[1])
param$sigma[,,3,] <- diag(3,P[1])
param$sigma[,,4,] <- diag(4,P[1])
param$rho <- array(c(.9,.9,.1,.1, .1,.1,.9,.9,
                     .1,.1,.9,.9, .9,.9,.1,.1), c(P[2],max(nrs),nlvc,nt))


#Scenario : Strong Distinction 
param$eta <- array(0,c(nlvc,nt,npf))
param$eta[1:nlvc,,1] <- matrix(c(0.7,0.1,0.1,0.1, 0.1,0.1,0.7,0.1, 0.1,0.1,0.1,0.7),nlvc,nt)
param$eta[1:nlvc,,2] <- matrix(c(0.1,0.1,0.7,0.1, 0.1,0.7,0.1,0.1, 0.7,0.1,0.1,0.1),nlvc,nt)

#weaker distinction:
#param$eta[1:nlvc,,1] <- matrix(c(0.2,0.1,0.2,0.5, 0.5,0.2,0.1,0.2, 0.2,0.5,0.2,0.1),nlvc,nt)
#param$eta[1:nlvc,,2] <- matrix(c(0.1,0.2,0.5,0.2, 0.2,0.1,0.2,0.5, 0.5,0.2,0.1,0.2),nlvc,nt)


#Scenario : Equal Profiles
param$prop <- rep(1/npf, npf)

#Unequal Profiles:
#param$prop <- c(0.3,0.7)


##how to include covariates: 
X <- matrix(1,N,2)
X[,2] <- rnorm(N,1,1)  
#X <- NULL 

if (is.null(X) == TRUE){ 
  ncov <- 0
} else {
  ncov <- dim(X)[2] - 1
  param$beta <- matrix(c(0,0,-1,1),ncov+1,npf)
  #param$beta <- matrix(c(0,0,-1,2),ncov+1,npf) unequal profiles
} 

param$mu[,,-1] <- param$mu[,,1]
param$rho.time <- TRUE
param$mu.time <- TRUE
param$sigma.time <- FALSE


##need to specify no time varying covariates
Xt <- NULL 
ncovt <- 0


# Load functions #
source("mixedlcpa.R")
#source("/restricted/projectnb/thesisls/lrsalv/lrs_thesis/LCPA for Mixed Outcomes (project 1)/mixedlcpa.R")
param1.1000 <- MixLCPA.coverage2(N, param, model, nrep = 300)
#save.image('MixedLCPA_simulation_param1.1000.cov.RData')

#can now vary sample size and rerun
N <- 500
N <- 250



