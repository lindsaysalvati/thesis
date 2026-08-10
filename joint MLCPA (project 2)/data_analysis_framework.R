#####0. Load Libraries ########
library(dplyr)
library(survival)

#####1.Load source function ########
source("joint_mlcpa.R")

#####2. Data Set up@ #############

#for detailed explanation see read me

data=nacc_longs_clean #longitudinal data name
time="NACCVNUM" #variable that represents time in your data
id="NACCID" #id variable name
classes=4 #number of classes
profiles=3 #number of profiles
continuous_variables=c("ANIMALS","CRFTURS_new","DIGBACCT_new","TRAILB","TRAILA") #names of continuous vars
categorical_variables=c("LIPID_status","BMI_cat","comp_depression","DIAB_status") #names of cat vars
categories=c(3,3,2,2) #levels of each categorical variable
x_predictors=c("SEX","NACCAGEB") #names of logistic regression variables
x_preddata=nacc_covariates_clean #data with the logistic regression variables
surv_data=nacc_tte_clean #data with the survival variables
tte = c("time_to_event") #name of time to event variable
event=c("event_status") #name of event variable
surv_predictors= c("SEX","RACE","EDUC","NACCFAM","NACCAGEB","NACCNE4S") #survival covariates
surv_preddata= nacc_covariates_clean #data with the covariates 
stopcrit=1/10000 
reps =100
iters =500 

setup <- MixedLCA.data.set.surv(data, time, id, classes, profiles, continuous_variables,
                                categorical_variables, categories, x_predictors,
                                x_preddata, tte, surv_predictors=surv_predictors, surv_preddata=surv_preddata, stopcrit, reps, iters)
Y = setup$Y
model = setup$model
W = setup$W
X= setup$X

# Unpack model variables into the global environment for the helper functions
nlvc <- model$nlvc
nt <- model$nt
npf <- model$npf
P <- model$P
nrs <- model$nrs
ncov <- model$ncov
nsurvcov <- model$nsurvcov


#3.#### Running the Model ##########

#### Step A: Try Initial Values

inival <-  MixLCPA.ran.start.surv(Y, model)
  
#### Step B: Try EM Iteration (only if inival succeeded)


fit <-
      Surv.MixLCPA.EM.iteration(
        Y = setup$Y, 
        X = NULL, 
        W = NULL, 
        param = try_inival, 
        model = setup$model
      )
      
#note: 
#if using covariates initialize them & run again 
params$delta <- array(0, dim = c(nsurvcov,npf))
params$beta <- array(0, dim = c((ncov+1),npf))

#if doing a grid search, it is helpful to save the BICs from each run in a summary table.
summary_row <- data.frame(
    Classes = run_nlvc,
    Profiles = run_npf,
    LogLikelihood = fit$loglik,
    BIC = fit$BIC
  )

### output parameters
fit$param$delta 
fit$param$beta
fit$param$lambda0
fit$param$eta
fit$param$prop
fit$param$rho
fit$param$mu
