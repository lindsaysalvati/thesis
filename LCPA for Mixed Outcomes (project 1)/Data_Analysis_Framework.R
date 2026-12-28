##Real Data Analysis Framework###

#####Step 1#### 

#Load necessary libraries
library(dplyr)
library(mvtnorm)
library(MASS)
library(ggplot2)
library(reshape2)
library(knitr)
library(kableExtra)
library(tidyr)

#Load Data 

#data <- adni (need to have access to adni data)

# ---- Inputs required to run MixedLCA.data.set ----
classes <- # input number of classes here 
profiles <- # input number of profiles here


# Continuous indicator variables used in the mixed LCA model
continuous_variables <- c("PHC_MEM","PHC_EXF","PHC_LAN","PHC_VSP")

# Categorical indicator variables used in the model
categorical_variables <- c("BP_cat","BMI_cat","CDR_cat")

# Number of categories for each categorical variable (in the same order)
categories <- c(2, 2, 2)

# Subject-level ID variable
id <- "PTID"

# Convergence stopping criterion for the EM algorithm
stopcrit <- 1/10000

# Number of random starting values for initialization
reps <- 100

# Maximum number of EM iterations
iters <- 500

# Extract and sort all observed time points
allbins <- sort(unique(data$month_num))

# Create an integer time index based on month_num
data <- data %>%
  mutate(time = as.integer(factor(month_num, levels = allbins, ordered = TRUE)))

# Name of the time variable used in the model
time <- "time"

# Create the mixed LCA dataset object
dat <- MixedLCA.data.set(
  data, time, id, classes, profiles,
  continuous_variables, categorical_variables,
  categories, predictors = NULL, preddata = NULL,
  stopcrit, reps, iters
)

# Extract components returned by MixedLCA.data.set
Y <- dat$Y      # outcome array (continuous + categorical indicators)
model <- dat$model  # model structure and settings
X <- dat$X      # predictor matrix (empty when predictors = NULL)


# Load the MixedLCPA functions
source("mixedlcpa.R")
#source("/restricted/projectnb/thesisls/lrsalv/lrs_thesis/LCPA for Mixed Outcomes (project 1)/mixedlcpa.R")

#Run model for specified number of classes and profiles

# Initialize model parameters
param <- MixLCPA.ran.start(Y, model)

# Set model controls
model$max.iter <- 500
model$eps <- 1/100000

# Fit model
final <- MixLCPA.EM.iteration(
  Y = Y,
  X = NULL,
  Xt = NULL,
  param = param,
  model = model
)

# Save summary results
out <- data.frame(
  Classes = classes,
  Profiles = profiles,
  BIC = final$BIC,
  LogLik = final$loglik
)

fname <- sprintf("ADNI_result_classes%d_profiles%d.csv", classes, profiles)
write.csv(out, fname, row.names = FALSE)

# Save full R objects
rdata_name <- sprintf("ADNI_result_classes%d_profiles%d.RData", classes, profiles)
save(final, dat, Y, X, model, param, file = rdata_name)

#we want to run this for different number of classes and profiles to pick the best model based on BIC

####### Step 2 #############

#we have chosen "ADNI_result_classes5_profiles6.RData"
#load("ADNI_result_classes5_profiles6.RData")
#we want to extract all relevant parameters to use as starting points & force zeros to be zero

old_mu<-param$mu
new_mu<-array(0,dim=dim(old_mu))
new_mu[,1,] <- old_mu[,5,]
new_mu[,2,] <- old_mu[,3,]
new_mu[,3,] <- old_mu[,2,]
new_mu[,4,] <- old_mu[,1,]
new_mu[,5,] <- old_mu[,4,]
new_mu

#dimensions of sigma are [var,var,cls,t]
old_sigma<-param$sigma
new_sigma<-array(0,dim=dim(old_sigma))
new_sigma[,,1,] <- old_sigma[,,5,]
new_sigma[,,2,] <- old_sigma[,,3,]
new_sigma[,,3,] <- old_sigma[,,2,]
new_sigma[,,4,] <- old_sigma[,,1,]
new_sigma[,,5,] <- old_sigma[,,4,]
new_sigma


old_rho<-round(param$rho,4)
new_rho<-array(0,dim=dim(old_rho))
#dimensions of rho are [var,r_p,cls,t]
new_rho[,,1,] <- old_rho[,,5,]
new_rho[,,2,] <- old_rho[,,3,]
new_rho[,,3,] <- old_rho[,,2,]
new_rho[,,4,] <- old_rho[,,1,]
new_rho[,,5,] <- old_rho[,,4,]
new_rho

old_eta <- round(param$eta,4)
new_eta <- array(0, dim=dim(old_eta))
#dimensions of eta are [cls,time,profile]

new_eta[1,,] <- old_eta[5,,]
new_eta[2,,] <- old_eta[3,,]
new_eta[3,,] <- old_eta[2,,]
new_eta[4,,] <- old_eta[1,,]
new_eta[5,,] <- old_eta[4,,]
new_eta

#we also want to switch the profiles to be in order of risk - low to high 
# then should be in order of high class to low 

new_new_eta <- array(0, dim=dim(new_eta))
new_new_eta[,,1] <- new_eta[,,4]
new_new_eta[,,2] <- new_eta[,,2]
new_new_eta[,,3] <- new_eta[,,6]
new_new_eta[,,4] <- new_eta[,,3]
new_new_eta[,,5] <- new_eta[,,5]
new_new_eta[,,6] <- new_eta[,,1]
new_new_eta


old_prop <- param$prop
new_prop <- c(old_prop[4],
              old_prop[2],
              old_prop[6],
              old_prop[3],
              old_prop[5],
              old_prop[1])
new_prop


#save as param:
new_param <- list(mu=new_mu,
                  sigma=new_sigma,
                  rho=new_rho,
                  eta=new_new_eta,
                  prop=new_prop,
                  mu.time=TRUE,
                  rho.time=TRUE,
                  sigma.time=TRUE
)


#set constraints 
constraint_mu <- array(NA, dim=dim(new_mu))
constraint_sigma <- array(NA, dim=dim(new_sigma))
constraint_rho <- array(NA, dim=dim(new_rho))
constraint_eta <- array(NA, dim=dim(new_new_eta))

#want to force all the zeros in eta to be 0
for (k in 1:dim(new_new_eta)[1]) {
  for (t in 1:dim(new_new_eta)[2]) {
    for (p in 1:dim(new_new_eta)[3]) {
      if (new_new_eta[k,t,p]==0) {
        constraint_eta[k,t,p] <- 0
      }
    }
  }
}


#do same for rho:
for (k in 1:dim(new_rho)[3]) {
  for (t in 1:dim(new_rho)[4]) {
    for (v in 1:dim(new_rho)[1]) {
      if (new_rho[v,1,k,t]==0) {
        constraint_rho[v,1,k,t] <- 0 
        constraint_rho[v,2,k,t] <- 1
      } else if (new_rho[v,2,k,t]==0) {
        constraint_rho[v,2,k,t] <- 0
        constraint_rho[v,1,k,t] <- 1
      }
    }
  }
}

param_constraints <- list(mu=constraint_mu,
                          sigma=constraint_sigma,
                          rho=constraint_rho,
                          eta=constraint_eta)

#re-load data
#data <- adni

dat <- MixedLCA.data.set(data, time, id,  classes = 5, profiles = 6,
                         continuous_variables, categorical_variables,
                         categories, predictors=NULL, preddata=NULL,
                         stopcrit, reps, iters)

Y <- dat$Y
model <- dat$model
X <- dat$X

#now we run the update function which uses constraints
source("mixedlcpa_updatefns.R")

model$eps <- 1/100000
final_params <- MixLCPA.EM.iteration.update(Y=Y,
                                            X=NULL,
                                            Xt=NULL,
                                            param=new_param,
                                            model=model,
                                            constraint=param_constraints)
final_params$param
#save(final_params, file="ADNI_final_model_params_classes5_profiles6.RData")

#######Step 3#############

#run final model with covariates

#load in covariates:

preddata <- adni_covariates
predictors <- names(adni_covariates)[-1]  #all except PTID

dat <- MixedLCA.data.set(data, time, id,  classes = 5, profiles = 6,
                         continuous_variables, categorical_variables,
                         categories, predictors=predictors, preddata=preddata,
                         stopcrit, reps, iters)

Y <- dat$Y
model <- dat$model
X <- dat$X

#load in updated parameters:
load("ADNI_final_model_params_classes5_profiles6.RData")
new_param <- final_params$param

new_param$beta <- matrix(c(0,0,0,0,0),(model$ncov+1),model$npf)

#make constraints again:
#set constraints 
constraint_mu <- array(NA, dim=dim(new_param$mu))
constraint_sigma <- array(NA, dim=dim(new_param$sigma))
constraint_rho <- array(NA, dim=dim(new_param$rho))
constraint_eta <- array(NA, dim=dim(new_param$eta))

#want to force all the zeros in eta to be 0
for (k in 1:dim(new_param$eta)[1]) {
  for (t in 1:dim(new_param$eta)[2]) {
    for (p in 1:dim(new_param$eta)[3]) {
      if (new_param$eta[k,t,p]==0) {
        constraint_eta[k,t,p] <- 0
      }
    }
  }
}


#do same for rho:
for (k in 1:dim(new_param$rho)[3]) {
  for (t in 1:dim(new_param$rho)[4]) {
    for (v in 1:dim(new_param$rho)[1]) {
      if (new_param$rho[v,1,k,t]==0) {
        constraint_rho[v,1,k,t] <- 0 
        constraint_rho[v,2,k,t] <- 1
      } else if (new_param$rho[v,2,k,t]==0) {
        constraint_rho[v,2,k,t] <- 0
        constraint_rho[v,1,k,t] <- 1
      }
    }
  }
}

param_constraints <- list(mu=constraint_mu,
                          sigma=constraint_sigma,
                          rho=constraint_rho,
                          eta=constraint_eta)

model$eps <- 1/100000
final_model_covs <- MixLCPA.EM.iteration.update(Y=Y,
                                                X=X,
                                                Xt=NULL,
                                                param=new_param,
                                                model=model,
                                                constraint=param_constraints)
final_model_covs$param
#save(final_model_covs, file="ADNI_final_model_starting_covs_params_classes5_profiles6.RData")

#run full model with covariates again but include more iterations to ensure convergence
starting<-final_model_covs$param
model$eps <- 1/1000000
final_model_covs_full <- MixLCPA.EM.iteration.update(Y=Y,
                                                     X=X,
                                                     Xt=NULL,
                                                     param=starting,
                                                     model=model,
                                                     constraint=param_constraints)
#save(final_model_covs_full, file="ADNI_final_model_final_covs_params_classes5_profiles6.RData")


###BIC with constraints###

#calculate how many free parameters after constraints
num.constraints <- sum(!is.na(constraint_rho)) + sum(!is.na(constraint_eta))

rho.length <- sum(model$nrs - 1) *   model$nlvc
mu.length <- dim(final$param$mu)[1]* model$nlvc 
prop.length <-  model$npf - 1
eta.length <- (model$nlvc - 1) *  model$nt *  model$npf
num.param <- prop.length + eta.length + mu.length + rho.length

final_model_covs_full$BIC_constrained <- -2*final_model_covs_full$loglik + (num.param-num.constraints)*log(dim(Y)[1])


#### Step 4 ###### 

#Extract results and interpret

load("ADNI_final_model_final_covs_params_classes5_profiles6.RData")
str(final_model_covs_full)

rownames(final_model_covs_full$param$mu)<-c("PHC_MEM","PHC_EXF","PHC_LAN","PHC_VSP")
rownames(final_model_covs_full$param$rho) <- c("BP","BMI","CDR")
colnames(final_model_covs_full$param$rho) <- c("normal","high")
rownames(final_model_covs_full$param$beta) <- c("Intercept","Age","Gender","Education Level","E4s")

beta.se <- sqrt(diag(solve(-final_model_covs_full$param$beta.hessian)))
Zstat <- as.vector(final_model_covs_full$param$beta[,-1]) / beta.se
CI.beta <- cbind(as.vector(final_model_covs_full$param$beta[,-1]) - beta.se*qnorm(0.975),
                 as.vector(final_model_covs_full$param$beta[,-1]) + beta.se*qnorm(0.975))
CI.OR <- exp(CI.beta)
OR <- exp(as.vector(final_model_covs_full$param$beta[,-1]))
results_table <- data.frame(Variable = rownames(final_model_covs_full$param$beta),
                            Estimate=as.vector(final_model_covs_full$param$beta[,-1]),
                            SE=beta.se,
                            Zstat=Zstat,
                            CI.lower=CI.beta[,1],
                            CI.upper=CI.beta[,2],
                            OR=OR,
                            OR.CI.lower=CI.OR[,1],
                            OR.CI.upper=CI.OR[,2],
                            Profile = rep(2:6, each=nrow(final_model_covs_full$param$beta)))

#keep only exponentiated values and round
results_table_exp <- results_table %>%
  dplyr::select(Variable, OR, OR.CI.lower, OR.CI.upper,Profile) %>%
  mutate(across(c(OR, OR.CI.lower, OR.CI.upper), ~round(.,3))) %>% filter(Variable!="Intercept") 

#cat variable 1 = BP, levels 1 = normal, 2 = high
#cat variable 2 = BMI, levels 1 = normal, 2 = overweight/obese
#cat variable 3 = CDR, levels 1 = normal, 2 = impaired

#Get marginal probabilities to create plot:
muhat <- apply(final_model_covs_full$param$mu, c(1,2), mean)
muhat.1 <- muhat %*% final_model_covs_full$param$eta[,,1] 
muhat.2 <- muhat %*% final_model_covs_full$param$eta[,,2] 
muhat.3 <- muhat %*% final_model_covs_full$param$eta[,,3] 
muhat.4 <- muhat %*% final_model_covs_full$param$eta[,,4]
muhat.5 <- muhat %*% final_model_covs_full$param$eta[,,5]
muhat.6 <- muhat %*% final_model_covs_full$param$eta[,,6]


muhat.1 <- as.data.frame(muhat.1) 
muhat.2 <- as.data.frame(muhat.2)
muhat.3 <- as.data.frame(muhat.3)
muhat.4 <- as.data.frame(muhat.4)
muhat.5 <- as.data.frame(muhat.5)
muhat.6 <- as.data.frame(muhat.6)

#rows are cognitive domains, columns are time points:
rename_columns <- function(df) {
  colnames(df) <- paste0("Time", 1:ncol(df))
  return(df)
}

muhat.1 <- rename_columns(muhat.1)
muhat.2 <- rename_columns(muhat.2)
muhat.3 <- rename_columns(muhat.3)
muhat.4 <- rename_columns(muhat.4)
muhat.5 <- rename_columns(muhat.5)
muhat.6 <- rename_columns(muhat.6)

#rename rows to Memory, Exec_Func, Language, Visuospatial
rownames(muhat.1) <- c("Memory", "Executive Function", "Language", "Visuospatial")
rownames(muhat.2) <- c("Memory", "Executive Function", "Language", "Visuospatial")
rownames(muhat.3) <- c("Memory", "Executive Function", "Language", "Visuospatial")
rownames(muhat.4) <- c("Memory", "Executive Function", "Language", "Visuospatial")
rownames(muhat.5) <- c("Memory", "Executive Function", "Language", "Visuospatial")
rownames(muhat.6) <- c("Memory", "Executive Function", "Language", "Visuospatial")

add_domain <- function(df) {
  df %>%
    tibble::rownames_to_column("Domain")
}

muhat.1 <- add_domain(muhat.1)
muhat.2 <- add_domain(muhat.2)
muhat.3 <- add_domain(muhat.3)
muhat.4 <- add_domain(muhat.4)
muhat.5 <- add_domain(muhat.5)
muhat.6 <- add_domain(muhat.6)


muhat.1$Profile <- "Trajectory 1"
muhat.2$Profile <- "Trajectory 2"
muhat.3$Profile <- "Trajectory 3"
muhat.4$Profile <- "Trajectory 4"
muhat.5$Profile <- "Trajectory 5"
muhat.6$Profile <- "Trajectory 6"

muhat_long <- bind_rows(
  muhat.1,
  muhat.2,
  muhat.3,
  muhat.4,
  muhat.5,
  muhat.6
) %>%
  pivot_longer(
    cols = starts_with("Time"),
    names_to = "Time",
    values_to = "MuHat"
  )

muhat_long <- muhat_long %>%
  mutate(Months = case_when(
    Time == "Time1" ~ 0,
    Time == "Time2" ~ 6,
    Time == "Time3" ~ 12,
    Time == "Time4" ~ 24,
    Time == "Time5" ~ 36,
    Time == "Time6" ~ 48
  )) %>% select(-Time)



rhohat.1 <- final_model_covs_full$param$rho[,2,,1] %*% final_model_covs_full$param$eta[,,1] 
rhohat.2 <- final_model_covs_full$param$rho[,2,,1] %*% final_model_covs_full$param$eta[,,2] 
rhohat.3 <- final_model_covs_full$param$rho[,2,,1] %*% final_model_covs_full$param$eta[,,3] 
rhohat.4 <- final_model_covs_full$param$rho[,2,,1] %*% final_model_covs_full$param$eta[,,4] 
rhohat.5 <- final_model_covs_full$param$rho[,2,,1] %*% final_model_covs_full$param$eta[,,5] 
rhohat.6 <- final_model_covs_full$param$rho[,2,,1] %*% final_model_covs_full$param$eta[,,6] 


rhohat.1 <- as.data.frame(rhohat.1)
rhohat.2 <- as.data.frame(rhohat.2)
rhohat.3 <- as.data.frame(rhohat.3)
rhohat.4 <- as.data.frame(rhohat.4)
rhohat.5 <- as.data.frame(rhohat.5)
rhohat.6 <- as.data.frame(rhohat.6)

#rows are cat vars, columns are time points:
rename_columns <- function(df) {
  colnames(df) <- paste0("Time", 1:ncol(df))
  return(df)
}

rhohat.1 <- rename_columns(rhohat.1)
rhohat.2 <- rename_columns(rhohat.2)
rhohat.3 <- rename_columns(rhohat.3)
rhohat.4 <- rename_columns(rhohat.4)
rhohat.5 <- rename_columns(rhohat.5)
rhohat.6 <- rename_columns(rhohat.6)

#rename rows to High_BP, High_BMI, CDR_gt_0
rownames(rhohat.1) <- c("High BP", "High BMI", "CDR > 0")
rownames(rhohat.2) <- c("High BP", "High BMI", "CDR > 0")
rownames(rhohat.3) <- c("High BP", "High BMI", "CDR > 0")
rownames(rhohat.4) <- c("High BP", "High BMI", "CDR > 0")
rownames(rhohat.5) <- c("High BP", "High BMI", "CDR > 0")
rownames(rhohat.6) <- c("High BP", "High BMI", "CDR > 0")

add_cat <- function(df) {
  df %>%
    tibble::rownames_to_column("Variable")
}


rhohat.1 <- add_cat(rhohat.1)
rhohat.2 <- add_cat(rhohat.2)
rhohat.3 <- add_cat(rhohat.3)
rhohat.4 <- add_cat(rhohat.4)
rhohat.5 <- add_cat(rhohat.5)
rhohat.6 <- add_cat(rhohat.6)



rhohat.1$Profile <- "Trajectory 1"
rhohat.2$Profile <- "Trajectory 2"
rhohat.3$Profile <- "Trajectory 3"
rhohat.4$Profile <- "Trajectory 4"
rhohat.5$Profile <- "Trajectory 5"
rhohat.6$Profile <- "Trajectory 6"

rhohat_long <- bind_rows(
  rhohat.1,
  rhohat.2,
  rhohat.3,
  rhohat.4,
  rhohat.5,
  rhohat.6
) %>%
  pivot_longer(
    cols = starts_with("Time"),
    names_to = "Time",
    values_to = "RhoHat"
  ) %>%
  mutate(Months = case_when(
    Time == "Time1" ~ 0,
    Time == "Time2" ~ 6,
    Time == "Time3" ~ 12,
    Time == "Time4" ~ 24,
    Time == "Time5" ~ 36,
    Time == "Time6" ~ 48
  )) %>% select(-Time)



#GG plot 
library(ggplot2)

p_mu <- ggplot(
  muhat_long,
  aes(x = Months, y = MuHat, color = Profile, group = Profile)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~ Domain, nrow = 2) +
  labs(
    title = expression(paste("Estimated Mean Cognitive Trends (", mu, ")")),
    x = "Months",
    y = expression(hat(mu))
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold")
  ) + 
  scale_x_continuous(breaks = c(unique(muhat_long$Months)))
p_mu


p_rho <- ggplot(
  rhohat_long,
  aes(x = Months, y = RhoHat, color = Profile, group = Profile)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~ Variable) +
  labs(
    title = expression(paste("Sample Proportion Trends (", rho, ")")),
    x = "Months",
    y = expression(hat(rho))
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold")
  ) + 
  scale_x_continuous(breaks = c(unique(rhohat_long$Months)))
p_rho


combined_plot <- grid.arrange(p_mu, p_rho, nrow=2)
combined_plot



