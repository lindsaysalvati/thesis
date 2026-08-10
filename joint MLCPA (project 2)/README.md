# Joint Mixed-Scale Latent Class Profile Analysis (Mixed-LCPA)  

This repository contains the R code to run a Joint Mixed-LCPA. 
The model simultaneously identifies latent classes/profiles from multivariate longitudinal data (both continuous and categorical) while jointly modeling a time-to-event (survival) outcome, adjusting for covariates in both the latent profile assignment and survival trajectories.

## Prerequisites
Ensure you have the following R packages installed before running the script:
`dplyr`
`survival`

You will also need the core algorithm file `joint_mlcpa.R` in the working directory.

---

The algorithm expects the data to be pre-processed and separated (or separable) into the following data frames:

Longitudinal Data: Contains the repeated measures for the continuous and categorical outcomes across time.
Covariate Data: Contains baseline, time-independent covariates for both the logistic/multinomial membership model and the survival model.
Survival Data: Contains the time-to-event variables and censoring status.

## 1. Parameter Dictionary

### A. Data & Structural Parameters
| Parameter | Type | Description |
| :--- | :--- | :--- |
| `data` | Data Frame | The main longitudinal dataset containing the repeated measures. (e.g., `nacc_longs_clean`) |
| `time` | String | The name of the column representing time or visit number (e.g., `"NACCVNUM"`). |
| `id` | String | The name of the subject ID column (e.g., `"NACCID"`). |
| `classes` | Integer | The number of latent classes ($C$) to extract. |
| `profiles` | Integer | The number of overarching latent profiles ($S$) to group the classes into. |

### B. Outcome Variables
| Parameter | Type | Description |
| :--- | :--- | :--- |
| `continuous_variables` | Vector (Strings) | Column names for the continuous longitudinal outcomes (e.g., cognitive scores). |
| `categorical_variables`| Vector (Strings) | Column names for the categorical longitudinal outcomes (e.g., clinical anchors/status). |
| `categories` | Vector (Integers) | The number of levels for *each* categorical variable, strictly corresponding to the order in `categorical_variables`. |

### C. Latent Profile Covariates (Logistic/Multinomial Model)
| Parameter | Type | Description |
| :--- | :--- | :--- |
| `x_predictors` | Vector (Strings) | Column names of the covariates predicting profile membership (e.g., `"SEX"`, `"NACCAGEB"`). |
| `x_preddata` | Data Frame | The dataset containing the `x_predictors` (usually baseline data). |

### D. Survival / Time-to-Event Parameters
| Parameter | Type | Description |
| :--- | :--- | :--- |
| `surv_data` | Data Frame | The dataset containing the time-to-event information. |
| `tte` | String | The column name representing the observed time to event or censoring. |
| `event` | String | The column name for the event indicator (typically 1 = event, 0 = censored). |
| `surv_predictors` | Vector (Strings) | Column names of the covariates predicting the survival outcome. |
| `surv_preddata` | Data Frame | The dataset containing the `surv_predictors`. |

### E. Algorithm Control Parameters
| Parameter | Type | Description |
| :--- | :--- | :--- |
| `stopcrit` | Numeric | The convergence threshold (e.g., `1/10000`). |
| `reps` | Integer | The number of random initializations/replications to run. |
| `iters` | Integer | The maximum number of EM iterations permitted per replication. |


## 2. Essential functions for running the model 

As mentioned in the manuscript, it is recommended to do a grid search to find the optimal number of profiles and classes. 
This must be done manually by running each combination of C and S, so simply replace "classes" and "profiles" with the desired number. 

Log Likelihood = fit$loglik
BIC = fit$BIC

## A. Data set up 

To set up the data so that the model can be run:

setup <- MixedLCA.data.set.surv(data, time, id, classes, profiles, continuous_variables,
                                   categorical_variables, categories, x_predictors,
                                   x_preddata, tte, surv_predictors=NULL, surv_preddata=NULL, stopcrit, reps, iters)

## B. Starting parameters

To get random starting parameters: 

intial_param <- MixLCPA.ran.start.surv(Y, setup$model)

## C. Run the model

Using the inital parameters: 

Surv.MixLCPA.EM.iteration(
        Y = setup$Y, 
        X = NULL, 
        W = NULL, 
        param = intial_param, 
        model = setup$model
      )


4. Interpreting the Output Parameters

Once the model finishes fitting, you can inspect the final estimates inside the fit$param list:

fit$param$delta: The estimated hazard ratios/coefficients for the survival covariates.
fit$param$beta: The estimated coefficients for the covariates predicting latent profile membership 
fit$param$lambda0: The baseline hazard estimates for the survival model
fit$param$eta: The conditional probabilities relating the latent classes to the latent profiles.
fit$param$rho: The item-response probabilities for the categorical variables 
fit$param$prop: The probabilty of being in each latent profile 
fit$param$mu: The estimated means for the continuous longitudinal variables within each class 


