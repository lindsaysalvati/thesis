# Thesis
This repository contains code for my PhD Thesis. The layout of my thesis is the following three projects. 

## Project 1: Latent Class Profile Modeling for Mixed Outcomes

This project builds off my advisor Jungwun Lee's extensive work within the latent class profile modeling space. In this project, we build off the existing Latent Class Profile Model (LCPM) framework and extend to mixed-outcome data. We run simulations to evaluate the performance of the proposed Mixed-LCPM and apply the model to the ADNI dataset to demonstrate a simple example. 

In the folder titled LCPA for Mixed Outcomes (project 1) you can find the following:

1. Source code: mixedlcpa.R
   This code contains the main functions needed to run LCPA. 
2. Source code: mixedlcpa_updatefns.R
   This is a supplemental code for the mixedlcpa.R file in which we want to impose constraints, i.e., when we want to reduce the dimensionality & we know some parameters can be       forced to be 0 or 1
3. Example code: Simulation_Framework.R
   This is the setup to run the first set of simulations, the full code can be executed by uncommenting the specific parameters needed
4. Example code: ADNI_revision_simul2.R
   This is the setup to run the second set of simulations based on submission for manuscript revision. 
   The corresponding Rdata used for this simulation is at : ADNI_revision_112926.Rdata
5. Example code: Data_Analysis_Framework.R
   This a comprehensive file detailing all steps necessary for real data analysis using mixedlcpa. We use the ADNI data, we have not included in our files, but any user can           downloaded at https://adni.loni.usc.edu after requesting access.



## Project 2: 

1. Source code: joint_mlcpa.R
   This code contains the main functions needed to run joint mLCPA. 
2. Example code: data_analysis_framework.R
   This a comprehensive file detailing all steps necessary for real data analysis. 
   
## Project 3: 




