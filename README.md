################READ ME################

This repository contains the code to reproduce model fit and simulations from the paper:
'Seamless monotherapy-combination phase I dose-escalation model-based design' Clinical Trials (2025). 
for fitting the proposed 3-parameter Bayesian logistic regression model (BLRM), a 2-parameter BLRM and partial-ordering continual reassessment method (POCRM).


The files in the repository are as follows:
- 3ParamBLRM_Monotherapy.R : an R script containing the JAGs model for the proposed 3 parameter BLRM and code for the simulation study for monotherapy dose-escalation only (no combination treatment).
- 3ParamBLRM_Combination.R : an R script containing the JAGs model for the proposed 3 parameter BLRM and code for the simulation study for parallel dose-escalation of the monothearpy and in combination with a backbone agent.
- 2ParamBLRM_Monotherapy.R : an R script containing the JAGs model for the 2 parameter BLRM (Neuenschwander et al. (2008)) and code for the simulation study for monotherapy dose-escalation only (no combination treatment).
- 2ParamBLRM_Combination.R : an R script containing the JAGs model for the 2 parameter BLRM (Neuenschwander et al. (2008)) and code for parallel dose-escalation of the monothearpy and in combination with a backbone agent.
- POCRM_Monotherapy.R : an R script containing the JAGs model for the POCRM (Wages et al. (2011)) and code for the simulation study for monotherapy dose-escalation only (no combination treatment).
- POCRM_Combination.R : an R script containing the JAGs model for the POCRM (Wages et al. (2011)) and code for parallel dose-escalation of the monothearpy and in combination with a backbone agent.
- ToyExamples.R : Code for replicating Figures 2 and 3 in the paper, demonstrating parallel dose-escalation under the 3-parameter BLRM. 
