# Meta-analysis model adapted for Pleiotropy Selection with Group structure (MPSG)

Created by: Pierre-Emmanuel Sugier<br>
Creation date: 25 July 2024<br>
Update: Jan 2025<br>
<br>

This is a R package for the implementation of MPSG approach (Meta-analysis model adapted for Pleiotropy Selection with Group structure). This method performs penalized multivariate meta-analysis method adapted for pleiotropy and take into account the group structure information nested in the data to select relevant variants and genes (or pathways) from all the genetic information.

We provide an example of application of the method in the Application section.


## Table of Contents
- [Method](#method)
- [Application](#application)
- [Simulation study](#simulation-study)
- [Pipeline for pleiotropy analysis](#pipeline)
- [How to Cite](#how-to-cite)

## Method

The method performs penalized multivariate meta-analysis method adapted for pleiotropy and take into account the group structure information nested in the data to select relevant variants and genes (or pathways) by considering all genetic information simultaneously.

To do so, we implemented an alternating direction method of multipliers (ADMM) algorithm to perform both regularisation at variable level and group level.

The current release allows for:

1. Implementation of selection at group and variable level by using penalisation for multiple studies. If a variable or group of variables are selected, they are selected across all studies.

2. Choosing weights version for the penalisation of the method: standard version of the adaptive weights and no use of adaptive weights.

3. Parallelization along both hyperparameters alpha and lambda.

4. A R package is available in the corresponding subfolder. All specific codes to run the methods are also made available in the R/ and src/ folder. 

5. Examples codes can be found through the application and simulation sections. 

Future versions may build out different versions of adaptive weights, and allow consideration of study selection in selected groups.


## Application

Our method is applied to the identification of potential pleiotropic genes between breast and thyroid cancer by using multivariate summary statistics generated from pathway candidate data. We provide [here](paper/application/README.md) the code to illustrate the workings of our MPSG method for this application.


## Simulation study

The performance of the novel approach is compared to benchmark gene-level and SNP-level meta-analysis approaches on simulated data by considering different kind of summary data as inputs.


## Pipeline
A pipeline for ease of use of the MPSG approach for pleiotropy analysis has been developed and will be made available soon (adapted from the pipeline of our previous method called GCPBayes)

## How to Cite
Sugier P-E, Asgari Y, Sedki M, Truong T, Liquet B (2025). Meta-Analysis models with group structure for pleiotropy detection at gene and variant level using summary statistics from multiple datasets. *Biostatistics*, 26(1), kxaf037. <https://doi.org/10.1093/biostatistics/kxaf037>

Open-access version: HAL, <https://hal.science/hal-04947028>
