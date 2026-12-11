# Circular Outlier Detection Using Mixture of Von Mises Distributions

#This repository provides R implementations of circular regression diagnostics using the COVRATIO statistic and parameter estimation for a two-component von Mises mixture model using the Expectation-Maximization (EM) algorithm.
## Research Context

This project is based on the MSc research work of **Khadijeh Abdi**.

**Thesis:** Outlier Detection in Circular Regression Models using Mixture of Von Mises Distributions  
**Publication:** Circular Outliers Detection Using a Mixture of Von Mises Distributions  
**Journal:** Journal of Advanced Mathematical Modeling (JAMM)  
**DOI:** https://doi.org/10.22055/JAMM.2018.20998.1394

## Main Methods

- Circular and directional data analysis
- Circular regression using Fourier terms
- COVRATIO influence diagnostics
- Two-component von Mises mixture modeling
- Expectation-Maximization algorithm
- Simulation-based parameter estimation
- Component classification

## Repository Structure

. R/circular_covratio.R — Calculates COVRATIO statistics and identifies the most influential observation in a circular regression model.

. R/em_von_mises_mixture.R — Simulates circular mixture data and estimates component mean directions, concentration parameters, and mixing proportions using the EM algorithm.

## Required R Package

R and the CircStats package are required for the mixture-model simulation.

install.packages("CircStats")

## Important Note

The original program was available as a scanned thesis appendix. This version has been cleaned and formatted for GitHub. 

## Suggested Citation

Golalizadeh, M., **Abdi, K.**, & Baghfalaki, T.  

*Circular Outliers Detection Using a Mixture of Von Mises Distributions*. 

Journal of Advanced Mathematical Modeling.     

DOI: https://doi.org/10.22055/JAMM.2018.20998.1394
