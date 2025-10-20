# RFastDistance (Modified)

This package is a modified version of the `distutils` R package by L. Albergante. It consists of a collection of C++ functions for **fast computation of distances and elastic energies**.

---

## Optimization Problem (Before Modification)

Before the implemented modifications, the optimization problem was:

Minimize  

$\sum_{i=1}^n w_i \| X_i - Y_{P_i} \|^2 + \sum_{j,k} L_{jk} \| Y_j - Y_k \|^2$

Where:  

- $X_i \in \mathbb{R}^m$ : feature vector of data point $i$  
- $Y_j \in \mathbb{R}^m$ : position of node $j$ (decision variable)  
- $P_i \in \{1,\dots,K\}$ : node assigned to point $i$  
- $w_i$ : weight of data point $i$  
- $L_{jk}$ : Laplacian / elasticity between nodes $j$ and $k$  

This corresponds to a **classic elastic principal graph**: nodes are fitted to the data while maintaining smoothness along the graph structure.

---

## Modifications (Age / Target Constraint)

The modifications in this version introduce a **penalty term** that encourages nodes to follow **desired directions** during optimization. These directions are inferred from **isotonic regression of mean age vs. pseudotime**, promoting a monotonic increase of age along pseudotime.

The optimization problem becomes:

Minimize  

$\sum_{i=1}^n w_i \| X_i - Y_{P_i} \|^2 + \sum_{j,k} L_{jk} \| Y_j - Y_k \|^2 + \eta \sum_{j=1}^K n_j \| Y_j - T_j \|^2$

Where:  

- $X_i \in \mathbb{R}^m$ : feature vector of data point $i$  
- $Y_j \in \mathbb{R}^m$ : position of node $j$ (decision variable)  
- $P_i \in \{1,\dots,K\}$ : node assigned to point $i$  
- $w_i$ : weight of data point $i$  
- $L_{jk}$ : Laplacian / elasticity between nodes $j$ and $k$  
- $T_j$ : "age target" for node $j$  
- $\eta$ : regularization strength for age / target term  
- $n_j = \sum_{i: P_i = j} w_i$ : total weight assigned to node $j$  

> Conceptually, this update balances three forces:  
> 1. Fit to the data (weighted centroids)  
> 2. Graph smoothness (Laplacian / elastic springs)  
> 3. Age / target regularization (controlled by $\eta$)

---

## Installation

You can install the package directly from GitHub:

```r
if (!require(devtools, quietly = TRUE)) {
    install.packages("devtools")
}

devtools::install_github("guisantagui/distutils_agemod", upgrade = "never")
library(distutils_agemod)

