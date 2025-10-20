# RFastDistance modified

This package is a modded version of distutils R package by L Albergante, which consists in a collection of C++ functions for fast computation of distances and elastic energies. 

Before the implemented modifications, the optimization problem was the following:
$$
\min_Y \sum_{i=1}^n w_i \| X_i - Y_{P_i} \|^2 
+ \sum_{j,k} L_{jk} \| Y_j - Y_k \|^2
$$

Where:

- $X_i \in \mathbb{R}^m$ : feature vector of data point $i$  
- $Y_j \in \mathbb{R}^m$ : position of node $j$ (decision variable)  
- $P_i \in \{1,\dots,K\}$ : node assigned to point $i$  
- $w_i$ : weight of data point $i$  
- $L_{jk}$ : Laplacian / elasticity between nodes $j$ and $k$

The modifications included in this version consist in adding a penalty term for following desired directions during the optimization step. These desired directions are intended to be inferred based on isotonic regression of mean average age vs pseudotime, promoting therefore a monotonic increase of age with pseudotime.

The optimization problem turns then into:

$$
\min_Y \sum_{i=1}^n w_i \| X_i - Y_{P_i} \|^2 
+ \sum_{j,k} L_{jk} \| Y_j - Y_k \|^2 
+ \eta \sum_{j=1}^K n_j \| Y_j - T_j \|^2
$$

Where:

- $X_i \in \mathbb{R}^m$ : feature vector of data point $i$  
- $Y_j \in \mathbb{R}^m$ : position of node $j$ (decision variable)  
- $P_i \in \{1,\dots,K\}$ : node assigned to point $i$  
- $w_i$ : weight of data point $i$  
- $L_{jk}$ : Laplacian / elasticity between nodes $j$ and $k$  
- $T_j$ : “age target” for node $j$  
- $\eta$ : regularization strength for age / target term  
- $n_j = \sum_{i: P_i = j} w_i$ : total weight assigned to node $j$

To install the package run:

```r
if (!require(devtools, quietly = T))
{
	install.packages("devtools")
}

devtools::install_github("guisantagui/distutils_agemod", upgrade = "never")
library(distutils_agemod)
