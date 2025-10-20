// -*- mode: C++; c-indent-level: 4; c-basic-offset: 4; indent-tabs-mode: nil; -*-

// we only include RcppArmadillo.h which pulls Rcpp.h in for us
#include "RcppArmadillo.h"

// via the depends attribute we tell Rcpp to create hooks for
// RcppArmadillo so that the build process will know what to do
//
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

//' Compute the elastic energy associated with a particular configuration 
//' 
//' This function computes the elastic energy associate to a set of points and graph embedded
//' into them. See XXX for reference
//' 
//' @param X A numeric n-by-m matrix containing the position of n data points m-dimensional points
//' @param NodePositions A numeric k-by-m matrix containing the position of the k nodes of the embedded graph
//' @param ElasticMatrix A numeric l-by-l matrix containing the elastic parameters associates with the edge
//' of the embedded graph
//' @param Dists A numeric vector containind the squared distance of the data points to the closest node of the graph
//' 
//' @return A list with four elements:
//' * ElasticEnergy is the total energy
//' * EP is the EP component of the energy
//' * RS is the RS component of the energy
//' * MSE is the MSE component of the energy
//' @md
//' 
//' @export
//' 
//' @examples 
//' 
// [[Rcpp::export]]
List ElasticEnergy(NumericMatrix X,
                   NumericMatrix NodePositions,
                   NumericMatrix ElasticMatrix,
                   NumericVector Dists,
                   IntegerVector partition,
                   NumericMatrix NodeAgeTargets,
                   double eta) {
  
  int k = NodePositions.nrow();
  int n = NodePositions.ncol();
  int N = X.nrow();
  int i;
  int j;

  double MSE = sum(Dists)/N;
  double EP = 0, RP = 0, AgePenalty = 0, TotEnergy = 0;
    
  // Armadillo input
  arma::mat EM = arma::mat(ElasticMatrix.begin(), k, k, true);
  arma::mat NP = arma::mat(NodePositions.begin(), k, n, false);
  arma::mat NAT = arma::mat(NodeAgeTargets.begin(), k, n, false);

  arma::vec Mu = EM.diag(0);
  arma::mat Lambda = trimatu(EM,  1);
  arma::uvec StarCenterIndices = arma::find(Mu > 0);
  EM.diag(0).zeros(); 
  
  // Elastic penalties
  arma::uvec PosLambdaIdxs = find(Lambda);
  arma::umat PosLambdaIdxsMat = ind2sub(size(Lambda), PosLambdaIdxs);
  arma::mat dev = NP.rows(PosLambdaIdxsMat.row(0)) - NP.rows(PosLambdaIdxsMat.row(1));
  arma::mat l = Lambda(find(Lambda > 0));
  arma::mat tEP = l.t() * sum(pow(dev, 2), 1);
  EP = tEP(0,0);
  
  // Regularization term
  arma::uvec leafs;
  for(i = 0; i < StarCenterIndices.size(); i++){
    leafs = find(EM.col(StarCenterIndices(i)));
    j = leafs.size();
    dev = NP.row(StarCenterIndices(i)) - sum(NP.rows(leafs)) / j;
    RP += Mu(StarCenterIndices(i))*arma::dot(dev,dev);
  }
  
  // NodeClusterRelativeSize based on partition
  arma::vec NodeClusterRelativeSize(k, arma::fill::zeros);
  arma::irowvec Part = arma::irowvec(partition.begin(), N, false);
  arma::rowvec PWei = arma::rowvec(N, arma::fill::ones);

  for (i = 1; i <= k; i++)
  {
    arma::uvec Indices = find(Part == i);
    NodeClusterRelativeSize(i - 1) = sum(PWei(Indices));
  }
  NodeClusterRelativeSize /= sum(NodeClusterRelativeSize);

  // Age penalty term
  arma::mat WeightMat = NodeClusterRelativeSize * arma::ones<arma::rowvec>(n);
  arma::mat Diff = (NP - NAT) % WeightMat;
  AgePenalty = arma::accu(arma::sum(pow(Diff, 2), 1));

  TotEnergy = EP + RP + MSE + eta * AgePenalty;
  
  List RetList = List::create(Named("ElasticEnergy") = TotEnergy,
                              Named("EP") = EP,
                              Named("RP") = RP,
                              Named("MSE") = MSE,
                              Named("AgePenalty") = AgePenalty);
  
  
  return RetList;
  
}

















//' Compute the elastic energy associated with a particular configuration (Old version)
//' 
//' This function computes the elastic energy associate to a set of points and graph embedded
//' into them. See XXX for reference
//' 
//' @param X A numeric n-by-m matrix containing the position of n data points m-dimensional points
//' @param NodePositions A numeric k-by-m matrix containing the position of the k nodes of the embedded graph
//' @param ElasticMatrix A numeric l-by-l matrix containing the elastic parameters associates with the edge
//' of the embedded graph
//' @param Dists A numeric vector containind the squared distance of the data points to the closest node of the graph
//' 
//' @return A list with four elements:
//' * ElasticEnergy is the total energy
//' * EP is the EP component of the energy
//' * RS is the RS component of the energy
//' * MSE is the MSE component of the energy
//' @md
//' 
//' @export
//' 
//' @examples 
//' 
// [[Rcpp::export]]
List ElasticEnergy_V0(NumericMatrix X,
                   NumericMatrix NodePositions,
                   NumericMatrix ElasticMatrix,
                   NumericVector Dists) {
  
  int k = NodePositions.nrow(),
    n = NodePositions.ncol(),
    i,
    j;
  
  double MSE = sum(Dists)/X.nrow(),
    EP = 0,
    RP = 0,
    TotEnergy = 0;
  
  arma::mat Lambda = arma::mat(ElasticMatrix.begin(), k, k, true);
  arma::mat NP = arma::mat(NodePositions.begin(), k, n, false);
  arma::vec Mu = Lambda.diag(0);
  Lambda.diag(0).zeros();
  
  arma::uvec StarCenterIndices = arma::find(Mu);
  arma::uvec PosLambdaIdxs = find(Lambda);
  arma::umat PosLambdaIdxsMat = ind2sub(size(Lambda), PosLambdaIdxs);
  
  arma::rowvec dev;
  double l;
  
  for(i=0; i<PosLambdaIdxs.size(); i++){
    dev = NP.row(PosLambdaIdxsMat(0,i)) - NP.row(PosLambdaIdxsMat(1,i));
    l = Lambda(PosLambdaIdxsMat(0,i),PosLambdaIdxsMat(1,i));
    EP += l*arma::dot(dev,dev);
  }
  
  EP /= 2;
  
  arma::uvec leafs;
  
  for(i=0; i<StarCenterIndices.size(); i++){
    leafs = find(Lambda.col(StarCenterIndices[i]));
    j = leafs.size();
    dev = NP.row(StarCenterIndices[i]);
    for(k=0; k<j; k++){
      dev -= 1/((double)j)*NP.row(leafs[k]);
    }
    RP += Mu[StarCenterIndices[i]]*arma::dot(dev,dev);
  }
  
  
  TotEnergy = EP + RP + MSE;
  
  List RetList = List::create(Named("ElasticEnergy") = TotEnergy,
                              Named("EP") = EP,
                              Named("RP") = RP,
                              Named("MSE") = MSE);
  
  return RetList;
  
}




























//' Compute the penalized elastic energy associated with a particular configuration 
//' 
//' This function computes the elastic energy associate to a set of points and graph embedded
//' into them. See XXX for reference
//' 
//' @param X A numeric n-by-m matrix containing the position of n data points m-dimensional points
//' @param NodePositions A numeric k-by-m matrix containing the position of the k nodes of the embedded graph
//' @param ElasticMatrix A numeric l-by-l matrix containing the elastic parameters associates with the edge
//' of the embedded graph
//' @param Dists A numeric vector containind the squared distance of the data points to the closest node of the graph
//' @param alpha 
//' @param beta
//' 
//' @return A list with four elements:
//' * ElasticEnergy is the total energy
//' * EP is the EP component of the energy
//' * RS is the RS component of the energy
//' * MSE is the MSE component of the energy
//' @md
//' 
//' @export
//' 
//' @examples 
//' 
// [[Rcpp::export]]
List PenalizedElasticEnergy(NumericMatrix X,
                            NumericMatrix NodePositions,
                            NumericMatrix ElasticMatrix,
                            NumericVector Dists,
                            IntegerVector partition,
                            NumericMatrix NodeAgeTargets,
                             double alpha,
                             double beta,
                             double eta) {
    
    int k = NodePositions.nrow();
    int n = NodePositions.ncol();
    int N = X.nrow();
    
    double MSE = sum(Dists) / N;
    double EP = 0, RP = 0, AgePenalty = 0, TotEnergy = 0;
    
    // Armadillo input
    arma::mat EM(ElasticMatrix.begin(), k, k, true);
    arma::mat NP(NodePositions.begin(), k, n, false);
    arma::mat NAT(NodeAgeTargets.begin(), k, n, false);
    
    arma::vec Mu = EM.diag(0);
    arma::mat Lambda = arma::trimatu(EM, 1);
    arma::uvec StarCenterIndices = arma::find(Mu > 0);
    
    EM.diag(0).zeros();
    
    // Elastic penalties with penalization
    arma::uvec PosLambdaIdxs = arma::find(Lambda);
    arma::umat PosLambdaIdxsMat = arma::ind2sub(arma::size(Lambda), PosLambdaIdxs);
    
    arma::mat dev = NP.rows(PosLambdaIdxsMat.row(0)) - NP.rows(PosLambdaIdxsMat.row(1));
    arma::mat l = Lambda(arma::find(Lambda > 0));
    
    // Compute degree-based penalty
    arma::mat BinEM = EM;
    BinEM(arma::find(BinEM > 0)).ones();
    arma::rowvec Ks = arma::sum(BinEM, 0);
    
    arma::mat lp = arma::max(arma::join_cols(Ks(PosLambdaIdxsMat.row(0)).t(), 
                                              Ks(PosLambdaIdxsMat.row(1)).t()), 0);
    lp = lp - 2;
    lp(arma::find(lp < 0)).zeros();
    
    arma::mat lpenalized = l + alpha * lp.t();
    arma::mat tEP = lpenalized.t() * arma::sum(arma::pow(dev, 2), 1);
    EP = tEP(0, 0);
    
    // Regularization term with beta penalty
    for(unsigned int i = 0; i < StarCenterIndices.n_elem; i++) {
        arma::uvec leafs = arma::find(EM.col(StarCenterIndices(i)));
        int j = leafs.n_elem;
        dev = NP.row(StarCenterIndices(i)) - arma::sum(NP.rows(leafs), 0) / j;
        RP += Mu(StarCenterIndices(i)) * std::pow(j, beta) * arma::dot(dev, dev);
    }
    
    // NodeClusterRelativeSize based on partition
    arma::vec NodeClusterRelativeSize(k, arma::fill::zeros);
    arma::irowvec Part(partition.begin(), N, false);
    
    for(int i = 1; i <= k; i++) {
        arma::uvec Indices = arma::find(Part == i);
        NodeClusterRelativeSize(i - 1) = Indices.n_elem;
    }
    NodeClusterRelativeSize /= arma::sum(NodeClusterRelativeSize);
    
    // Age penalty term
    arma::mat WeightMat = NodeClusterRelativeSize * arma::ones<arma::rowvec>(n);
    arma::mat Diff = (NP - NAT) % WeightMat;
    AgePenalty = arma::accu(arma::sum(arma::pow(Diff, 2), 1));
    
    TotEnergy = EP + RP + MSE + eta * AgePenalty;
    
    List RetList = List::create(
        Named("ElasticEnergy") = TotEnergy,
        Named("EP") = EP,
        Named("RP") = RP,
        Named("MSE") = MSE,
        Named("AgePenalty") = AgePenalty
    );
    
    return RetList;
}






























// [[Rcpp::export]]
List ComputeWeightedAverage(NumericMatrix X,
                            IntegerVector partition,
                            NumericVector PointWeights,
                            unsigned int NumberOfNodes) {
  
  unsigned int n = X.nrow(),
    m = X.ncol(),
    i, j;
  
  arma::mat Data = arma::mat(X.begin(), n, m, false);
  // Rcout << "Data created" << std::endl;
  
  arma::irowvec Part = arma::irowvec(partition.begin(), n, false);
  // Rcout << "Part created" << std::endl;
  
  arma::rowvec PWei = arma::rowvec(PointWeights.begin(), n, false);
  // Rcout << "PWei created" << std::endl;
  
  arma::mat NodeClusterCenters = arma::mat(NumberOfNodes, m, arma::fill::zeros);
  // Rcout << "NodeClusterCenters created" << std::endl;
  
  arma::vec NodeClusterRelativeSize = arma::vec(NumberOfNodes, arma::fill::zeros);
  // Rcout << "NodeClusterRelativeSize created" << std::endl;
  
  double TotalWeight = sum(PointWeights);
  arma::uvec Indices;
  
  for(i = 1; i <= NumberOfNodes; i++){
    
    Indices = find(Part == i);
    
    // Rcout << "i= " << i << "size= " << Indices.size() << std::endl;
    
    NodeClusterRelativeSize(i-1) = sum(PWei(Indices));
    
    for(j = 0; j < Indices.size(); j++){
      NodeClusterCenters.row(i-1) += Data.row(Indices(j)) * PWei(Indices(j))/NodeClusterRelativeSize(i-1);
    }
    
  }
  
  std::vector<double> RelCluSize = arma::conv_to<std::vector<double> >::from(NodeClusterRelativeSize/TotalWeight);
  
  List RetList = List::create(Named("NodeClusterCenters") = wrap(NodeClusterCenters),
                              Named("NodeClusterRelativeSize") = wrap(RelCluSize)
                              );
  
  return RetList;

}











//' 
// [[Rcpp::export]]
arma::mat FitGraph2DataGivenPartition_Age(
    NumericMatrix X,
    NumericVector PointWeights,
    NumericMatrix NodePositions,
    NumericMatrix SpringLaplacianMatrix,
    IntegerVector partition,
    bool FastSolve,
    NumericMatrix NodeAgeTargets,
    double eta
) {
    unsigned int n = X.nrow(),
                 m = X.ncol(),
                 NumberOfNodes = SpringLaplacianMatrix.nrow();
    
    arma::mat Data(X.begin(), n, m, false);
    arma::irowvec Part(partition.begin(), n, false);
    arma::rowvec PWei(PointWeights.begin(), n, false);
    arma::mat LMat(SpringLaplacianMatrix.begin(), NumberOfNodes, NumberOfNodes, true);
    arma::mat NAT(NodeAgeTargets.begin(), NumberOfNodes, m, false);
    
    arma::mat NodeClusterCenters(NumberOfNodes, m, arma::fill::zeros);
    arma::vec NodeClusterRelativeSize(NumberOfNodes, arma::fill::zeros);
    
    // Compute weighted cluster centers and sizes
    for(unsigned int i = 1; i <= NumberOfNodes; i++) {
        arma::uvec Indices = arma::find(Part == i);
        if(Indices.n_elem == 0) continue;
        
        NodeClusterRelativeSize(i-1) = arma::sum(PWei(Indices));
        
        for(unsigned int j = 0; j < Indices.n_elem; j++) {
            NodeClusterCenters.row(i-1) += Data.row(Indices(j)) * PWei(Indices(j)) / NodeClusterRelativeSize(i-1);
        }
    }
    
    double TotalWeight = arma::sum(PWei);
    arma::vec n_j = NodeClusterRelativeSize;  // Keep absolute counts
    NodeClusterRelativeSize /= TotalWeight;    // Now it's relative
    
    // Standard elastic graph term (from original code)
    NodeClusterCenters.each_col() %= NodeClusterRelativeSize;
    LMat.diag(0) += NodeClusterRelativeSize;
    
    // -*- Age penalty integration -*-
    // Add eta * n_j to diagonal (to match R proximal update denominator
    // from previous function: 1 + eta * n_j,
    // to account for differences in cluster size)
    LMat.diag(0) += eta * (n_j / TotalWeight);
    
    // Add eta * n_j * target to RHS (to match R numerator term from previous
    // function)
    for(unsigned int j = 0; j < NumberOfNodes; j++) {
        NodeClusterCenters.row(j) += eta * (n_j(j) / TotalWeight) * NAT.row(j);
    }
    
    // Solve: (L + diag(n_j/W) + eta * diag(n_j/W)) * Y = weighted_centroids + eta * diag(n_j/W) * targets
    arma::mat FinalVal;
    if(FastSolve) {
        FinalVal = arma::solve(LMat, NodeClusterCenters, arma::solve_opts::fast);
    } else {
        FinalVal = arma::solve(LMat, NodeClusterCenters);
    }
    
    return FinalVal;
}










