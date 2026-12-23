#define ARMA_64BIT_WORD 1
#include <RcppArmadillo.h>
#include <RcppArmadilloExtensions/sample.h>
using namespace arma;
// Many functions below are adapted from the PCDP implementation:
// https://github.com/adombowsky/clic/blob/main/rcppfuncts/sampling.cpp
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
double ldmvnorm_arma(vec y, vec mu, mat Sigma, int d){
  double C = -d * 0.5 * log(2*datum::pi);
  double D = - 0.5 * log_det_sympd(Sigma);
  double E = - 0.5 * dot(y - mu, inv_sympd(Sigma) * (y-mu));
  double x = C + D + E;
  return(x);
}

// [[Rcpp::export]]
double ldnorm_arma(double y, double mu, double sigma){
  double C = - 0.5 * log(2*datum::pi);
  double D = - log(sigma);
  double E = - 0.5 * pow((y-mu)/sigma,2);
  double x = C + D + E;
  return(x);
}

//[[Rcpp::export]]
double rbeta_arma(double a, double b) {
  double x = Rcpp::rgamma(1,a,1)(0);
  double y = Rcpp::rgamma(1,b,1)(0);
  double z = x/(x+y);
  return(z);
}

// [[Rcpp::export]]
vec rmvnorm_arma(vec mu, mat Sigma){
  int p = mu.n_rows;
  vec x = mu + chol(Sigma,"lower") * randn(p);
  return(x);
}

// [[Rcpp::export]]
double rnorm_arma(double mu, double sigma){
  double x = mu + sigma * as_scalar(randn(1));
  return(x);
}

// [[Rcpp::export]]
mat rinvwishart_arma(int nu, mat Psi){
  int p = Psi.n_rows;
  int nu_inv = nu + p - 1;
  mat Psi_inv = inv_sympd(Psi);
  mat Y = zeros(p, nu_inv);
  for (int i = 0; i<nu_inv; i++){
    Y.col(i) = rmvnorm_arma(zeros(p,1), Psi_inv);
  }
  mat S_Y = Y * Y.t();
  return(inv_sympd(S_Y));
}
// [[Rcpp::export]]
int sample_arma(const vec& probs) {
  double u = R::runif(0,1);
  double cum = 0.0;
  for (int i=0; i<probs.n_elem; i++) {
    cum += probs(i);
    if (u < cum) return i+1;
  }
  return probs.n_elem;
}

// [[Rcpp::export]]
// for computing the unsigned Stirling numbers of the first kind
// note: rows and columns go from 0:N-1, so best to set N=N+1
mat stirling(int N) {
  mat stir = eye(N,N);
  for (int n = 2; n < N; n++) {
    for (int m = 1; m < n; m++ ) {
      stir(n, m) = stir(n-1, m-1) + (n-1)*stir(n-1, m);
    }
  }
  return(stir);
}
// [[Rcpp::export]]
double f1func(double theta1,double X1,double sigma1){
  double out1=0.0;
  out1=ldnorm_arma(X1,theta1,sigma1);
  return(out1);
}
// [[Rcpp::export]]
double f2func(double theta2,double X2,double sigma2){
  double out2=0.0;
  out2=ldnorm_arma(X2,theta2,sigma2);
    return(out2);
}
// [[Rcpp::export]]
// from https://github.com/danieledurante/ESBM/blob/master/Source/stirling.cpp
// computes the log-stirling numbers
mat lstirling(int n){
  mat LogS(n+1,n+1);  LogS.fill(-datum::inf);
  
  // Fill the starting values
  LogS(0,0) = 0;
  LogS(1,1) = 0;
  
  for(int i = 2; i <= n; i++){
    for(int j = 1; j < i; j++){
      LogS(i,j) = LogS(i-1,j) + std::log(i-1 + std::exp(LogS(i-1,j-1) - LogS(i-1,j))); 
    }
    LogS(i,i)  = 0;
  }
  return(LogS);
}

// [[Rcpp::export]]
int gibbs_m_kk(int n_kk, double rho, double psi_k, double psi_k_prime) {
  mat ls = lstirling(n_kk);
  vec lprbs = zeros(n_kk+1);
  for (int m = 0; m <= n_kk; m++) {
    lprbs(m) = ls(n_kk, m) + m * (log(rho) + log(psi_k) + log(psi_k_prime));
  }
  vec prbs = exp(lprbs - max(lprbs));
  int m_kk = sample_arma(prbs/sum(prbs)) - 1;
  return(m_kk);
}

// [[Rcpp::export]]
mat gibbs_M_eachgroup(mat N, double rho, vec Psi, vec Psi_prime) {
  int K = Psi.n_rows;
  int K_prime = Psi_prime.n_rows;
  mat M = zeros(K, K_prime);
  for (int k=0; k<K; k++) {
    for (int k_prime=0; k_prime<K_prime; k_prime++) {
      if (N(k,k_prime)==0) {
        continue;
      } else {
        M(k, k_prime) = gibbs_m_kk(N(k,k_prime), rho, Psi(k), Psi_prime(k_prime));
      }
    }
  }
  return(M);
}


// [[Rcpp::export]]
double gibbs_rho_grid(vec rho_grid,vec r_sum, vec n_sum) {
  int W = rho_grid.n_rows;
  int J=r_sum.n_rows;
  vec lp = zeros(W,1);
  for (int w=0; w<W; w++) {
    lp(w) = 0;
    for(int j=0;j<J;j++){
      lp(w)=lp(w)+(r_sum(j)-1)*log(rho_grid(w))+log(rho_grid(w)+n_sum(j))
      +lgamma(rho_grid(w)+1)+lgamma(n_sum(j))-lgamma(rho_grid(w)+1+n_sum(j));
    }
  }
  vec p = exp(lp - max(lp));
  int rho_index = sample_arma(p/sum(p)) - 1;
  return(rho_grid(rho_index));
}
// [[Rcpp::export]]
mat gibbs_C_eachgroup(vec c1, vec c2, double rho,
                                   int L1, int L2,
                                   vec theta1, vec theta2,
                                   vec X1, vec X2,
                                   vec q1, vec q2,
                                   double sigma1, double sigma2){
  int n = X1.n_rows;
  int n_k1 = n;
  int n_k1k2 = n;
  vec lp1 = zeros(L1,1);
  vec p1 = zeros(L1,1);
  vec lp2 = zeros(L2,1);
  vec p2 = zeros(L2,1);
  for (int i=0; i<n; i++){
    // first sample c1
    for (int k1=0; k1<L1;k1++) {
      if (c1(i)==k1+1) {
        n_k1 = sum((c1==k1+1) % (c2==c2(i))) - 1;
      } else {
        n_k1 = sum((c1==k1+1) % (c2==c2(i)));
      }
      lp1(k1) = log(rho * q1(k1) * q2(c2(i)-1)  + n_k1) + f1func(theta1(k1),X1(i), sigma1);
    }
    p1 = exp(lp1 - max(lp1));
    c1(i) = sample_arma(p1/sum(p1));
    // next sample c2
    for (int k2=0; k2<L2; k2++) {
      if (c2(i)==k2+1) {
        n_k1k2 =  sum( (c1 == c1(i)) % (c2== k2+1) ) -1;
      } else {
        n_k1k2 =  sum( (c1 == c1(i)) % (c2== k2+1) );
      }
      lp2(k2) = log(rho*q1(c1(i)-1)*q2(k2) + n_k1k2) + f2func(theta2(k2),X2(i), sigma2);
    }
    p2 = exp(lp2 - max(lp2));
    c2(i) = sample_arma(p2/sum(p2));
  }
  return(join_horiz(c1,c2));
}
// [[Rcpp::export]]
mat gibbs_C_eachgroup_jitter(vec c1, vec c2, double rho,
                      int L1, int L2,
                      vec theta1, vec theta2,
                      vec X1, vec X2,
                      vec q1, vec q2,
                      double sigma1, double sigma2){
  int n = X1.n_rows;
  int n_k1 = n;
  int n_k1k2 = n;
  vec lp1 = zeros(L1,1);
  vec p1 = zeros(L1,1);
  vec lp2 = zeros(L2,1);
  vec p2 = zeros(L2,1);
  int b = Rcpp::rbinom(1,1,0.5)(0);
  if (b==1){
    for (int i=0; i<n; i++){
      // first sample c1
      for (int k1=0; k1<L1;k1++) {
        if (c1(i)==k1+1) {
          n_k1 = sum((c1==k1+1) % (c2==c2(i))) - 1;
        } else {
          n_k1 = sum((c1==k1+1) % (c2==c2(i)));
        }
        lp1(k1) = log(rho * q1(k1) * q2(c2(i)-1)  + n_k1) + f1func(theta1(k1),X1(i), sigma1);
      }
      p1 = exp(lp1 - max(lp1));
      c1(i) = sample_arma(p1/sum(p1));
      // next sample c2
      for (int k2=0; k2<L2; k2++) {
        if (c2(i)==k2+1) {
          n_k1k2 =  sum( (c1 == c1(i)) % (c2== k2+1) ) -1;
        } else {
          n_k1k2 =  sum( (c1 == c1(i)) % (c2== k2+1) );
        }
        lp2(k2) = log(rho*q1(c1(i)-1)*q2(k2) + n_k1k2) + f2func(theta2(k2),X2(i), sigma2);
      }
      p2 = exp(lp2 - max(lp2));
      c2(i) = sample_arma(p2/sum(p2));
    }
  }else{
    for (int i=0; i<n; i++){
      // first sample c2
      for (int k2=0; k2<L2;k2++) {
        if (c2(i)==k2+1) {
          n_k1 = sum((c1 == c1(i)) % (c2== k2+1)) - 1;
        } else {
          n_k1 = sum((c1 == c1(i)) % (c2== k2+1));
        }
        lp2(k2) = log(rho * q2(k2)*q1(c1(i)-1) + n_k1) + f2func(theta2(k2), X2(i), sigma2);
      }
      p2 = exp(lp2 - max(lp2));
      c2(i) = sample_arma(p2/sum(p2));
      // next sample c1
      for (int k1=0; k1<L1; k1++) {
        if (c1(i)==k1+1) {
          n_k1k2 =  sum( (c2 == c2(i)) % (c1== k1+1) ) -1;
        } else {
          n_k1k2 =  sum( (c2 == c2(i)) % (c1== k1+1) );
        }
        lp1(k1) = log(rho*q2(c2(i)-1)*q1(k1) + n_k1k2) + f1func(theta1(k1), X1(i), sigma1);
      }
      p1 = exp(lp1 - max(lp1));
      c1(i) = sample_arma(p1/sum(p1));
    }
  }
  return(join_horiz(c1,c2));
}


// [[Rcpp::export]]
vec gibbs_gamma(vec q1_small, vec q2_small,
                double alpha1, double beta1,
                double alpha2, double beta2) {
  
  int K1 = q1_small.n_rows;
  int K2 = q2_small.n_rows;
  
  vec y1 = zeros(K1-1);
  vec y2 = zeros(K2-1);
  
  for (int i = 0; i < K1-1; i++) {
    
    double q = q1_small(i);
    
    if (q == 1.0) {
      q = std::nextafter(1.0, 0.0);
    }
    
    y1(i) = std::log1p(-q);
  }
  
  for (int i = 0; i < K2-1; i++) {
    
    double q = q2_small(i);
    
    if (q == 1.0) {
      q = std::nextafter(1.0, 0.0);
    }
    
    y2(i) = std::log1p(-q);
  }
  
  double shape1 = alpha1 + K1 - 1;
  double shape2 = alpha2 + K2 - 1;
  
  double rate1 = beta1 - sum(y1);
  double rate2 = beta2 - sum(y2);
  
  double scale1 = 1.0 / rate1;
  double scale2 = 1.0 / rate2;
  double gamma1 = randg<double>(
    arma::distr_param(shape1, scale1)
  );
  
  double gamma2 = randg<double>(
    arma::distr_param(shape2, scale2)
  );
  
  vec res = {gamma1, gamma2};
  
  return res;
}

// [[Rcpp::export]]
vec gibbs_q_small(double ga, vec r_sum1, vec r_sum2){
  int K = r_sum1.n_rows;
  vec q_small = zeros(K);
  for (unsigned int i = 0; i < K-1; i++) {
    q_small(i) = rbeta_arma(1+r_sum1(i),ga+r_sum2(i));
  }
  return(q_small);
}
vec calcu_q(vec q_small){
  int K=q_small.n_rows;
  vec q=zeros(K,1);
  double q_mul=1;
  for(int k=0;k<K-1;k++){
    q(k)=q_mul*q_small(k);
    q_mul=q_mul*(1-q_small(k));
  }
  q(K-1)=q_mul;
  return(q);
}
// [[Rcpp::export]]
vec gibbs_theta_multiview(double mu0, double sigma0,
                                double sigma,
                                vec X,vec c,int L) {
  vec theta = zeros(L,1);
  double mu_l = 0.0;
  double sigma_l = 1.0;
  int n_l = X.n_rows;
  arma::vec X_l = X;
  for (int l=0; l<L; l++) {
    n_l = sum(c == l+1);
    if (n_l==0) {
      theta(l) = mu0 + sigma0*randn();
    } else {
      X_l = X.rows(find(c==l+1));
      sigma_l = pow( (1/pow(sigma0,2.0)) + (n_l/pow(sigma,2.0)), -0.5);
      mu_l = pow(sigma_l,2.0) * ( (mu0/pow(sigma0,2.0)) + (sum(X_l)/pow(sigma,2.0))  );
      theta(l) = mu_l + sigma_l * randn();
    }
  }
  return(theta);
}
// [[Rcpp::export]]
double gibbs_sigma_multiview(double alpha, double beta,
                             vec theta,
                             vec X,
                             vec c,
                             int L) {
  int n = X.n_rows;
  vec ssqvec = zeros(L,1);
  int n_l = n;
  for (int l=0; l<L; l++) {
    n_l = sum(c==l+1);
    ssqvec(l) = as_scalar(arma::sum(square( X.rows(find(c == l+1)) - theta(l) * arma::ones(n_l,1)) ));
  }
  double ssq = arma::sum(ssqvec);
  double alpha_star = alpha + 0.5*n;
  double beta_star = beta + 0.5 * ssq;
  return( pow(Rcpp::rgamma(1, alpha_star, 1.0/beta_star)(0), -0.5));
}
vec initial_q(double gamma,int K){
  vec q_small=zeros(K,1);
  vec q=zeros(K,1);
  double q_mul=1;
  for(int i=0;i<K-1;i++){
    q_small(i)=rbeta_arma(1,gamma);
    q(i)=q_mul*q_small(i);
    q_mul=q_mul*(1-q_small(i));
  }
  double k=sum(q);
  q(K-1)=1-k;
  return(q);
}
// [[Rcpp::export]]
mat arma_table(vec c1, vec c2, int K1, int K2){
  mat N = zeros(K1,K2);
  for (int k1 = 0; k1<K1; k1++) {
    for (int k2 = 0; k2<K2; k2++) {
      N(k1,k2) = sum((c1==k1+1) % (c2==k2+1));
    }
  }
  return(N);
}
// [[Rcpp::export]]
Rcpp::List grid_gibbs(vec n, mat X,
                       double mu01, double sigma01,
                       double mu02, double sigma02,
                       double alpha1, double beta1,
                       double alpha2, double beta2,
                       double a1, double b1,
                       double a2, double b2,
                       int K1, int K2,
                       vec rho_grid,
                       int R) {
  // initialization
  
  double gamma1=1;
  double gamma2=1;
  vec q1=zeros(K1);
  vec q2=zeros(K2);
  q1 = initial_q(gamma1,K1);
  q2 = initial_q(gamma2,K2);
  int J=n.n_rows;
  mat c1 = zeros(sum(n),1);
  mat c2 = zeros(sum(n),1);
  vec n_sum=zeros(J+1,1);
  vec r_sum=zeros(J,1);
  vec r1_sum1=zeros(K1,1);
  vec r1_sum2=zeros(K1,1);
  vec r2_sum1=zeros(K2,1);
  vec r2_sum2=zeros(K2,1);
  vec q1_small=zeros(K1,1);
  vec q2_small=zeros(K2,1);
  n_sum(0)=0;
  for(int j=1;j<J+1;j++){
    n_sum(j)=n_sum(j-1)+n(j-1);
  }
  for(int i=0;i<sum(n);i++){
    c1(i) = sample_arma(q1);
    c2(i) = sample_arma(q2);
  }
  mat c1_out = zeros(R,sum(n));
  c1_out.row(0) = c1.t();
  mat c2_out = zeros(R,sum(n));
  c2_out.row(0) = c2.t();
  cube N(K1, K2, J, arma::fill::zeros);
  cube M(K1, K2, J, arma::fill::zeros);
  for(int j=0;j<J;j++){
    vec c1j=zeros(n(j),1);
    vec c2j=zeros(n(j),1);
    c1j=c1.col(0).subvec(n_sum(j),n_sum(j+1)-1);
    c2j=c2.col(0).subvec(n_sum(j),n_sum(j+1)-1);
    N.slice(j) = arma_table(c1j,c2j,K1,K2);
    M.slice(j) = N.slice(j);
  }
  int W = rho_grid.n_elem;
  int rho_index = sample_arma((1.0/W) * ones(W,1))-1;
  double rho = rho_grid(rho_index);
  vec rho_out = ones(R);
  vec gam1_out = ones(R);
  vec gam2_out = ones(R);
  vec gamma_vec=ones(2,1);
  vec theta1 = zeros(K1,1);
  vec theta2 = zeros(K2,1);
  double sigma1 = 1.0;
  double sigma2 = 1.0;
  vec X1=X.col(0);
  vec X2=X.col(1);
  // sampling
  for (int r=1; r<R; r++) {
    // sample c and M
    for(int j=0;j<J;j++){
      //sample c
      vec c1j=zeros(n(j),1);
      vec c2j=zeros(n(j),1);
      mat Cmat=zeros(n(j),2);
      c1j=c1.col(0).subvec(n_sum(j),n_sum(j+1)-1);
      c2j=c2.col(0).subvec(n_sum(j),n_sum(j+1)-1);
      int nj=n(j);
      vec X1j=X1.subvec(n_sum(j),n_sum(j+1)-1);
      vec X2j=X2.subvec(n_sum(j),n_sum(j+1)-1);
      Cmat = gibbs_C_eachgroup(c1j, c2j, rho, K1, K2, theta1, theta2,
                               X1j, X2j, q1, q2, sigma1, sigma2);
      c1.col(0).subvec(n_sum(j),n_sum(j+1)-1) = Cmat.col(0);
      c2.col(0).subvec(n_sum(j),n_sum(j+1)-1) = Cmat.col(1);
      N.slice(j) = arma_table(Cmat.col(0),Cmat.col(1),K1,K2);
      //sample M
      M.slice(j) = gibbs_M_eachgroup(N.slice(j),rho,q1,q2);
    }
    // sample q1 and q2
    for(int k1=0;k1<K1-1;k1++){
      r1_sum1(k1)=accu(M.row(k1));
      if(k1==0){
        r1_sum2(k1)=accu(M)-r1_sum1(k1);
      }else{
        r1_sum2(k1)=r1_sum2(k1-1)-r1_sum1(k1);
      }
    }
    for(int k2=0;k2<K2-1;k2++){
      r2_sum1(k2)=accu(M.col(k2));
      if(k2==0){
        r2_sum2(k2)=accu(M)-r2_sum1(k2);
      }else{
        r2_sum2(k2)=r2_sum2(k2-1)-r2_sum1(k2);
      }
    }
    q1_small = gibbs_q_small(gamma1, r1_sum1, r1_sum2);
    q2_small = gibbs_q_small(gamma2, r2_sum1, r2_sum2);
    q1=calcu_q(q1_small);
    q2=calcu_q(q2_small);
    // sample rho
    for(int j=0;j<J;j++){
      r_sum(j) = accu(M.slice(j));
    }
    rho = gibbs_rho_grid(rho_grid,r_sum, n);
    //sample gamma
    gamma_vec=gibbs_gamma(q1_small,q2_small, a1,b1,a2,b2);
    gamma1=gamma_vec(0);
    gamma2=gamma_vec(1);
    // sample theta
    theta1 = gibbs_theta_multiview(mu01, sigma01,
                                   sigma1,
                                   X.col(0),
                                   c1,
                                   K1);
    theta2 = gibbs_theta_multiview(mu02, sigma02,
                                   sigma2,
                                   X.col(1),
                                   c2,
                                   K2);
    // sample sigma
    sigma1 = gibbs_sigma_multiview(alpha1, beta1,
                                   theta1,
                                   X.col(0),
                                   c1,
                                   K1);
    sigma2 = gibbs_sigma_multiview(alpha2, beta2,
                                   theta2,
                                   X.col(1),
                                   c2,
                                   K2);
    // saving
    rho_out(r) = rho;
    c1_out.row(r) = c1.t();
    c2_out.row(r) = c2.t();
    gam1_out(r) = gamma1;
    gam2_out(r) = gamma2;
  }
  return(Rcpp::List::create(Rcpp::Named("rho") = rho_out,
                      Rcpp::Named("c1") = c1_out,
                      Rcpp::Named("c2") = c2_out,Rcpp::Named("gam1") = gam1_out,
                      Rcpp::Named("gam2") = gam2_out));
}
// [[Rcpp::export]]
Rcpp::List grid_gibbs_realdata(vec n, mat X,
                                vec c1_0, vec c2_0,
                      double mu01, double sigma01,
                      double mu02, double sigma02,
                      double alpha1, double beta1,
                      double alpha2, double beta2,
                      double a1, double b1,
                      double a2, double b2,
                      int K1, int K2,
                      vec rho_grid,
                      int R) {
  // initialization
  mat c1 = zeros(sum(n),1);
  mat c2 = zeros(sum(n),1);
  double gamma1=1;
  double gamma2=1;
  vec q1=zeros(K1);
  vec q2=zeros(K2);
  q1 = initial_q(gamma1,K1);
  q2 = initial_q(gamma2,K2);
  int J=n.n_rows;
  vec n_sum=zeros(J+1,1);
  vec r_sum=zeros(J,1);
  vec r1_sum1=zeros(K1,1);
  vec r1_sum2=zeros(K1,1);
  vec r2_sum1=zeros(K2,1);
  vec r2_sum2=zeros(K2,1);
  vec q1_small=zeros(K1,1);
  vec q2_small=zeros(K2,1);
  n_sum(0)=0;
  for(int j=1;j<J+1;j++){
    n_sum(j)=n_sum(j-1)+n(j-1);
  }
  mat c1_out = zeros(R,sum(n));
  c1_out.row(0) = c1_0.t();
  mat c2_out = zeros(R,sum(n));
  c2_out.row(0) = c2_0.t();
  c1.col(0)=c1_0;
  c2.col(0)=c2_0;
  cube N(K1, K2, J, arma::fill::zeros);
  cube M(K1, K2, J, arma::fill::zeros);
  for(int j=0;j<J;j++){
    vec c1j=zeros(n(j),1);
    vec c2j=zeros(n(j),1);
    c1j=c1_0.subvec(n_sum(j),n_sum(j+1)-1);
    c2j=c2_0.col(0).subvec(n_sum(j),n_sum(j+1)-1);
    N.slice(j) = arma_table(c1j,c2j,K1,K2);
    M.slice(j) = N.slice(j);
  }
  int W = rho_grid.n_elem;
  int rho_index = sample_arma((1.0/W) * ones(W,1))-1;
  double rho = rho_grid(rho_index);
  vec rho_out = ones(R);
  vec gamma_vec=ones(2,1);
  vec theta1 = zeros(K1,1);
  vec theta2 = zeros(K2,1);
  double sigma1 = 1.0;
  double sigma2 = 1.0;
  vec X1=X.col(0);
  vec X2=X.col(1);
  // sampling
  for (int r=1; r<R; r++) {
    // sample M
    for(int j=0;j<J;j++){
      //sample M
      M.slice(j) = gibbs_M_eachgroup(N.slice(j),rho,q1,q2);
    }
    // sample q1 and q2
    for(int k1=0;k1<K1-1;k1++){
      r1_sum1(k1)=accu(M.row(k1));
      if(k1==0){
        r1_sum2(k1)=accu(M)-r1_sum1(k1);
      }else{
        r1_sum2(k1)=r1_sum2(k1-1)-r1_sum1(k1);
      }
    }
    for(int k2=0;k2<K2-1;k2++){
      r2_sum1(k2)=accu(M.col(k2));
      if(k2==0){
        r2_sum2(k2)=accu(M)-r2_sum1(k2);
      }else{
        r2_sum2(k2)=r2_sum2(k2-1)-r2_sum1(k2);
      }
    }
    q1_small = gibbs_q_small(gamma1, r1_sum1, r1_sum2);
    q2_small = gibbs_q_small(gamma2, r2_sum1, r2_sum2);
    q1=calcu_q(q1_small);
    q2=calcu_q(q2_small);
    // sample rho
    for(int j=0;j<J;j++){
      r_sum(j) = accu(M.slice(j));
    }
    rho = gibbs_rho_grid(rho_grid,r_sum, n);
    //sample gamma
    gamma_vec=gibbs_gamma(q1_small,q2_small, a1,b1,a2,b2);
    gamma1=gamma_vec(0);
    gamma2=gamma_vec(1);
    // sample theta
    theta1 = gibbs_theta_multiview(mu01, sigma01,
                                   sigma1,
                                   X.col(0),
                                   c1,
                                   K1);
    theta2 = gibbs_theta_multiview(mu02, sigma02,
                                   sigma2,
                                   X.col(1),
                                   c2,
                                   K2);
    // sample sigma
    sigma1 = gibbs_sigma_multiview(alpha1, beta1,
                                   theta1,
                                   X.col(0),
                                   c1,
                                   K1);
    sigma2 = gibbs_sigma_multiview(alpha2, beta2,
                                   theta2,
                                   X.col(1),
                                   c2,
                                   K2);
    //sample c
    for(int j=0;j<J;j++){
      vec c1j=zeros(n(j),1);
      vec c2j=zeros(n(j),1);
      mat Cmat=zeros(n(j),2);
      c1j=c1.col(0).subvec(n_sum(j),n_sum(j+1)-1);
      c2j=c2.col(0).subvec(n_sum(j),n_sum(j+1)-1);
      int nj=n(j);
      vec X1j=X1.subvec(n_sum(j),n_sum(j+1)-1);
      vec X2j=X2.subvec(n_sum(j),n_sum(j+1)-1);
      Cmat = gibbs_C_eachgroup_jitter(c1j, c2j, rho, K1, K2, theta1, theta2,
                               X1j, X2j, q1, q2, sigma1, sigma2);
      c1.col(0).subvec(n_sum(j),n_sum(j+1)-1) = Cmat.col(0);
      c2.col(0).subvec(n_sum(j),n_sum(j+1)-1) = Cmat.col(1);
      N.slice(j) = arma_table(Cmat.col(0),Cmat.col(1),K1,K2);
    }
    // saving
    rho_out(r) = rho;
    c1_out.row(r) = c1.t();
    c2_out.row(r) = c2.t();
    
  }
  return(Rcpp::List::create(Rcpp::Named("rho") = rho_out,
                            Rcpp::Named("c1") = c1_out,
                            Rcpp::Named("c2") = c2_out));
}



//multivariate
// [[Rcpp::export]]
mat gibbs_C_eachgroup_multivariate(vec c1, vec c2, double rho,
                               int L1, int L2,
                               mat theta1, mat theta2,
                               mat X1, mat X2,
                               vec q1, vec q2,
                               vec sigma1, vec sigma2){
  int n = X1.n_rows;
  int n_k1 = n;
  int n_k1k2 = n;
  vec lp1 = zeros(L1,1);
  vec p1 = zeros(L1,1);
  vec lp2 = zeros(L2,1);
  vec p2 = zeros(L2,1);
  for (int i=0; i<n; i++){
    // first sample c1
    for (int k1=0; k1<L1;k1++) {
      if (c1(i)==k1+1) {
        n_k1 = sum((c1==k1+1) % (c2==c2(i))) - 1;
      } else {
        n_k1 = sum((c1==k1+1) % (c2==c2(i)));
      }
      lp1(k1) = log(rho * q1(k1)* q2(c2(i)-1)  + n_k1) +
        as_scalar(sum(log_normpdf(X1.row(i).t(), theta1.row(k1).t(), sigma1)));
    }
    p1 = exp(lp1 - max(lp1));
    c1(i) = sample_arma(p1/sum(p1));
    // next sample c2
    for (int k2=0; k2<L2; k2++) {
      if (c2(i)==k2+1) {
        n_k1k2 =  sum( (c1 == c1(i)) % (c2== k2+1) ) -1;
      } else {
        n_k1k2 =  sum( (c1 == c1(i)) % (c2== k2+1) );
      }
      lp2(k2) = log(rho*q1(c1(i)-1)*q2(k2) + n_k1k2) +
        as_scalar(sum(log_normpdf(X2.row(i).t(), theta2.row(k2).t(), sigma2)));
    }
    p2 = exp(lp2 - max(lp2));
    c2(i) = sample_arma(p2/sum(p2));
  }
  return(join_horiz(c1,c2));
}

// [[Rcpp::export]]
mat gibbs_theta_multivariate(vec mu0, 
                                   mat sigma0,
                                   mat sigma,
                                   mat X,
                                   vec c,
                                   int L) {
  int p = X.n_cols;
  mat theta = zeros(L,p);
  vec mu_l = zeros(p,1);
  mat sigma_l = eye(p,p);
  mat sigma0_inv = inv_sympd(sigma0);
  mat sigma_inv = inv_sympd(sigma);
  int n_l = X.n_rows;
  mat X_l = X;
  for (int l=0; l<L; l++) {
    n_l = sum(c == l+1);
    if (n_l==0) {
      theta.row(l) = (mu0 + chol(sigma0, "lower")*arma::randn(p,1)).t();
    } else {
      X_l = X.rows(find(c==l+1));
      sigma_l = inv_sympd( sigma0_inv + n_l *  sigma_inv );
      mu_l = sigma_l * ( sigma0_inv * mu0 + n_l * sigma_inv * mean(X_l,0).t() );
      theta.row(l) = (mu_l + chol(sigma_l, "lower") * randn(p,1)).t();
    }
  }
  return(theta);
}

// [[Rcpp::export]]
double gibbs_sigma_multivariate(double alpha, double beta,
                                mat theta,
                                mat X,
                                vec c,
                                int L) {
  int n = X.n_rows;
  int p = X.n_cols;
  vec ssqvec = zeros(n,1);
  for (int i=0; i<n; i++) {
    ssqvec(i) = sum(square(X.row(i) - theta.row(c(i)-1)));
  }
  double ssq = sum(ssqvec);
  double alpha_star = alpha + 0.5*n*p;
  double beta_star = beta + 0.5 * ssq;
  return( pow(Rcpp::rgamma(1, alpha_star, 1.0/beta_star)(0), -0.5));
}


// [[Rcpp::export]]
Rcpp::List gibbs_markov_multivariate(vec n,
                               mat X1, mat X2,
                               vec mu01, mat sigma01,
                               vec mu02, mat sigma02,
                               double alpha1, double beta1,
                               double alpha2, double beta2,
                               int K1, int K2,
                               double a1, double b1,
                               double a2, double b2,
                               vec rho_grid,
                               int R) {
  // initialization
  int p1 = X1.n_cols;
  int p2 = X2.n_cols;
  double gamma1=1;
  double gamma2=1;
  vec q1=zeros(K1);
  vec q2=zeros(K2);
  q1 = initial_q(gamma1,K1);
  q2 = initial_q(gamma2,K2);
  int J=n.n_rows;
  mat c1 = zeros(sum(n),1);
  mat c2 = zeros(sum(n),1);
  vec n_sum=zeros(J+1,1);
  vec r_sum=zeros(J,1);
  vec r1_sum1=zeros(K1,1);
  vec r1_sum2=zeros(K1,1);
  vec r2_sum1=zeros(K2,1);
  vec r2_sum2=zeros(K2,1);
  vec q1_small=zeros(K1,1);
  vec q2_small=zeros(K2,1);
  n_sum(0)=0;
  for(int j=1;j<J+1;j++){
    n_sum(j)=n_sum(j-1)+n(j-1);
  }
  for (int i=0; i<sum(n); i++) {
    c1(i) = sample_arma(q1);
    c2(i) = sample_arma(q2);
  }
  mat c1_out = zeros(R,sum(n));
  c1_out.row(0) = c1.t();
  mat c2_out = zeros(R,sum(n));
  c2_out.row(0) = c2.t();
  cube N(K1, K2, J, arma::fill::zeros);
  cube M(K1, K2, J, arma::fill::zeros);
  for(int j=0;j<J;j++){
    vec c1j=zeros(n(j),1);
    vec c2j=zeros(n(j),1);
    c1j=c1.col(0).subvec(n_sum(j),n_sum(j+1)-1);
    c2j=c2.col(0).subvec(n_sum(j),n_sum(j+1)-1);
    N.slice(j) = arma_table(c1j,c2j,K1,K2);
    M.slice(j) = N.slice(j);
  }
  int W = rho_grid.n_elem;
  int rho_index = sample_arma((1.0/W) * ones(W,1)) - 1;
  double rho = rho_grid(rho_index);
  vec rho_out = ones(R);
  vec gam1_out = ones(R);
  vec gam2_out = ones(R);
  vec gamma_vec=ones(2,1);
  mat theta1 = zeros(K1,p1);
  mat theta2 = zeros(K2,p2);
  double sigma1 = 1.0;
  double sigma2 = 1.0;
  // sampling
  for (int r=1; r<R; r++) {
    //sampling c and M
    for(int j=0;j<J;j++){
      // sample c
      vec c1j=zeros(n(j),1);
      vec c2j=zeros(n(j),1);
      mat Cmat=zeros(n(j),2);
      c1j=c1.col(0).subvec(n_sum(j),n_sum(j+1)-1);
      c2j=c2.col(0).subvec(n_sum(j),n_sum(j+1)-1);
      int nj=n(j);
      mat X1j=X1.rows(n_sum(j),n_sum(j+1)-1);
      mat X2j=X2.rows(n_sum(j),n_sum(j+1)-1);
      Cmat = gibbs_C_eachgroup_multivariate(c1j, c2j, rho,
                                            K1, K2,
                                            theta1, theta2,
                                            X1j, X2j,
                                            q1, q2,
                                            sigma1*ones(p1), sigma2*ones(p2));
      c1.col(0).subvec(n_sum(j),n_sum(j+1)-1) = Cmat.col(0);
      c2.col(0).subvec(n_sum(j),n_sum(j+1)-1) = Cmat.col(1);
      N.slice(j) = arma_table(Cmat.col(0),Cmat.col(1),K1,K2);
      //sample M
      M.slice(j) = gibbs_M_eachgroup(N.slice(j),rho,q1,q2);
    }
    // sample q1 and q2
    for(int k1=0;k1<K1-1;k1++){
      r1_sum1(k1)=accu(M.row(k1));
      if(k1==0){
        r1_sum2(k1)=accu(M)-r1_sum1(k1);
      }else{
        r1_sum2(k1)=r1_sum2(k1-1)-r1_sum1(k1);
      }
    }
    for(int k2=0;k2<K2-1;k2++){
      r2_sum1(k2)=accu(M.col(k2));
      if(k2==0){
        r2_sum2(k2)=accu(M)-r2_sum1(k2);
      }else{
        r2_sum2(k2)=r2_sum2(k2-1)-r2_sum1(k2);
      }
    }
    q1_small = gibbs_q_small(gamma1, r1_sum1, r1_sum2);
    q2_small = gibbs_q_small(gamma2, r2_sum1, r2_sum2);
    q1=calcu_q(q1_small);
    q2=calcu_q(q2_small);
    // sample rho
    for(int j=0;j<J;j++){
      r_sum(j) = accu(M.slice(j));
    }
    rho = gibbs_rho_grid(rho_grid,r_sum, n);
    //sample gamma
    gamma_vec=gibbs_gamma(q1_small,q2_small, a1,b1,a2,b2);
    gamma1=gamma_vec(0);
    gamma2=gamma_vec(1);
    // sample theta
    theta1 = gibbs_theta_multivariate(mu01, 
                                      sigma01,
                                      pow(sigma1,2.0)*eye(p1,p1),
                                      X1,
                                      c1,
                                      K1);
    theta2 = gibbs_theta_multivariate(mu02, 
                                      sigma02,
                                      pow(sigma2,2.0)*eye(p2,p2),
                                      X2,
                                      c2,
                                      K2);
    // sample sigma
    sigma1 = gibbs_sigma_multivariate(alpha1, beta1,
                                      theta1,
                                      X1,
                                      c1,
                                      K1);
    sigma2 = gibbs_sigma_multivariate(alpha2, beta2,
                                      theta2,
                                      X2,
                                      c2,
                                      K2);
    // saving
    rho_out(r) = rho;
    c1_out.row(r) = c1.t();
    c2_out.row(r) = c2.t();
    gam1_out(r)=gamma1;
    gam2_out(r)=gamma2;
  }
  return(Rcpp::List::create(Rcpp::Named("rho") = rho_out,
                            Rcpp::Named("c1") = c1_out,
                            Rcpp::Named("c2") = c2_out,
                            Rcpp::Named("gamma1") = gam1_out,
                            Rcpp::Named("gamma2") = gam2_out));
}

// [[Rcpp::export]]
mat gibbs_C_eachgroup_multivariate_jitter(vec c1, vec c2, double rho,
                                   int L1, int L2,
                                   mat theta1, mat theta2,
                                   mat X1, mat X2,
                                   vec q1, vec q2,
                                   vec sigma1, vec sigma2){
  int n = X1.n_rows;
  int n_k1 = n;
  int n_k1k2 = n;
  vec lp1 = zeros(L1,1);
  vec p1 = zeros(L1,1);
  vec lp2 = zeros(L2,1);
  vec p2 = zeros(L2,1);
  int b = Rcpp::rbinom(1,1,0.5)(0);
  if (b==1){
    uvec order1 = arma::randperm(n);
    for (int t=0; t<n; t++){
        int i = order1(t);
      // first sample c1
      for (int k1=0; k1<L1;k1++) {
        if (c1(i)==k1+1) {
          n_k1 = sum((c1==k1+1) % (c2==c2(i))) - 1;
        } else {
          n_k1 = sum((c1==k1+1) % (c2==c2(i)));
        }
        lp1(k1) = log(rho * q1(k1) * q2(c2(i)-1) + n_k1) +
          as_scalar(sum(log_normpdf(
              X1.row(i).t(), theta1.row(k1).t(), sigma1
          )));
      }
      p1 = exp(lp1 - max(lp1));
      c1(i) = sample_arma(p1/sum(p1));
      // next sample c2
      for (int k2=0; k2<L2; k2++) {
        if (c2(i)==k2+1) {
          n_k1k2 =  sum( (c1 == c1(i)) % (c2== k2+1) ) -1;
        } else {
          n_k1k2 =  sum( (c1 == c1(i)) % (c2== k2+1) );
        }
        lp2(k2) = log(rho*q1(c1(i)-1)*q2(k2) + n_k1k2) +
          as_scalar(sum(log_normpdf(X2.row(i).t(), theta2.row(k2).t(), sigma2)));
      }
      p2 = exp(lp2 - max(lp2));
      c2(i) = sample_arma(p2/sum(p2));
    }
  }else{
    uvec order2 = arma::randperm(n);
    for (int t=0; t<n; t++){
      int i = order2(t);
      // first sample c2
      for (int k2=0; k2<L2;k2++) {
        if (c2(i)==k2+1) {
          n_k1 = sum((c2==k2+1) % (c1==c1(i))) - 1;
        } else {
          n_k1 = sum((c2==k2+1) % (c1==c1(i)));
        }
        lp2(k2) = log(rho * q2(k2) * q1(c1(i)-1) + n_k1) +
          as_scalar(sum(log_normpdf(
              X2.row(i).t(), theta2.row(k2).t(), sigma2
          )));
      }
      p2 = exp(lp2 - max(lp2));
      c2(i) = sample_arma(p2/sum(p2));
      // next sample c1
      for (int k1=0; k1<L1; k1++) {
        if (c1(i)==k1+1) {
          n_k1k2 =  sum( (c2 == c2(i)) % (c1== k1+1) ) -1;
        } else {
          n_k1k2 =  sum( (c2 == c2(i)) % (c1== k1+1) );
        }
        lp1(k1) = log(rho*q2(c2(i)-1)*q1(k1) + n_k1k2) +
          as_scalar(sum(log_normpdf(X1.row(i).t(), theta1.row(k1).t(), sigma1)));
      }
      p1 = exp(lp1 - max(lp1));
      c1(i) = sample_arma(p1/sum(p1));
    }
  }
  
  return(join_horiz(c1,c2));
}
// [[Rcpp::export]]
Rcpp::List gibbs_markov_multivariate_realdata(vec n,
                                     mat X1, mat X2,
                                     vec c1_0, vec c2_0,
                                     vec mu01, mat sigma01,
                                     vec mu02, mat sigma02,
                                     double alpha1, double beta1,
                                     double alpha2, double beta2,
                                     int K1, int K2,
                                     double a1, double b1,
                                     double a2, double b2,
                                     vec rho_grid,
                                     int R,int B) {
  // initialization
  int p1 = X1.n_cols;
  int p2 = X2.n_cols;
  double gamma1=1;
  double gamma2=1;
  vec q1=zeros(K1);
  vec q2=zeros(K2);
  q1 = initial_q(gamma1,K1);
  q2 = initial_q(gamma2,K2);
  int J=n.n_rows;
  mat c1 = zeros(sum(n),1);
  mat c2 = zeros(sum(n),1);
  vec n_sum=zeros(J+1,1);
  vec r_sum=zeros(J,1);
  vec r1_sum1=zeros(K1,1);
  vec r1_sum2=zeros(K1,1);
  vec r2_sum1=zeros(K2,1);
  vec r2_sum2=zeros(K2,1);
  vec q1_small=zeros(K1,1);
  vec q2_small=zeros(K2,1);
  n_sum(0)=0;
  for(int j=1;j<J+1;j++){
    n_sum(j)=n_sum(j-1)+n(j-1);
  }
  mat c1_out = zeros(R,sum(n));
  c1_out.row(0) = c1_0.t();
  mat c2_out = zeros(R,sum(n));
  c2_out.row(0) = c2_0.t();
  c1.col(0)=c1_0;
  c2.col(0)=c2_0;
  cube N(K1, K2, J, arma::fill::zeros);
  cube M(K1, K2, J, arma::fill::zeros);
  for(int j=0;j<J;j++){
    vec c1j=zeros(n(j),1);
    vec c2j=zeros(n(j),1);
    c1j=c1.col(0).subvec(n_sum(j),n_sum(j+1)-1);
    c2j=c2.col(0).subvec(n_sum(j),n_sum(j+1)-1);
    N.slice(j) = arma_table(c1j,c2j,K1,K2);
    M.slice(j) = N.slice(j);
  }
  int W = rho_grid.n_elem;
  int rho_index = sample_arma((1.0/W) * ones(W,1))-1;
  double rho = rho_grid(rho_index);
  vec rho_out = ones(R);
  vec gam1_out = ones(R);
  vec gam2_out = ones(R);
  vec gamma_vec=ones(2,1);
  mat theta1 = zeros(K1,p1);
  mat theta2 = zeros(K2,p2);
  mat theta1_sum = zeros(K1,p1);
  mat theta2_sum = zeros(K2,p2);
  double sigma1 = 1.0;
  double sigma2 = 1.0;
  // sampling
  for (int r=1; r<R; r++) {
    //sampling M
    for(int j=0;j<J;j++){
      M.slice(j) = gibbs_M_eachgroup(N.slice(j),rho,q1,q2);
    }
    // sample q1 and q2
    for(int k1=0;k1<K1-1;k1++){
      r1_sum1(k1)=accu(M.row(k1));
      if(k1==0){
        r1_sum2(k1)=accu(M)-r1_sum1(k1);
      }else{
        r1_sum2(k1)=r1_sum2(k1-1)-r1_sum1(k1);
      }
    }
    for(int k2=0;k2<K2-1;k2++){
      r2_sum1(k2)=accu(M.col(k2));
      if(k2==0){
        r2_sum2(k2)=accu(M)-r2_sum1(k2);
      }else{
        r2_sum2(k2)=r2_sum2(k2-1)-r2_sum1(k2);
      }
    }
    q1_small = gibbs_q_small(gamma1, r1_sum1, r1_sum2);
    q2_small = gibbs_q_small(gamma2, r2_sum1, r2_sum2);
    q1=calcu_q(q1_small);
    q2=calcu_q(q2_small);
    // sample rho
    for(int j=0;j<J;j++){
      r_sum(j) = accu(M.slice(j));
    }
    rho = gibbs_rho_grid(rho_grid,r_sum, n);
    //sample gamma
    gamma_vec=gibbs_gamma(q1_small,q2_small, a1,b1,a2,b2);
    gamma1=gamma_vec(0);
    gamma2=gamma_vec(1);
    // sample theta
    theta1 = gibbs_theta_multivariate(mu01, 
                                      sigma01,
                                      pow(sigma1,2.0)*eye(p1,p1),
                                      X1,
                                      c1,
                                      K1);
    theta2 = gibbs_theta_multivariate(mu02, 
                                      sigma02,
                                      pow(sigma2,2.0)*eye(p2,p2),
                                      X2,
                                      c2,
                                      K2);
    // sample sigma
    sigma1 = gibbs_sigma_multivariate(alpha1, beta1,
                                      theta1,
                                      X1,
                                      c1,
                                      K1);
    sigma2 = gibbs_sigma_multivariate(alpha2, beta2,
                                      theta2,
                                      X2,
                                      c2,
                                      K2);
  
    //sample c
    for(int j=0;j<J;j++){
      vec c1j=zeros(n(j),1);
      vec c2j=zeros(n(j),1);
      mat Cmat=zeros(n(j),2);
      c1j=c1.col(0).subvec(n_sum(j),n_sum(j+1)-1);
      c2j=c2.col(0).subvec(n_sum(j),n_sum(j+1)-1);
      int nj=n(j);
      mat X1j=X1.rows(n_sum(j),n_sum(j+1)-1);
      mat X2j=X2.rows(n_sum(j),n_sum(j+1)-1);
      Cmat = gibbs_C_eachgroup_multivariate_jitter(c1j, c2j, rho,
                                            K1, K2,
                                            theta1, theta2,
                                            X1j, X2j,
                                            q1, q2,
                                            sigma1*ones(p1), sigma2*ones(p2));
      c1.col(0).subvec(n_sum(j),n_sum(j+1)-1) = Cmat.col(0);
      c2.col(0).subvec(n_sum(j),n_sum(j+1)-1) = Cmat.col(1);
      N.slice(j) = arma_table(Cmat.col(0),Cmat.col(1),K1,K2);
    }
    // saving
    rho_out(r) = rho;
    gam1_out(r) = gamma1;
    gam2_out(r) = gamma2;
    c1_out.row(r) = c1.t();
    c2_out.row(r) = c2.t();
    if(r>B){
      theta1_sum=theta1_sum+theta1;
      theta2_sum=theta2_sum+theta2;
    }
  }
  return(Rcpp::List::create(Rcpp::Named("rho") = rho_out,
                            Rcpp::Named("gam1") = gam1_out,
                            Rcpp::Named("gam2") = gam2_out,
                            Rcpp::Named("c1") = c1_out,
                            Rcpp::Named("c2") = c2_out));
}

// [[Rcpp::export]]
vec gibbs_sigma_multivariate_diag(double alpha, double beta,
                                  mat theta,
                                  mat X,
                                  vec c,
                                  int L) {
  int n = X.n_rows;
  int p = X.n_cols;
  vec ssq = zeros(p);
  for (int i = 0; i < n; i++) {
    ssq += square(X.row(i) - theta.row(c(i)-1)).t();
  }
  vec sigma = zeros(p);
  double alpha_star = alpha + 0.5*n;
  for (int j = 0; j < p; j++) {
    double beta_star = beta + 0.5*ssq(j);
    sigma(j) = pow(Rcpp::rgamma(1, alpha_star, 1.0/beta_star)(0), -0.5);
  }
  return sigma; // Standard deviations, not variances.
}

// [[Rcpp::export]]
Rcpp::List gibbs_markov_multivariate_realdata_sigma(vec n,
                                     mat X1, mat X2,
                                     vec c1_0, vec c2_0,
                                     vec mu01, mat sigma01,
                                     vec mu02, mat sigma02,
                                     double alpha1, double beta1,
                                     double alpha2, double beta2,
                                     int K1, int K2,
                                     double a1, double b1,
                                     double a2, double b2,
                                     vec rho_grid,
                                     int R,int B) {
  // initialization
  int p1 = X1.n_cols;
  int p2 = X2.n_cols;
  double gamma1=1;
  double gamma2=1;
  vec q1=zeros(K1);
  vec q2=zeros(K2);
  q1 = initial_q(gamma1,K1);
  q2 = initial_q(gamma2,K2);
  // Recover initial stick-breaking variables from q1 and q2
  vec q1_small = zeros(K1);
  vec q2_small = zeros(K2);
  
  double remain1 = 1.0;
  for(int k = 0; k < K1 - 1; k++){
    q1_small(k) = q1(k) / remain1;
    remain1 -= q1(k);
  }
  
  double remain2 = 1.0;
  for(int k = 0; k < K2 - 1; k++){
    q2_small(k) = q2(k) / remain2;
    remain2 -= q2(k);
  }
  int J=n.n_rows;
  mat c1 = zeros(sum(n),1);
  mat c2 = zeros(sum(n),1);
  vec n_sum=zeros(J+1,1);
  vec r_sum=zeros(J,1);
  vec r1_sum1=zeros(K1,1);
  vec r1_sum2=zeros(K1,1);
  vec r2_sum1=zeros(K2,1);
  vec r2_sum2=zeros(K2,1);
  n_sum(0)=0;
  for(int j=1;j<J+1;j++){
    n_sum(j)=n_sum(j-1)+n(j-1);
  }
  mat c1_out = zeros(R,sum(n));
  c1_out.row(0) = c1_0.t();
  mat c2_out = zeros(R,sum(n));
  c2_out.row(0) = c2_0.t();
  c1.col(0)=c1_0;
  c2.col(0)=c2_0;
  cube N(K1, K2, J, arma::fill::zeros);
  cube M(K1, K2, J, arma::fill::zeros);
  for(int j=0;j<J;j++){
    vec c1j=zeros(n(j),1);
    vec c2j=zeros(n(j),1);
    c1j=c1.col(0).subvec(n_sum(j),n_sum(j+1)-1);
    c2j=c2.col(0).subvec(n_sum(j),n_sum(j+1)-1);
    N.slice(j) = arma_table(c1j,c2j,K1,K2);
    M.slice(j) = N.slice(j);
  }
  int W = rho_grid.n_elem;
  int rho_index = sample_arma((1.0/W) * ones(W,1))-1;
  double rho = rho_grid(rho_index);
  vec rho_out = ones(R);
  vec gam1_out = ones(R);
  vec gam2_out = ones(R);
  rho_out(0)=rho;
  vec gamma_vec=ones(2,1);
  mat theta1 = zeros(K1,p1);
  mat theta2 = zeros(K2,p2);
  mat theta1_sum = zeros(K1,p1);
  mat theta2_sum = zeros(K2,p2);
  double sigma1 = 1.0;
  double sigma2 = 1.0;
  // sampling
  for (int r=1; r<R; r++) {
    //sampling M
    for(int j=0;j<J;j++){
      M.slice(j) = gibbs_M_eachgroup(N.slice(j),rho,q1,q2);
    }
    // sample q1 and q2
    for(int k1=0;k1<K1-1;k1++){
      r1_sum1(k1)=accu(M.row(k1));
      if(k1==0){
        r1_sum2(k1)=accu(M)-r1_sum1(k1);
      }else{
        r1_sum2(k1)=r1_sum2(k1-1)-r1_sum1(k1);
      }
    }
    for(int k2=0;k2<K2-1;k2++){
      r2_sum1(k2)=accu(M.col(k2));
      if(k2==0){
        r2_sum2(k2)=accu(M)-r2_sum1(k2);
      }else{
        r2_sum2(k2)=r2_sum2(k2-1)-r2_sum1(k2);
      }
    }
    q1_small = gibbs_q_small(gamma1, r1_sum1, r1_sum2);
    q2_small = gibbs_q_small(gamma2, r2_sum1, r2_sum2);
    q1=calcu_q(q1_small);
    q2=calcu_q(q2_small);
    // sample rho
    for(int j=0;j<J;j++){
      r_sum(j) = accu(M.slice(j));
    }
    rho = gibbs_rho_grid(rho_grid,r_sum, n);
    //sample gamma
    gamma_vec=gibbs_gamma(q1_small,q2_small, a1,b1,a2,b2);
    gamma1=gamma_vec(0);
    gamma2=gamma_vec(1);
    // sample theta
    theta1 = gibbs_theta_multivariate(mu01, 
                                      sigma01,
                                      pow(sigma1,2.0)*eye(p1,p1),
                                      X1,
                                      c1,
                                      K1);
    theta2 = gibbs_theta_multivariate(mu02, 
                                      sigma02,
                                      pow(sigma2,2.0)*eye(p2,p2),
                                      X2,
                                      c2,
                                      K2);
    // sample sigma
    sigma1 = gibbs_sigma_multivariate(alpha1, beta1,
                                      theta1,
                                      X1,
                                      c1,
                                      K1);
    sigma2 = gibbs_sigma_multivariate(alpha2, beta2,
                                      theta2,
                                      X2,
                                      c2,
                                      K2);
  
    //sample c
    for(int j=0;j<J;j++){
      vec c1j=zeros(n(j),1);
      vec c2j=zeros(n(j),1);
      mat Cmat=zeros(n(j),2);
      c1j=c1.col(0).subvec(n_sum(j),n_sum(j+1)-1);
      c2j=c2.col(0).subvec(n_sum(j),n_sum(j+1)-1);
      int nj=n(j);
      mat X1j=X1.rows(n_sum(j),n_sum(j+1)-1);
      mat X2j=X2.rows(n_sum(j),n_sum(j+1)-1);
      Cmat = gibbs_C_eachgroup_multivariate_jitter(c1j, c2j, rho,
                                            K1, K2,
                                            theta1, theta2,
                                            X1j, X2j,
                                            q1, q2,
                                            sigma1*ones(p1), sigma2*ones(p2));
      c1.col(0).subvec(n_sum(j),n_sum(j+1)-1) = Cmat.col(0);
      c2.col(0).subvec(n_sum(j),n_sum(j+1)-1) = Cmat.col(1);
      N.slice(j) = arma_table(Cmat.col(0),Cmat.col(1),K1,K2);
    }
    // saving
    rho_out(r) = rho;
    gam1_out(r) = gamma1;
    gam2_out(r) = gamma2;
    c1_out.row(r) = c1.t();
    c2_out.row(r) = c2.t();
    if(r>B){
      theta1_sum=theta1_sum+theta1;
      theta2_sum=theta2_sum+theta2;
    }
  }
  Rcpp::Rcout << theta1_sum/(R-B) << std::endl;
  Rcpp::Rcout << theta2_sum/(R-B) << std::endl;
  return(Rcpp::List::create(Rcpp::Named("rho") = rho_out,
  Rcpp::Named("gam1") = gam1_out,
  Rcpp::Named("gam2") = gam2_out,
  Rcpp::Named("c1") = c1_out,
  Rcpp::Named("c2") = c2_out));
}
